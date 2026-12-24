#! /usr/bin/env python
"""Background-subtracted aperture photometry.

From Python:
    from groove.photometry import aperture_sum, measure_sky_sigma
    flux, err = aperture_sum(data, (x, y), size=2.5, aperture_type="rectangular")
    sky = measure_sky_sigma(ramp, size=3)          # (nint, ngroup)
    flux, err = aperture_sum(ramp[i, g], (x, y), size=3, sky_sigma=sky[i, g])
"""
import numpy as np
from astropy.stats import SigmaClip
from photutils.aperture import (
    ApertureStats,
    CircularAnnulus,
    CircularAperture,
    RectangularAnnulus,
    RectangularAperture,
)


def aperture_sum(data, centroid, size, aperture_type="rectangular", theta=0.0, sky_sigma=0.0):
    """Calculate background-subtracted aperture flux.

    Returns (flux, err): flux is the aperture sum minus the annulus median x the aperture area; err is
    sqrt(sky_sigma**2 + raw aperture sum), with sky_sigma e.g. from measure_sky_sigma for this image
    (default 0: err = sqrt(raw aperture sum)).

    Parameters
    ----------
    data : 2D array
        Science image.
    centroid : tuple (x, y)
        Target coordinates.
    size : float or tuple (w, h)
        For 'circular': radius r.
        For 'rectangular': side length (if scalar, creates a square)
                           or (w, h) tuple/list.
    aperture_type : {'circular', 'rectangular'}
        Geometry of the aperture and annulus.
    theta : float
        Rotation angle in radians (only used for rectangular apertures).
    sky_sigma : float, optional
        Standard deviation of the background-subtracted aperture sum on empty sky in this image
        (measure_sky_sigma). Default 0.
    """
    if aperture_type == "circular":
        aperture = CircularAperture(centroid, r=size)
        annulus_aperture = CircularAnnulus(centroid, r_in=size * 2, r_out=size * 4)

    elif aperture_type == "rectangular":
        # Accept either a scalar side-length or a (width, height) tuple
        if isinstance(size, (tuple, list, np.ndarray)):
            w, h = size
        else:
            w = h = size

        aperture = RectangularAperture(centroid, w=w, h=h, theta=theta)
        annulus_aperture = RectangularAnnulus(centroid, w_in=w * 4, w_out=w * 6,
                                              h_in=h * 4, h_out=h * 6, theta=theta)
    else:
        raise ValueError("aperture_type must be 'circular' or 'rectangular'")

    sigclip = SigmaClip(sigma=3.0, maxiters=10)
    aper_stats = ApertureStats(data, aperture, sigma_clip=None)
    bkg_stats = ApertureStats(data, annulus_aperture, sigma_clip=sigclip)

    total_bkg = bkg_stats.median * aperture.area
    apersum_fin = aper_stats.sum - total_bkg

    # err = np.sqrt(aper_stats.sum)
    with np.errstate(invalid='ignore'):     # no RuntimeWarning when sky_sigma**2 + raw sum < 0 (err is then nan)
        err = np.sqrt(sky_sigma**2 + aper_stats.sum)

    return apersum_fin, err


def measure_sky_sigma(ramp, size, aperture_type="rectangular", n_patches=50, seed=0, nsigma=2.0, npixels=3,
                      radius=3, groupdq=None, return_patches=False):
    """Standard deviation of the aperture sum on empty sky, for each group of each integration.

    ramp: (nint, ngroup, y, x) ramp, e.g. the SCI data of a _cutout_ramp.fits. For each integration, sources (the
    implants, real objects and cosmic rays) are masked as in Pencil_beam/image_background.ipynb, on its last group:
    detect_threshold (nsigma above the sigma-clipped background), detect_sources (at least npixels connected pixels
    above it) and make_source_mask (each source grown by a circle of radius px). If groupdq (the ramp's GROUPDQ,
    (nint, ngroup, y, x)) is given, pixels with any GROUPDQ flag (e.g. JUMP_DET: cosmic rays, which detect_sources misses
    when smaller than npixels; DO_NOT_USE: bad pixels; SATURATED) in any group of the integration are masked too.
    In that integration's masked image
    (masked pixels set to nan), n_patches random pixel centres whose aperture (size, aperture_type, as in aperture_sum)
    contains no nan and stays inside the image are drawn (the same positions in every group of the integration), the
    aperture sum is measured at each (no annulus background is subtracted: the positions are empty sky), and the
    standard deviation over the positions is returned, as an (nint, ngroup) array.
    With return_patches=True, (sigma, masks, positions) is returned: masks, the (nint, y, x) boolean mask of each
    integration, and positions, the n_patches (x, y) positions of each integration (a list of nint lists)."""
    from photutils.segmentation import detect_sources, detect_threshold
    from photutils.utils import circular_footprint

    ramp = np.asarray(ramp, dtype=float)
    nint, ngroup, ny, nx = ramp.shape
    sigma_clip = SigmaClip(sigma=3.0, maxiters=10)
    footprint = circular_footprint(radius=radius)

    sigma = np.empty((nint, ngroup))
    masks, positions_all = [], []
    for i in range(nint):
        # sources in this integration's last group
        last = ramp[i, -1]
        threshold = detect_threshold(last, n_sigma=nsigma, sigma_clip=sigma_clip)
        segment_img = detect_sources(last, threshold, n_pixels=npixels)
        mask = np.zeros((ny, nx), bool)
        if segment_img is not None:          # None: no source found
            mask = segment_img.make_source_mask(footprint=footprint)
        if groupdq is not None:
            mask |= np.any(np.asarray(groupdq[i]) != 0, axis=0)   # any GROUPDQ flag in any group of this integration

        masked = ramp[i].copy()
        masked[:, mask] = np.nan             # the masked image: sources set to nan, in every group
        bad = np.isnan(masked).any(axis=0)   # nan in any group (masked, or nan in the ramp)

        # random pixel centres, and their apertures (as in aperture_sum)
        rng = np.random.default_rng(seed)
        centroid = rng.integers(0, [nx, ny], (100 * n_patches, 2))
        if aperture_type == "circular":
            aperture = CircularAperture(centroid, r=size)

        elif aperture_type == "rectangular":
            # Accept either a scalar side-length or a (width, height) tuple
            if isinstance(size, (tuple, list, np.ndarray)):
                w, h = size
            else:
                w = h = size

            aperture = RectangularAperture(centroid, w=w, h=h)
        else:
            raise ValueError("aperture_type must be 'circular' or 'rectangular'")

        # the first n_patches whose aperture is inside the image and covers no nan (masked) pixel
        area_inside = ApertureStats(np.ones((ny, nx)), aperture, sigma_clip=None).sum
        area_masked = ApertureStats(bad.astype(float), aperture, sigma_clip=None).sum
        keep = np.flatnonzero(np.isclose(area_inside, aperture.area) & (area_masked < 1e-6))[:n_patches]
        if len(keep) < n_patches:
            raise ValueError(f'integration {i + 1}: only {len(keep)} source-free positions found, '
                             f'fewer than n_patches = {n_patches}')
        aperture = aperture[keep]
        positions = [(int(x), int(y)) for x, y in centroid[keep]]

        masks.append(mask)
        positions_all.append(positions)

        for g in range(ngroup):
            sums = ApertureStats(masked[g], aperture, sigma_clip=None).sum      # aperture sums, no background subtracted
            sigma[i, g] = np.std(sums)
    if return_patches:
        return sigma, np.array(masks), positions_all
    return sigma
