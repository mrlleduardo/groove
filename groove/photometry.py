#! /usr/bin/env python
"""Background-subtracted aperture photometry.

From Python:
    from groove.photometry import aperture_sum
    flux, err = aperture_sum(data, (x, y), size=2.5, aperture_type="rectangular")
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


def aperture_sum(data, centroid, size, aperture_type="rectangular", theta=0.0):
    """Calculate background-subtracted aperture flux.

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
        annulus_aperture = RectangularAnnulus(centroid, w_in=w * 2, w_out=w * 4,
                                              h_in=h * 2, h_out=h * 4, theta=theta)
    else:
        raise ValueError("aperture_type must be 'circular' or 'rectangular'")

    sigclip = SigmaClip(sigma=3.0, maxiters=10)
    aper_stats = ApertureStats(data, aperture, sigma_clip=None)
    bkg_stats = ApertureStats(data, annulus_aperture, sigma_clip=sigclip)

    total_bkg = bkg_stats.median * aperture.area
    apersum_fin = aper_stats.sum - total_bkg

    poisson_err = np.sqrt(apersum_fin + total_bkg)

    return apersum_fin, poisson_err
