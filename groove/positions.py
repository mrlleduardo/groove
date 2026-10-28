#! /usr/bin/env python
"""Rough positions of TNOs in a ramp file.

RA/Dec from each ephemeris at the exposure start -> pixels with the ramp.fits WCS ->
centroid_2dg in a cutout around each source, then again in a smaller cutout on that centroid,
in one integration and group (no image subtraction).

Usage: python -m groove.positions ramp.fits ephem1.txt [ephem2.txt ...]
From Python:
    from groove.positions import check_tno_position
    results = check_tno_position(ramp_file, {'GK56': ephem_file, 'fake 1': fake_ephem})
"""
import os, sys
from datetime import datetime

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.visualization import ManualInterval, ZScaleInterval
from astropy.wcs import WCS
from photutils.centroids import centroid_2dg

def radec_at(eph_file, when):
    """RA, Dec (degrees) at `when`, from the ephemeris row nearest in time (1-minute steps).
    The file is read as strings and only that row is converted (Mirage's read_ephemeris_file
    makes a SkyCoord per row: ~5 s per file)."""
    data = np.loadtxt(eph_file, skiprows=72, dtype='str', delimiter=None)

    tt0 = pd.Timestamp(when).round('min').strftime('%Y-%b-%d %H:%M')
    tt = tt0.split(' ')

    idx = np.where((data[:, 0] == tt[0]) & (data[:, 1] == tt[1]))[0][0]

    deets0 = data[idx]
    ra_str0 = f"{deets0[2]}h{deets0[3]}m{deets0[4]}s"
    dec_str0 = f"{deets0[5]}d{deets0[6]}m{deets0[7]}s"
    c0 = SkyCoord(ra=ra_str0, dec=dec_str0, frame='icrs', unit='deg')
    return c0.ra.deg, c0.dec.deg


def get_cutout(data, x, y, size=5):
    half = size // 2
    x0, y0 = x - half, y - half
    cutout = data[y0 : y0 + size, x0 : x0 + size]
    return cutout, (x0, y0)


def check_tno_position(ramp_file, targets, integ=1, group=None, size=20, cen_size=10, plot=False, zscale=False,
                       header_file=None):
    """targets: {name: ephemeris file}. Prints, and returns, {name: (wcs x, wcs y, centroid x, centroid y)}.
    ramp_file: a ramp.fits path, or an in-memory RampModel; for a RampModel the WCS and DATE-BEG are
    read from header_file (e.g. the uncal file, which has the same WCS).
    integ counts from 1 to NINTS (default 1); group counts from 1 (first group) to NGROUPS
    (last group, the default).
    centroid_2dg is run twice: first on a size x size cutout around the WCS position, then on a
    cen_size x cen_size cutout centred on that first centroid.
    With plot=True, shows one cutout per source with the centroid marked (zscaled if zscale=True)."""
    if isinstance(ramp_file, (str, os.PathLike)):
        h = fits.open(ramp_file)
        sci, sci_hdr, hdr0 = h['SCI'].data, h['SCI'].header, h[0].header
    else:
        h = None
        sci, sci_hdr, hdr0 = ramp_file.data, fits.getheader(header_file, 'SCI'), fits.getheader(header_file)

    nint, ngroup = sci.shape[:2]
    if group is None:
        group = ngroup
    if not 1 <= integ <= nint:
        raise ValueError(f'integ must be 1 to {nint}, not {integ}')
    if not 1 <= group <= ngroup:
        raise ValueError(f'group must be 1 to {ngroup}, not {group}')
    data = np.array(sci[integ - 1, group - 1])
    wcs = WCS(sci_hdr, naxis=2)
    date_beg = datetime.fromisoformat(hdr0['DATE-BEG'])
    if h is not None:
        h.close()

    # world_to_pixel is 0-based, so no -1 (unlike ds9 positions)
    pixels = [wcs.world_to_pixel_values(*radec_at(f, date_beg)) for f in targets.values()]
    positions = [(int(round(float(x))), int(round(float(y)))) for x, y in pixels]
    print(positions)

    centroids, cutouts = [], []
    for x, y in positions:
        # 1) first centroid in the big (size) cutout around the WCS position
        cutout, (x0, y0) = get_cutout(data, x, y, size=size)
        cx, cy = centroid_2dg(cutout)
        cx, cy = cx + x0, cy + y0

        # 2) centroid again in a small (cen_size) cutout centred on the first one
        cen_cut, (cx0, cy0) = get_cutout(data, int(round(cx)), int(round(cy)), size=cen_size)
        cx, cy = centroid_2dg(cen_cut)
        # A fit that lands outside the cutout failed (e.g. too little signal in an early group)
        if not (0 <= cx < cen_cut.shape[1] and 0 <= cy < cen_cut.shape[0]):
            print(f'centroid_2dg failed near ({x}, {y}): fit ended outside the cutout, returning nan')
            cx, cy = np.nan, np.nan
        centroids.append((cx + cx0, cy + cy0))
        cutouts.append((cutout, (x0, y0)))

    results = {}
    for name, (px, py), (cx, cy) in zip(targets, pixels, centroids):
        print(f'{name:8s} WCS ({float(px):7.2f}, {float(py):7.2f})  centroid ({cx:7.2f}, {cy:7.2f})  '
              f'offset ({cx - float(px):+.2f}, {cy - float(py):+.2f}) px')
        results[name] = (float(px), float(py), float(cx), float(cy))

    if plot:
        if zscale:
            (z1, z2) = ZScaleInterval(contrast=0.7).get_limits(data)
            normer = ManualInterval(z1, z2)

        fig, axes = plt.subplots(1, len(targets), figsize=(4 * len(targets), 4), squeeze=False)
        for ax, (cx, cy), (cutout, (x0, y0)), lab in zip(axes[0], centroids, cutouts, targets):
            ax.imshow(normer(cutout) if zscale else cutout, origin='lower')
            ax.plot(cx - x0, cy - y0, 'rx', ms=12, mew=2)
            ax.set_title(f'{lab}: ({cx:.2f}, {cy:.2f})')

        fig.suptitle(f'centroid at integration {integ}, group {group}')
        plt.show()

    return results


if __name__ == '__main__':
    ramp_file, ephem_files = sys.argv[1], sys.argv[2:]
    check_tno_position(ramp_file, {os.path.basename(f): f for f in ephem_files}, plot=False)
