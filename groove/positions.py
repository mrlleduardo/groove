#! /usr/bin/env python
"""Rough positions of TNOs in a ramp file.

An approximate (x, y) start position for each source (0-based full-frame pixels) -> centroid_2dg in a
small stamp (default 6 x 6 px) around it, in one integration and group (no image subtraction).

Usage: python -m groove.positions ramp.fits x1 y1 [x2 y2 ...]
From Python:
    from groove.positions import check_tno_position
    results = check_tno_position(ramp_file, {'GK56': (189, 1241), 'trial': (138.9, 1221.2)})
"""
import os, sys

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.io import fits
from astropy.visualization import ManualInterval, ZScaleInterval
from photutils.centroids import centroid_2dg

def radec_at(eph_file, when):
    """RA, Dec (degrees) at `when`, from the ephemeris row nearest in time (1-minute steps).
    The file is read as strings and only that row is converted (Mirage's read_ephemeris_file
    makes a SkyCoord per row: ~5 s per file)."""
    # the rows start 2 lines after the column-name line (Horizons header lengths differ between files)
    with open(eph_file) as fobj:
        col_line = [i for i, l in enumerate(fobj) if 'Date__(UT)__HR:MN' in l][0]
    data = np.loadtxt(eph_file, skiprows=col_line + 2, dtype='str', delimiter=None)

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


def check_tno_position(ramp_file, targets, integ=1, group=None, size=6, plot=False, zscale=False,
                       header_file=None, save_file=None, title=None, return_fig=False):
    """targets: {name: (x, y)}, only (x, y) positions: an approximate start position for each source in 0-based full-frame pixels
    (e.g. targ_xy in examples/2015-GK56/make_fake_inputs_GK56.ipynb); for a cutout ramp it is shifted to the cutout's pixels with
    SUBSTRT1/SUBSTRT2. Prints, and returns, {name: (start x, start y, centroid x, centroid y)}, all in
    ramp_file's pixels.
    ramp_file: a ramp.fits path, or an in-memory RampModel; for a RampModel SUBSTRT1/SUBSTRT2 are read from
    header_file (e.g. the cutout ramp file, which has the same cutout).
    integ counts from 1 to NINTS (default 1); group counts from 1 (first group) to NGROUPS
    (last group, the default).
    centroid_2dg is run once, on a size x size stamp (default 6 x 6 px): the block of pixels whose centre is closest
    to the start position (not rounded to a whole pixel first), so within half a pixel of it.
    With plot=True, shows each source's stamp with the centroid marked (zscaled if zscale=True), and saves the
    figure to save_file if given (e.g. a .png path). title, if given, is put before the figure's title.
    return_fig=True returns (results, the figure) instead of results (the figure is None without plot)."""
    if isinstance(ramp_file, (str, os.PathLike)):
        h = fits.open(ramp_file)
        sci, hdr0 = h['SCI'].data, h[0].header
    else:
        h = None
        sci, hdr0 = ramp_file.data, fits.getheader(header_file)

    nint, ngroup = sci.shape[:2]
    if group is None:
        group = ngroup
    if not 1 <= integ <= nint:
        raise ValueError(f'integ must be 1 to {nint}, not {integ}')
    if not 1 <= group <= ngroup:
        raise ValueError(f'group must be 1 to {ngroup}, not {group}')
    data = np.array(sci[integ - 1, group - 1])
    # first full-frame pixel of a cutout ramp (0-based; 0, 0 for a full-frame ramp)
    sub_x0, sub_y0 = hdr0.get('SUBSTRT1', 1) - 1, hdr0.get('SUBSTRT2', 1) - 1
    if h is not None:
        h.close()

    # start positions: (x, y) in 0-based full-frame pixels (no -1, unlike ds9 positions), shifted to the cutout's
    pixels = [(float(x) - sub_x0, float(y) - sub_y0) for x, y in targets.values()]

    centroids, cutouts = [], []
    for x, y in pixels:
        # size x size stamp whose centre is closest to the exact start (x, y), no rounding: pixels x0 ... x0+size-1
        # are centred at x0 + (size-1)/2, so the stamp's centre is within half a pixel of (x, y)
        x0 = int(np.floor(x - (size - 1) / 2 + 0.5))
        y0 = int(np.floor(y - (size - 1) / 2 + 0.5))
        cutout = data[y0 : y0 + size, x0 : x0 + size]
        try:
            cx, cy = centroid_2dg(cutout)
        except ValueError:      # e.g. a stamp with fewer than 6 pixels
            cx, cy = np.nan, np.nan
        # A fit that lands outside the stamp failed (e.g. the source is at the stamp's edge, or too little signal)
        if not (0 <= cx < cutout.shape[1] and 0 <= cy < cutout.shape[0]):
            print(f'centroid_2dg failed near ({x:.2f}, {y:.2f}): fit ended outside the {size} x {size} cutout, '
                  f'returning nan')
            cx, cy = np.nan, np.nan
        centroids.append((cx + x0, cy + y0))
        cutouts.append((cutout, (x0, y0)))

    results = {}
    for name, (px, py), (cx, cy) in zip(targets, pixels, centroids):
        print(f'{name:8s} start ({float(px):7.2f}, {float(py):7.2f})  centroid ({cx:7.2f}, {cy:7.2f})  '
              f'offset ({cx - float(px):+.2f}, {cy - float(py):+.2f}) px')
        results[name] = (float(px), float(py), float(cx), float(cy))

    fig = None
    if plot:
        if zscale:
            (z1, z2) = ZScaleInterval(contrast=0.25).get_limits(data)
            normer = ManualInterval(z1, z2)

        fig, axes = plt.subplots(1, len(targets), figsize=(4 * len(targets), 4), squeeze=False)
        for ax, (cx, cy), (cutout, (x0, y0)), lab in zip(axes[0], centroids, cutouts, targets):
            ax.imshow(normer(cutout) if zscale else cutout, origin='lower')
            ax.plot(cx - x0, cy - y0, 'rx', ms=12, mew=2)
            ax.set_title(f'{lab}, {size} x {size} px: ({cx:.2f}, {cy:.2f})')

        fig.suptitle((f'{title}: ' if title else '') + f'centroid at integration {integ}, group {group}')
        if save_file is not None:
            fig.savefig(save_file, bbox_inches='tight')
            print(f'Figure saved to {save_file}')
        plt.show()

    if return_fig:
        return results, fig
    return results


if __name__ == '__main__':
    ramp_file, xy = sys.argv[1], [float(v) for v in sys.argv[2:]]
    if not xy or len(xy) % 2:
        sys.exit('Usage: python -m groove.positions ramp.fits x1 y1 [x2 y2 ...]')
    check_tno_position(ramp_file, {f'source {i + 1}': (xy[2 * i], xy[2 * i + 1]) for i in range(len(xy) // 2)},
                       plot=False)
