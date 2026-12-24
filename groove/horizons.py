#! /usr/bin/env python
"""Get a target's ephemeris from JPL Horizons (as seen from JWST) for the time of an exposure, and write it in
the layout the rest of the code reads: the Horizons header, the column-name line ('Date__(UT)__HR:MN ...', rewritten
in the order of the rows below) and the '*****' line under it, then one row per minute:
    2023-Jan-25 01:12 13 57 40.528330 -10 57 15.37527 24.554 0.294100 -0.04341
(date, time, RA h m s, Dec d m s, APmag, RA rate, Dec rate) and nothing after the last row. The rates are Horizons'
'dRA*cosD d(DEC)/dt' columns, in arcsec/hour: the RA rate is multiplied by cos(Dec) (the rate on the sky), and
Horizons gives them in the apparent (true equator and equinox of date) frame. They come after APmag, so APmag stays the
9th column, as in older ephemeris files without rates (e.g. examples/2015-GK56/ephemeris/GK56_ephem.txt).

The ephemeris is relative to JWST (Horizons observer '500@-170': JWST's centre), in 1-minute steps, from 2 days
before DATE-BEG to 2 days after DATE-END of the uncal file (whole minutes).

Usage: python -m groove.horizons '2015 GK56' path/to/uncal.fits

From Python:
    from groove.horizons import get_horizons_ephemeris
    ephem_file = get_horizons_ephemeris('2015 GK56', uncal_file)      # -> 2015GK56_ephem.txt in config.ephem_dir
"""
import argparse
import os, re
from datetime import datetime, timedelta

import requests
from astropy.io import fits

from . import config

ephem_dir = config.ephem_dir     # the ephemeris files

horizons_api = 'https://ssd.jpl.nasa.gov/api/horizons.api'
jwst = '500@-170'                      # Horizons code for JWST as the observer (body centre)


def get_horizons_ephemeris(target, uncal_file, out_dir=ephem_dir, label=None):
    """Write the Horizons ephemeris of `target` around the exposure in uncal_file to
    out_dir/{label}_ephem.txt and return its path.

    target: a small-body name or designation Horizons knows, e.g. '2015 GK56' or 'Arrokoth' (searched among
    small bodies only).
    label: start of the file name; default the target with everything but letters and digits removed
    ('2015 GK56' -> 2015GK56_ephem.txt). make_fake_ephemeris names the fake ephemerides after it (lower case).
    """
    if label is None:
        label = re.sub(r'[^A-Za-z0-9]', '', target)
    if '_' in label:
        raise ValueError("label can't contain '_' (make_fake_ephemeris takes the name up to the first '_')")

    hdr = fits.getheader(uncal_file)
    beg = datetime.fromisoformat(hdr['DATE-BEG']).replace(second=0, microsecond=0)
    end = datetime.fromisoformat(hdr['DATE-END'])
    start, stop = beg - timedelta(days=2), end.replace(second=0, microsecond=0) + timedelta(days=2)

    params = {'format': 'text',
              'COMMAND': f"'{target};'",           # ';': small bodies only
              'OBJ_DATA': "'YES'",
              'MAKE_EPHEM': "'YES'",
              'EPHEM_TYPE': "'OBSERVER'",
              'CENTER': f"'{jwst}'",
              'START_TIME': f"'{start:%Y-%m-%d %H:%M}'",
              'STOP_TIME': f"'{stop:%Y-%m-%d %H:%M}'",
              'STEP_SIZE': "'1 m'",                # 1-minute cadence
              'QUANTITIES': "'1,3,9'",             # astrometric RA/Dec (ICRF), RA/Dec rates, APmag and S-brt
              'ANG_FORMAT': "'HMS'",
              'EXTRA_PREC': "'YES'",
              'TIME_DIGITS': "'MINUTES'",
              'CSV_FORMAT': "'NO'"}
    response = requests.get(horizons_api, params=params, timeout=120)
    response.raise_for_status()
    text = response.text
    if '$$SOE' not in text:
        raise ValueError(f'Horizons returned no ephemeris for {target!r}:\n{text[-3000:]}')

    lines = text.splitlines(keepends=True)
    col_line = [i for i, l in enumerate(lines) if 'Date__(UT)__HR:MN' in l][0]
    soe = [i for i, l in enumerate(lines) if l.startswith('$$SOE')][0]
    eoe = [i for i, l in enumerate(lines) if l.startswith('$$EOE')][0]

    rows = []
    for l in lines[soe + 1:eoe]:
        fields = l.split()
        # date, time, then (if Horizons puts them there) the solar/lunar presence flags, which aren't numbers
        values = [f for f in fields[2:] if re.fullmatch(r'[-+]?[\d.]+', f) or f == 'n.a.']
        ra_h, ra_m, ra_s, dec_d, dec_m, dec_s, rate_ra, rate_dec, apmag = values[:9]
        rows.append(f'{fields[0]} {fields[1]} {ra_h} {ra_m} {ra_s} {dec_d} {dec_m} {dec_s} {apmag} {rate_ra} {rate_dec}\n')

    # column names in the order of the rows (Horizons puts the rates before APmag)
    lines[col_line] = (' Date__(UT)__HR:MN     R.A._________(ICRF)_________DEC    APmag  dRA*cosD d(DEC)/dt'
                       '   (rates in arcsec/hour)\n')

    os.makedirs(out_dir, exist_ok=True)
    out_file = f'{out_dir}/{label}_ephem.txt'
    with open(out_file, 'w') as fobj:
        fobj.writelines(lines[:col_line + 2])     # header, column names and the '*****' line under them
        fobj.writelines(rows)
    print(f'{out_file}: {len(rows)} rows, {rows[0][:17]} to {rows[-1][:17]} UT')
    return out_file


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('target', help="small-body name or designation, e.g. '2015 GK56'")
    parser.add_argument('uncal_file')
    parser.add_argument('--out-dir', default=ephem_dir)
    parser.add_argument('--label', default=None)
    args = parser.parse_args()
    get_horizons_ephemeris(args.target, args.uncal_file, out_dir=args.out_dir, label=args.label)
