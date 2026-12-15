#! /usr/bin/env python
"""Starting with a Horizons ephemeris file, modify and create an ephemeris for a fake target.
Also writes the Mirage moving target catalog (fake_tnos.cat in config.catalog_dir) that points to it.

Usage: python -m groove.ephemeris path/to/uncal.fits path/to/2015GK56_ephem.txt
           [--offset-ra 1.25] [--offset-dec 1.25] [--offset-unit arcsec] [--gwcs-file path/to/gwcs.asdf]
           --mag 23.8 [--delta-ra-per-time 0.288] [--delta-dec-per-time -0.036]
--offset-ra sets the number of fake targets; --offset-dec, --mag, --delta-ra-per-time and --delta-dec-per-time
take one value per fake target (or one value used for all of them).
The fake target's RA/Dec rate is delta_ra_per_time/delta_dec_per_time in arcsec/hour, on the sky (RA rate
multiplied by cos(Dec), as Horizons' dRA*cosD); without them it moves at the real target's rate.
The fake target's magnitude is mag (required): the magnitude in the uncal file's filter written to the Mirage catalog.

From Python:
    from groove.ephemeris import make_fake_ephemeris, make_fake_catalog
    fake_ephems = make_fake_ephemeris(uncal_file, ephem_file, mag=23.8)                  # offsets 1.25", 1.25"
    fake_ephems = make_fake_ephemeris(uncal_file, ephem_file, offset_ras=2., offset_decs=-1., mag=23.8)
    make_fake_catalog(uncal_file, ephem_file, fake_ephems, mag=23.8)
"""
import argparse
import os, sys
import asdf
from astropy.coordinates import SkyCoord
from astropy.io import fits
import astropy.units as u
from datetime import datetime, timedelta
import numpy as np

from . import config

catalog_dir = config.catalog_dir
ephem_dir = config.ephem_dir     # the ephemeris files


def per_target(values, nfake, name):
    """One value per fake target; a single value is used for all of them."""
    values = list(np.atleast_1d(values).astype(float))
    if len(values) == 1:
        return values * nfake
    if len(values) != nfake:
        raise ValueError(f'{name} has {len(values)} values but there are {nfake} fake targets')
    return values


def read_ephemeris_lines(ephem_file):
    """Return the lines of a Horizons ephemeris and the index of its column-name line."""
    with open(ephem_file) as fobj:
        lines = fobj.readlines()
    col_line = [i for i, l in enumerate(lines) if 'Date__(UT)__HR:MN' in l][0]
    return lines, col_line


def real_apmag(ephem_file, when):
    """Real target's apparent magnitude (APmag column) at `when`, interpolated between
    the ephemeris rows on either side."""
    lines, col_line = read_ephemeris_lines(ephem_file)
    times, mags = [], []
    for l in lines[col_line + 2:]:
        if '*****' in l:
            break
        fields = l.split()
        times.append(datetime.strptime(f'{fields[0]} {fields[1]}', '%Y-%b-%d %H:%M'))
        mags.append(float(fields[8]))
    t = np.array([(x - times[0]).total_seconds() for x in times])
    return float(np.interp((when - times[0]).total_seconds(), t, mags))


def real_target_rate(ephem_file, uncal_file):
    """RA and Dec rates of the real target in arcsec/hour on the sky (RA rate multiplied by cos(Dec)), at
    DATE-BEG rounded to the closest minute (as make_fake_ephemeris' base time): Horizons' dRA*cosD and
    d(DEC)/dt columns of that ephemeris row (columns 10 and 11, written by get_horizons_ephemeris).
    An ephemeris without these columns (e.g. examples/ephemeris/GK56_ephem.txt): the change in position from that row
    to the row 1 hour later, with the RA change multiplied by cos(Dec)."""
    _, col_line = read_ephemeris_lines(ephem_file)
    data = np.loadtxt(ephem_file, skiprows=col_line + 2, dtype='str', delimiter=None)

    date_beg = datetime.fromisoformat(fits.getheader(uncal_file)['DATE-BEG'])
    base_dt = date_beg.replace(second=0, microsecond=0)
    if date_beg - base_dt >= timedelta(seconds=30):
        base_dt += timedelta(minutes=1)
    tt = base_dt.strftime('%Y-%b-%d %H:%M').split(' ')
    idx = np.where((data[:, 0] == tt[0]) & (data[:, 1] == tt[1]))[0][0]

    if data.shape[1] >= 11:
        return float(data[idx, 9]), float(data[idx, 10])

    deets0 = data[idx]
    c0 = SkyCoord(ra=f"{deets0[2]}h{deets0[3]}m{deets0[4]}s", dec=f"{deets0[5]}d{deets0[6]}m{deets0[7]}s", frame='icrs')
    deets1 = data[idx + 60]
    c1 = SkyCoord(ra=f"{deets1[2]}h{deets1[3]}m{deets1[4]}s", dec=f"{deets1[5]}d{deets1[6]}m{deets1[7]}s", frame='icrs')

    cos_dec = np.cos(np.radians((c0.dec.deg + c1.dec.deg) / 2.))
    rate_ra, rate_dec = (c1.ra.deg - c0.ra.deg) * 3600. * cos_dec, (c1.dec.deg - c0.dec.deg) * 3600.
    return float(rate_ra), float(rate_dec)


def make_fake_ephemeris(uncal_file, ephem_file, offset_ras=1.25, offset_decs=1.25, offset_unit='arcsec',
                        delta_ra_per_time=None, delta_dec_per_time=None, out_dir=ephem_dir,
                        gwcs_file=None, mag=None):
    """Write one fake-target ephemeris per offset to out_dir (default config.ephem_dir) and return their paths.

    The fake target starts at the real target's position at DATE-BEG (rounded to the closest
    minute of the ephemeris' 1-minute step; exactly halfway rounds up) plus the offset, and moves at delta_ra_per_time/delta_dec_per_time
    arcsec/hour in RA/Dec on the sky (RA rate multiplied by cos(Dec), as Horizons' dRA*cosD: the RA coordinate
    changes by delta_ra_per_time / cos(Dec) per hour); None (default) is the real target's rate at DATE-BEG
    (real_target_rate). mag (required; a magnitude, one value or one
    per fake target) only goes into the file name (the magnitude itself is set in make_fake_catalog), so
    pass the same mag to both.

    offset_ras/offset_decs: offset of the fake target from the real target at the base time,
    one value or a list (one per fake target). Default 1.25 arcsec in RA and Dec.
    offset_unit = 'arcsec': the offsets are added directly to RA and Dec
                            (RA offset is in the RA coordinate, not multiplied by cos(Dec)).
    offset_unit = 'pixel':  the offsets are detector x/y offsets in pixels, converted to
                            RA/Dec with the gWCS in gwcs_file (an asdf file, e.g. from scripts/make_gwcs.py),
                            which must then be given.
    """
    if offset_unit not in ('arcsec', 'pixel'):
        raise ValueError(f"offset_unit must be 'arcsec' or 'pixel', not {offset_unit!r}")
    if offset_unit == 'pixel' and gwcs_file is None:
        raise ValueError("offset_unit='pixel' needs a gWCS: pass gwcs_file='path/to/..._gwcs.asdf'")
    offset_ras = list(np.atleast_1d(offset_ras).astype(float))
    nfake = len(offset_ras)
    offset_decs = per_target(offset_decs, nfake, 'offset_decs')
    if mag is None:
        raise ValueError('pass the fake target magnitude: mag=... (one value, or one per fake target)')
    mags = per_target(mag, nfake, 'mag')
    target = os.path.basename(ephem_file).split('_')[0].lower()     # GK56_ephem.txt -> gk56

    os.makedirs(out_dir, exist_ok=True)

    lines, col_line = read_ephemeris_lines(ephem_file)
    # Header is everything up to and including the '*****' line under the column names
    header = lines[0:col_line + 2]

    # Ephemeris rows as text (only the base row's RA/Dec is converted)
    data = np.loadtxt(ephem_file, skiprows=col_line + 2, dtype='str', delimiter=None)
    times = [datetime.strptime(f'{d} {t}', '%Y-%b-%d %H:%M') for d, t in data[:, :2]]

    # Base time: start of the exposure, rounded to the closest minute of the ephemeris' 1-minute step
    # (e.g. 15:12:55 -> 15:13:00, 15:12:05 -> 15:12:00; exactly halfway, 15:12:30, rounds up)
    date_beg = datetime.fromisoformat(fits.getheader(uncal_file)['DATE-BEG'])
    base_dt = date_beg.replace(second=0, microsecond=0)
    if date_beg - base_dt >= timedelta(seconds=30):
        base_dt += timedelta(minutes=1)
    tt = base_dt.strftime('%Y-%b-%d %H:%M').split(' ')
    base_idx = np.where((data[:, 0] == tt[0]) & (data[:, 1] == tt[1]))[0][0]
    base_time = times[base_idx]
    deets = data[base_idx]
    c0 = SkyCoord(ra=f"{deets[2]}h{deets[3]}m{deets[4]}s", dec=f"{deets[5]}d{deets[6]}m{deets[7]}s", frame='icrs')
    base_ra, base_dec = c0.ra.value, c0.dec.value

    # Fake target's RA/Dec rate (arcsec/hour, on the sky); not given: the real target's rate at base_time (real_target_rate)
    rate_ra, rate_dec = real_target_rate(ephem_file, uncal_file)
    rates_ra = per_target(rate_ra if delta_ra_per_time is None else delta_ra_per_time, nfake, 'delta_ra_per_time')
    rates_dec = per_target(rate_dec if delta_dec_per_time is None else delta_dec_per_time, nfake, 'delta_dec_per_time')

    print(base_time)

    # Convert each offset to (dRA, dDec) in degrees at the base position
    offset_ras_deg, offset_decs_deg, outfiles = [], [], []
    # e.g. _mag23.80_vra+0.288_vdec-0.036 (rates in arcsec/hour)
    mag_tags = [f'_mag{m:.2f}' for m in mags]
    tags = [f'{m}_vra{r_ra:+.3f}_vdec{r_dec:+.3f}' for m, r_ra, r_dec in zip(mag_tags, rates_ra, rates_dec)]
    if offset_unit == 'arcsec':
        for off_ra_as, off_dec_as, tag in zip(offset_ras, offset_decs, tags):
            offset_ras_deg.append(off_ra_as / 3600.)
            offset_decs_deg.append(off_dec_as / 3600.)
            outfiles.append(f'{out_dir}/{target}_offset_{off_ra_as:.2f}as_{off_dec_as:.2f}as{tag}_ephemeris.txt')
    else:
        with asdf.open(gwcs_file, lazy_load=False) as af:
            wcs = af.tree['wcs']
        base_x, base_y = wcs.invert(base_ra, base_dec)
        for offset_x, offset_y, tag in zip(offset_ras, offset_decs, tags):
            off_ra, off_dec = wcs(base_x + offset_x, base_y + offset_y)
            offset_ras_deg.append(float(off_ra) - base_ra)
            offset_decs_deg.append(float(off_dec) - base_dec)
            outfiles.append(f'{out_dir}/{target}_offset_{offset_x:.0f}px_{offset_y:.0f}px{tag}_ephemeris.txt')

    for outfile, offset_ra, offset_dec, r_ra, r_dec in zip(outfiles, offset_ras_deg, offset_decs_deg,
                                                           rates_ra, rates_dec):
        print(f'{outfile}: dRA = {offset_ra*3600:.3f}", dDec = {offset_dec*3600:.3f}", '
              f'rate ({r_ra}, {r_dec}) "/h')

        # arcsec/hour -> deg/s
        delta_ra_per_time = r_ra / 3600. / 3600.
        delta_dec_per_time = r_dec / 3600. / 3600.

        # All rows at once: positions, then one SkyCoord for the formatting. The RA rate is on the sky, so the
        # RA coordinate changes by it / cos(Dec)
        dt = np.array([(t - base_time).total_seconds() for t in times])
        new_dec = (base_dec + offset_dec) + (delta_dec_per_time * dt)
        new_ra = (base_ra + offset_ra) + (delta_ra_per_time * dt) / np.cos(np.radians(new_dec))
        radec_strs = SkyCoord(new_ra, new_dec, unit=u.deg).to_string('hmsdms')

        with open(outfile, 'w') as fobj:
            # Write the header
            for l in header:
                fobj.write(l)

            for t, radec in zip(times, radec_strs):
                new_ra_str, new_dec_str = radec.split(' ')
                new_ra_str = new_ra_str.replace('h', ' ')
                new_ra_str = new_ra_str.replace('m', ' ')
                new_ra_str = new_ra_str.replace('s', ' ')
                new_dec_str = new_dec_str.replace('d', ' ')
                new_dec_str = new_dec_str.replace('m', ' ')
                new_dec_str = new_dec_str.replace('s', ' ')
                rowtime = t.strftime("%Y-%b-%d %H:%M")
                rowstr = f'{rowtime} {new_ra_str} {new_dec_str} {24.555}\n'
                fobj.write(rowstr)

    return outfiles


def make_fake_catalog(uncal_file, ephem_file, fake_ephem_files,
                      cat_file=f'{catalog_dir}/fake_tnos.cat', mag=None):
    """Write the Mirage moving target catalog for the fake targets and return its path.

    The magnitude column is named after the uncal file's FILTER/PUPIL, and each fake target's
    magnitude is mag (required; one value per fake target, or one value for all of them).
    ephem_file (the real target's ephemeris) is not used; it is kept so existing calls still work.
    """
    h0 = fits.getheader(uncal_file)
    if mag is None:
        raise ValueError('pass the fake target magnitude: mag=... (one value, or one per fake target)')
    fake_mags = per_target(mag, len(fake_ephem_files), 'mag')
    print(f'fake mags = {[round(float(m), 3) for m in fake_mags]}')

    # One row per fake target, positions taken from its ephemeris
    mag_col = f"nircam_{h0['FILTER']}_{h0['PUPIL']}_magnitude".lower()
    os.makedirs(os.path.dirname(os.path.abspath(cat_file)), exist_ok=True)
    with open(cat_file, 'w') as fobj:
        fobj.write('#\n#abmag\n#\n#\n')
        fobj.write('# List of point sources to create as moving targets (KBOs, asteroids, etc)\n')
        fobj.write('# Positions and velocities come from the ephemeris_file of each source.\n')
        fobj.write(f'index   x_or_RA    y_or_Dec   {mag_col}  x_or_RA_velocity   y_or_Dec_velocity   ephemeris_file\n')
        for i, (outfile, mag) in enumerate(zip(fake_ephem_files, fake_mags)):
            fobj.write(f'{i+1:05d}       nan        nan            {mag:.3f}             nan                 nan               {outfile}\n')
    print(cat_file)
    return cat_file


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('uncal_file', help='real uncal.fits exposure')
    parser.add_argument('ephem_file', help='Horizons ephemeris of the real target')
    parser.add_argument('--offset-ra', type=float, nargs='+', default=[1.25],
                        help='RA (or x) offset of each fake target from the real target, in --offset-unit (default 1.25)')
    parser.add_argument('--offset-dec', type=float, nargs='+', default=[1.25],
                        help='Dec (or y) offset of each fake target from the real target, in --offset-unit (default 1.25)')
    parser.add_argument('--offset-unit', choices=['arcsec', 'pixel'], default='arcsec',
                        help='unit of the offsets (default arcsec)')
    parser.add_argument('--gwcs-file', default=None,
                        help='gWCS asdf file, needed with --offset-unit pixel')
    parser.add_argument('--mag', type=float, nargs='+', required=True,
                        help="magnitude of each fake target, in the uncal file's filter")
    parser.add_argument('--delta-ra-per-time', type=float, nargs='+', default=None,
                        help="RA rate of each fake target in arcsec/hour on the sky, multiplied by cos(Dec) (default: the real target's)")
    parser.add_argument('--delta-dec-per-time', type=float, nargs='+', default=None,
                        help="Dec rate of each fake target in arcsec/hour (default: the real target's)")
    args = parser.parse_args()

    fake_ephems = make_fake_ephemeris(args.uncal_file, args.ephem_file, args.offset_ra, args.offset_dec,
                                      offset_unit=args.offset_unit, delta_ra_per_time=args.delta_ra_per_time,
                                      delta_dec_per_time=args.delta_dec_per_time, mag=args.mag, gwcs_file=args.gwcs_file)
    make_fake_catalog(args.uncal_file, args.ephem_file, fake_ephems, mag=args.mag)
