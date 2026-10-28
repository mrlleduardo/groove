#! /usr/bin/env python
"""Split a multi-integration uncal.fits into one uncal file per integration.

Follows the JWST segmented-exposure convention: each file keeps the integration range it came from
in INTSTART/INTEND (integration_start/end). NINTS is set to 1 so that get_yaml makes a 1-integration
Mirage simulation. The exposure start (EXPSTART, DATE-BEG, DATE-OBS/TIME-OBS) is moved to the start
of that integration, keeping the same offset (the reset frame) between the exposure start and the
start of the integration as in the original file, so integration 1 keeps the original times.
Each file keeps its own name in FILENAME (..._int2_uncal.fits); the modified Mirage maps it back to the
exposure's tweakreg gWCS (..._tweakreg_gwcs.asdf).

Usage: python -m groove.split_integrations path/to/uncal.fits [out_dir]
From Python:
    from groove.split_integrations import split_integrations
    files = split_integrations(uncal_file, out_dir)   # [..._int1_uncal.fits, ..._int2_uncal.fits, ...]
"""
import os, sys
from datetime import datetime, timedelta

from . import config
from stdatamodels.jwst import datamodels


def split_integrations(uncal_file, out_dir=config.uncal_ints_dir):
    """Write one uncal file per integration to out_dir (default config.uncal_ints_dir) and return their paths."""
    os.makedirs(out_dir, exist_ok=True)
    m = datamodels.Level1bModel(uncal_file)
    nint = m.data.shape[0]
    exp, obs = m.meta.exposure, m.meta.observation
    int_times = m.int_times

    # reset frame(s) between the exposure start and the start of integration 1, in days
    reset_offset = int_times['int_start_MJD_UTC'][0] - exp.start_time

    outfiles = []
    for i in range(1, nint + 1):
        s = m.copy()
        s.data = m.data[i - 1:i].copy()
        s.group = m.group[m.group['integration_number'] == i]
        s.int_times = int_times[int_times['integration_number'] == i]

        # exposure = this integration (start = its start minus the reset offset)
        start = int_times['int_start_MJD_UTC'][i - 1] - reset_offset
        end = int_times['int_end_MJD_UTC'][i - 1]
        shift = timedelta(days=start - exp.start_time)
        s.meta.exposure.start_time = start
        s.meta.exposure.end_time = end
        s.meta.exposure.mid_time = (start + end) / 2
        s.meta.exposure.duration = (end - start) * 86400.
        s.meta.exposure.nints = 1
        s.meta.exposure.integration_start = i
        s.meta.exposure.integration_end = i

        beg = datetime.fromisoformat(obs.date_beg) + shift
        s.meta.observation.date_beg = beg.isoformat(timespec='milliseconds')
        s.meta.observation.date_end = (beg + timedelta(days=end - start)).isoformat(timespec='milliseconds')
        s.meta.observation.date = beg.strftime('%Y-%m-%d')
        s.meta.observation.time = beg.strftime('%H:%M:%S.%f')[:-3]

        out = os.path.join(out_dir, os.path.basename(uncal_file).replace('_uncal.fits', f'_int{i}_uncal.fits'))
        s.save(out)
        outfiles.append(out)
        print(out)
    return outfiles


if __name__ == '__main__':
    split_integrations(*sys.argv[1:3])
