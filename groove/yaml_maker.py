#! /usr/bin/env python
"""Make a Mirage input yaml file for an uncal.fits file, filled in from the header of the
uncal file. Detector-dependent settings (linearized dark, cosmic ray library) are picked
from the DETECTOR keyword. The yaml is written to config.yaml_dir.

Usage: python -m groove.yaml_maker path/to/jwXXXXXXXXXXXX_XXXXX_XXXXX_nrcXX_uncal.fits

From Python:
    from groove.yaml_maker import make_yaml
    yaml_file = make_yaml(uncal_file)
"""

import sys, os, glob
import importlib.util
from astropy.io import fits
import yaml

from . import config

catalog_dir = config.catalog_dir
yaml_dir = config.yaml_dir
output_dir = config.sim_dir

# config files of the installed mirage package
config_dir = os.path.join(importlib.util.find_spec('mirage').submodule_search_locations[0], 'config')

def make_yaml(uncal_file, moving_target_list=os.path.join(catalog_dir, 'fake_tnos.cat'),
              yaml_dir=yaml_dir, output_dir=output_dir):
    """Write the Mirage yaml for uncal_file to yaml_dir (default config.yaml_dir) and return its path.
    Darks, cosmic rays and PSFs come from $MIRAGE_DATA/nircam (MIRAGE_DATA: see config.py)."""
    mirage_data = os.path.join(os.environ['MIRAGE_DATA'], 'nircam')
    fname = os.path.basename(uncal_file).replace('_uncal.fits','')

    with fits.open(uncal_file) as fn:
        h0 = fn[0].header
        h1 = fn[1].header

    # NRCB2 -> B2, NRCBLONG -> B5
    det = h0['DETECTOR'].upper().replace('NRC', '').replace('LONG', '5')

    # Use the first (sorted) linearized dark for this detector
    linearized_dark = sorted(glob.glob(os.path.join(mirage_data, 'darks', 'linearized', det, '*.fits')))[0]

    data = {}

    data['Inst'] = {
        'instrument': 'NIRCAM',
        'mode': 'imaging',
        'use_JWST_pipeline': True,
    }

    data['Readout'] = {
        'readpatt': h0['READPATT'],
        'ngroup': h0['NGROUPS'],
        'nint': h0['NINTS'],
        'namp': h0['NOUTPUTS'],
        'resets_bet_ints': h0['NRESETS'],
        'array_name': h0['APERNAME'],
        'intermediate_aperture': 'None',
        'PPS_aperture': h0['PPS_APER'],
        'filter': h0['FILTER'],
        'pupil': h0['PUPIL'],
    }

    data['Reffiles'] = {
        'dark': 'None',
        'linearized_darkfile': linearized_dark,
        'badpixmask': 'crds',
        'superbias': 'crds',
        'linearity': 'crds',
        'saturation': 'crds',
        'gain': 'crds',
        'pixelflat': 'crds',
        'illumflat': 'None',
        'astrometric': 'crds',
        'photom': 'crds',
        'ipc': 'crds',
        'invertIPC': True,
        'occult': 'None',
        'transmission': 'crds',
        'subarray_defs': os.path.join(config_dir, 'NIRCam_subarray_definitions.list'),
        'readpattdefs': os.path.join(config_dir, 'nircam_read_pattern_definitions.list'),
        'crosstalk': os.path.join(config_dir, 'xtalk20150303g0.errorcut.txt'),
        'filtpupilcombo': os.path.join(config_dir, 'nircam_filter_pupil_pairings.list'),
        'filter_wheel_positions': os.path.join(config_dir, 'nircam_filter_and_pupil_wheel_positions.txt'),
        'flux_cal': os.path.join(config_dir, 'NIRCam_zeropoints.list'),
        'filter_throughput': os.path.join(config_dir, 'placeholder.txt'),
    }

    data['nonlin'] = {
        'limit': 60000.0,
        'accuracy': 1.0e-06,
        'maxiter': 10,
        'robberto': False,
    }

    data['cosmicRay'] = {
        'path': os.path.join(mirage_data, 'cosmic_ray_library'),
        'library': 'SUNMAX',
        'scale': 0.0,
        'suffix': f'IPC_NIRCam_{det}',
        'seed': 3869200463,
    }

    data['simSignals'] = {
        'pointsource': config.pointsource_catalog,
        'gridded_psf_library_row_padding': 4,
        'psf_wing_threshold_file': os.path.join(config_dir, 'nircam_psf_wing_rate_thresholds.txt'),
        'add_psf_wings': False,
        'psfpath': os.path.join(mirage_data, 'gridded_psf_library'),
        'psfwfe': 'predicted',
        'psfwfegroup': 0,
        'galaxyListFile': 'none',
        'extended': 'None',
        'extendedscale': 1.0,
        'extendedCenter': '1024,1024',
        'PSFConvolveExtended': True,
        'movingTargetList': moving_target_list,
        'movingTargetSersic': 'None',
        'movingTargetExtended': 'None',
        'movingTargetToTrack': 'None',
        'tso_imaging_catalog': 'None',
        'tso_grism_catalog': 'None',
        'zodiacal': 'None',
        'zodiscale': 1.0,
        'scattered': 'None',
        'scatteredscale': 1.0,
        'bkgdrate': 0.0,
        'poissonseed': 2063289472,
        'photonyield': True,
        'pymethod': True,
        'expand_catalog_for_segments': False,
        'use_dateobs_for_background': False,
        'signal_low_limit_for_segmap': 0.031,
        'signal_low_limit_for_segmap_units': 'ADU/sec',
        'add_ghosts': True,
        'PSFConvolveGhosts': False,
    }

    data['Telescope'] = {
        'ra': h1['CRVAL1'],
        'dec': h1['CRVAL2'],
        'rotation': h1['ROLL_REF'],
        'tracking': 'non-sidereal' if h0['TARGTYPE'].upper() == 'MOVING' else 'sidereal',
    }

    data['Output'] = {
        'directory': output_dir,
        'file': h0['FILENAME'],
        'datatype': 'linear',
        'format': 'DMS',
        'save_intermediates': False,
        'grism_source_image': False,
        'unsigned': True,
        'dmsOrient': True,
        'program_number': h0['PROGRAM'],
        'title': h0['TITLE'],
        'PI_Name': h0['PI_NAME'],
        'Proposal_category': h0['CATEGORY'],
        'Science_category': h0['SCICAT'],
        'target_name': h0['TARGPROP'],
        'target_ra': h0['TARG_RA'],
        'target_dec': h0['TARG_DEC'],
        'observation_number': h0['OBSERVTN'],
        'observation_label': h0['OBSLABEL'],
        'visit_number': h0['VISIT'],
        'visit_group': h0['VISITGRP'],
        'visit_id': h0['VISIT_ID'],
        'sequence_id': h0['SEQ_ID'],
        'activity_id': h0['ACT_ID'],
        'exposure_number': '0000' + h0['EXPOSURE'],
        'obs_id': h0['OBS_ID'],
        'date_obs': h0['DATE-OBS'],
        'time_obs': h0['TIME-OBS'],
        'primary_dither_type': h0['PATTTYPE'],
        # Some headers (e.g. parallels) have no subpixel dither keywords; treat as no subpixel dither
        'total_primary_dither_positions': h0.get('PRIDTPTS', h0['NUMDTHPT']),
        'primary_dither_position': h0['PATT_NUM'],
        'subpix_dither_type': h0.get('SUBPXPAT', 'NONE'),
        'total_subpix_dither_positions': h0.get('SUBPXPTS', 1),
        'subpix_dither_position': 1,
        'xoffset': h0['XOFFSET'],
        'yoffset': h0['YOFFSET'],
    }

    os.makedirs(output_dir, exist_ok=True)
    os.makedirs(yaml_dir, exist_ok=True)
    outfile = os.path.join(yaml_dir, f'{fname}.yaml')
    with open(outfile, 'w') as file:
        yaml.dump(data, file, sort_keys=False)

    print(outfile)
    return outfile


if __name__ == '__main__':
    make_yaml(sys.argv[1])
