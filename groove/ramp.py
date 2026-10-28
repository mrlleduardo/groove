"""Mirage seed image -> the fake target's linear ramp (Mirage's frame_to_ramp), on a zeroed dark.

Usage: python -m groove.ramp path/to/mirage.yaml
From Python:
    from groove.ramp import make_ramp, prepare_dark
    fake_ramp = make_ramp(yaml_file, seed=seed, in_memory=True)     # RampModel
"""
import os, sys

from glob import glob

# installed Mirage, with the altered files in patched/ loaded in place of the installed ones (import groove)
from . import config

from mirage.ramp_generator.obs_generator import Observation
from mirage.imaging_simulator import ImgSim
from mirage.dark.dark_prep import DarkPrep
from mirage.utils.read_fits import Read_fits
from mirage.utils import utils, siaf_interface, file_io
from mirage.utils import set_telescope_pointing_separated as stp
from mirage import imaging_simulator
from mirage.apt import apt_inputs
from mirage.yaml import yaml_generator

from mirage.seed_image import catalog_seed_image
from mirage.utils.constants import MEAN_GAIN_VALUES
print(catalog_seed_image.__file__)

from types import SimpleNamespace

import numpy as np
import yaml
from astropy.io import fits
from stdatamodels.jwst.datamodels import RampModel

"""
in_memory=False: It reads only the header of the 3.7 GB linearized dark. It only used four header keywords, READPATT and the frame size, but was loading the whole file each run. This applies in both modes.
It uses DarkPrep's in-memory result instead of reading its 1.1 GB file back, and DarkPrep doesn't write that file
(..._linear_dark_prep_object.fits): the prepared dark stays in memory only. It is made once per uncal exposure
(prepare_dark) and reused by every make_ramp call for that exposure. This applies in both modes too.
seed=... uses the seed straight from make_seed instead of reading the 2 GB file.
in_memory=True returns the fake ramp as a RampModel instead of writing the 0.55 GB frame_to_ramp.fits.
"""

# Prepared darks, one per uncal exposure (and the readout it is made for), kept in memory
_dark_preps = {}

def prepare_dark(loc):
    """Mirage's prepared dark for the yaml file `loc`, zeroed (only the fake's signal is kept in the ramp).
    It is made once per uncal exposure and kept in memory: later calls for the same exposure return the
    same one (make_ramp only reads it). Call it before starting parallel workers, so that they share
    this one copy (1.1 GB) instead of each making its own."""
    with open(loc) as yf:
        data = yaml.safe_load(yf)
    key = (os.path.basename(data['Output']['file']), data['Reffiles']['linearized_darkfile'],
           data['Readout']['readpatt'], data['Readout']['ngroup'], data['Readout']['nint'],
           data['Readout']['array_name'])
    if key not in _dark_preps:
        dark = DarkPrep()
        dark.paramfile = loc
        # Keep the prepared dark in memory only (dark.prepDark): DarkPrep would also write it
        # to ..._linear_dark_prep_object.fits (1.1 GB), which nothing reads
        writeto = fits.HDUList.writeto
        def skip_dark_prep_file(hdulist, name, *args, **kwargs):
            if str(name).endswith('_linear_dark_prep_object.fits'):
                return
            return writeto(hdulist, name, *args, **kwargs)
        fits.HDUList.writeto = skip_dark_prep_file
        try:
            dark.prepare()
        finally:
            fits.HDUList.writeto = writeto

        prep = dark.prepDark
        prep.data *= 0.
        prep.sbAndRefpix *= 0.
        prep.zeroframe *= 0.
        prep.zero_sbAndRefpix *= 0.
        _dark_preps[key] = prep
    return _dark_preps[key]

def make_ramp(loc, seed=None, in_memory=False):
    """Turn the Mirage seed image for the yaml file `loc` into a linear ramp
    ({fn}_frame_to_ramp.fits in Output.directory) and return its path.

    seed: (seed image, segmentation map, header keywords) from make_seed(..., in_memory=True);
          if None, the seed image file is read.
    in_memory: return the ramp as a RampModel instead of writing frame_to_ramp.fits."""
    with open(loc) as yf:
        data = yaml.safe_load(yf)
    filt = data['Readout']['filter']
    pupil = data['Readout']['pupil']

    # Mirage names its outputs after Output.file and writes them to Output.directory
    fn = os.path.basename(data['Output']['file']).replace('.fits', '')
    out_dir = data['Output']['directory']
    print(fn)

    img_sim = f'{out_dir}/{fn}_{filt}_{pupil}_final_seed_image.fits'

    ob = Observation()
    ob.paramfile = loc
    ob.read_parameter_file()
    ob.subdict = utils.read_subarray_definition_file(ob.params['Reffiles']['subarray_defs'])
    ob.params = utils.get_subarray_info(ob.params, ob.subdict)
    # exit()
    # ob.readpattern_check()

    ob.linDark = [ob.params['Reffiles']['linearized_darkfile']]
    # Only the header (and frame size) of the ~3.7 GB linearized dark is used: don't read its data
    lin_hdr = fits.getheader(ob.linDark[0])
    ob.linear_dark = SimpleNamespace(header={key: lin_hdr.get(key) for key in Read_fits().translate})
    sci_hdr = fits.getheader(ob.linDark[0], 'SCI')
    ob.detector = ob.linear_dark.header['DETECTOR']
    ob.instrument = ob.linear_dark.header['INSTRUME']
    ob.fastaxis = ob.linear_dark.header['FASTAXIS']
    ob.slowaxis = ob.linear_dark.header['SLOWAXIS']

    ob.ra = float(ob.params['Telescope']['ra'])
    ob.dec = float(ob.params['Telescope']['dec'])
    instrument_siaf = siaf_interface.get_instance('NIRCam')
    ob.local_roll, ob.attitude_matrix, ob.ffsize, \
                ob.subarray_bounds = siaf_interface.get_siaf_information(instrument_siaf,
                                                                         ob.params['Readout']['array_name'],
                                                                         ob.ra, ob.dec,
                                                                         ob.params['Telescope']['rotation'])

    ob.resets_before_exp()
    ob.check_params()

    if seed is None:
        ob.seed_image, ob.segmap, ob.seedheader = ob.read_seed(img_sim)
    else:
        ob.seed_image, ob.segmap, ob.seedheader = seed

    dark = prepare_dark(loc)        # zeroed prepared dark, made once per uncal exposure (in memory)
    # ob.dark_setup()

    runStep = {'cosmicray': 0.}
    ob.runStep = runStep

    det=ob.params['Readout']['array_name'].split('_')[0].lower()
    ob.gain = MEAN_GAIN_VALUES['nircam'][det] ##this gets the default gain values

    tmpy, tmpx = sci_hdr['NAXIS2'], sci_hdr['NAXIS1']

    ob.frametime = utils.calc_frame_time(ob.instrument, ob.params['Readout']['array_name'],
                                         tmpx, tmpy, ob.params['Readout']['namp'])
    ob.ramptime = ob.frametime * (1 + ob.params['Readout']['ngroup'] * 
                                  (ob.params['Readout']['nframe'] + ob.params['Readout']['nskip']))
    ob.rampexptime = ob.frametime * (ob.params['Readout']['ngroup'] * 
                                     (ob.params['Readout']['nframe']+ob.params['Readout']['nskip']))


    print(ob.seed_image.shape)

    # Seed image is (nint, nframe, y, x); make one ramp and one (zeroed) zeroframe per integration
    nint = ob.seed_image.shape[0]
    ny, nx = ob.seed_image.shape[-2:]
    print(f'{nint} integrations')

    outramps = []
    for i in range(nint):
        outramp, zeroframe = ob.frame_to_ramp(ob.seed_image[i]) ###adds poisson noise to seed image. Outputs ramp and zeroframe.
        outramps.append(outramp)

    allramp = np.stack(outramps, axis=0)
    frame0 = np.zeros((nint, ny, nx))

    lin_outramp, lin_zeroframe, lin_sbAndRefpix = ob.add_synthetic_to_dark(allramp, dark, syn_zeroframe=frame0)

    if in_memory:
        # Only the data are used when the fake is added in detector1
        print('Done!')
        return RampModel(data=np.asarray(lin_outramp, dtype=np.float32))

    linearrampfile = f'{out_dir}/{fn}_frame_to_ramp.fits'

    ob.save_DMS(lin_outramp, lin_zeroframe, linearrampfile, mod='ramp',
                 err_ext=None, group_dq=None, pixel_dq=None)
 
    stp.add_wcs(linearrampfile, roll=ob.params['Telescope']['rotation'])
                # , pc1_1=ob.params['Output']['pc1_1'], 
                # pc1_2=ob.params['Output']['pc1_2'], pc2_1=ob.params['Output']['pc2_1'], pc2_2=ob.params['Output']['pc2_2'])

    print('Done!')
    return linearrampfile


if __name__ == '__main__':
    make_ramp(sys.argv[1])
