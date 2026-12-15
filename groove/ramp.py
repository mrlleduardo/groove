"""Mirage seed image -> the fake target's linear ramp (Mirage's frame_to_ramp); no dark is added.

Usage: python -m groove.ramp path/to/mirage.yaml
From Python:
    from groove.ramp import make_ramp
    fake_ramp = make_ramp(yaml_file, seed=seed, in_memory=True)     # RampModel
"""
import os, sys

from glob import glob

# installed Mirage, with the altered files in patched/ loaded in place of the installed ones (import groove)
from . import config

from mirage.ramp_generator.obs_generator import Observation
from mirage.imaging_simulator import ImgSim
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
No dark is added: the fake's ramp is only its own signal with Poisson noise (the real uncal it is added to
in detector1 already has the dark current, read noise and bias). Mirage's prepared dark used to be added here,
zeroed, which changed nothing, so it was removed (prepare_dark, Mirage's DarkPrep and add_synthetic_to_dark).
seed=... uses the seed straight from make_seed instead of reading the 2 GB file.
in_memory=True returns the fake ramp as a RampModel instead of writing the 0.55 GB frame_to_ramp.fits.
"""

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

    # the fake's ramp (no dark added) and a zero zeroframe
    lin_outramp = np.stack(outramps, axis=0)
    lin_zeroframe = np.zeros((nint, ny, nx))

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
