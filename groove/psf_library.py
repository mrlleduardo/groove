#! /usr/bin/env python
"""Gridded PSF library for Mirage, made with STPSF from the OPD measured closest to the observation date.

Callable version of
/arc/projects/jwst-tnos/crds_cache_June2026/mirage_data/nircam/gridded_psf_library/create_gridded_psfs_2026STPSF.py
for one detector and filter (that script loops over all SW detectors with a fixed OPD date).

Files go to $MIRAGE_DATA/nircam/gridded_psf_library (the gridded PSF library folder of Mirage's
reference data, made when Mirage is installed):
    gridded_psf_library/nircam_<det>_<filter>_<pupil>_fovp<N>_samp5_npsf<N>_predicted_realization0_<date>.fits
    gridded_psf_library/psf_wings/nircam_<det>_<filter>_<pupil>_fovp401_samp1_predicted_realization0_<date>.fits
<date> is the observation date (e.g. 2023-01-25T01-11-54.751); the altered Mirage
(patched/mirage/psf/psf_selection.py) picks the files with the observation's date.
If the library for that date/detector/filter already exists it is not made again.
There is no locking: before parallel runs (the MCMC), make the library once first (make_fake_mcmc_GK56.ipynb
does this before starting the workers), so the workers only find it.

Usage: python -m groove.psf_library path/to/uncal.fits
From Python:
    from groove.psf_library import make_psf_library
    psf_dir = make_psf_library('2023-01-25T01:11:54.751', 'NRCB2', 'F150W2', 'CLEAR')   # -> Mirage psfpath
"""
import os, sys
import shutil

from . import config        # STPSF_PATH: before stpsf is imported
import stpsf as webbpsf
from astropy.io import fits

# Units are pixels
all_fovs = {'F070W/CLEAR': 47,
            'F090W/CLEAR': 49,
            'F115W/CLEAR': 53,
            'F140M/CLEAR': 59,
            'F150W2/CLEAR': 59,
            'F150W/CLEAR': 59,
            'F162M/CLEAR': 61,
            'F164N/CLEAR': 63,
            'F182M/CLEAR': 65,
            'F187N/CLEAR': 67,
            'F200W/CLEAR': 69,
            'F210M/CLEAR': 71,
            'F212N/CLEAR': 71,
            'F250M/CLEAR': 41,
            'F277W/CLEAR': 43,
            'F300M/CLEAR': 47,
            'F322W2/CLEAR': 47,
            'F323N/CLEAR': 49,
            'F335M/CLEAR': 51,
            'F356W/CLEAR': 53,
            'F360M/CLEAR': 53,
            'F405N/CLEAR': 59,
            'F410M/CLEAR': 59,
            'F430M/CLEAR': 61,
            'F444W/CLEAR': 61,
            'F460M/CLEAR': 65,
            'F466N/CLEAR': 65,
            'F470N/CLEAR': 67,
            'F480M/CLEAR': 67}

# pupil-wheel filters and the filter-wheel filter they are crossed with
nrc_crossing_filters = {'F162M': 'F150W2', 'F164N': 'F150W2',
                        'F323N': 'F322W2', 'F405N': 'F444W',
                        'F466N': 'F444W', 'F470N': 'F444W'}

oversample = 5
opd = 'predicted'       # Mirage looks for psfwfe ('predicted') and psfwfegroup (0) in the file name
realization = 0


def make_psf_library(date_obs, detector, filter_name, pupil_name, out_dir=None):
    """Make the gridded PSF library (and PSF wings) for one detector and filter/pupil, with the OPD
    measured closest to date_obs, and return its folder (Mirage's psfpath).

    date_obs: observation date and time, e.g. '2023-01-25T01:11:54.751' (the uncal's DATE-BEG)
    detector: e.g. 'NRCB2' (LW: 'NRCB5'); filter_name/pupil_name: the uncal's FILTER and PUPIL
    out_dir: default $MIRAGE_DATA/nircam/gridded_psf_library
    """
    if out_dir is None:
        out_dir = os.path.join(os.environ['MIRAGE_DATA'], 'nircam', 'gridded_psf_library')
    filter_name, pupil_name, detector = filter_name.upper(), pupil_name.upper(), detector.upper()
    lib_dir = out_dir
    os.makedirs(os.path.join(lib_dir, 'psf_wings'), exist_ok=True)

    # STPSF filter: the pupil-wheel filter if there is one (e.g. F150W2 + F162M -> F162M)
    if pupil_name in nrc_crossing_filters:
        stpsf_filter = pupil_name
    elif pupil_name == 'CLEAR':
        stpsf_filter = filter_name
    else:
        raise ValueError(f'pupil {pupil_name} not supported (only CLEAR or a pupil-wheel filter)')

    fov = all_fovs[f'{stpsf_filter}/CLEAR']
    wavelength = int(stpsf_filter[1:4])
    number_of_psfs = 9 if wavelength < 250 else 16
    wing_fov = 401
    wing_oversample = 1

    # observation date at the end of the file names (Mirage's psf_selection looks for it)
    date_tag = date_obs.replace(':', '-')
    outfile = (f'nircam_{detector.lower()}_{filter_name.lower()}_{pupil_name.lower()}_fovp{fov}_samp{oversample}'
               f'_npsf{number_of_psfs}_{opd}_realization{realization}_{date_tag}.fits')
    wing_outfile = (f'psf_wings/nircam_{detector.lower()}_{filter_name.lower()}_{pupil_name.lower()}'
                    f'_fovp{wing_fov}_samp{wing_oversample}_{opd}_realization{realization}_{date_tag}.fits')
    if os.path.exists(os.path.join(lib_dir, outfile)) and os.path.exists(os.path.join(lib_dir, wing_outfile)):
        return lib_dir

    nrc = webbpsf.NIRCam()
    # Use the OPD measured closest to the observation date
    nrc.load_wss_opd_by_date(date_obs, plot=False)
    nrc.filter = stpsf_filter
    nrc.detector = detector
    if stpsf_filter == "F150W2":
        # Work around for known issue in STPSF when simulating F150W2 PSFs
        nrc.SHORT_WAVELENGTH_MAX = 2.5e-6

    print('Output file is: {}'.format(outfile))
    nrc.psf_grid(num_psfs=number_of_psfs, all_detectors=False, oversample=oversample,
                 fov_pixels=fov, add_distortion=True, save=True, outdir=lib_dir, outfile=outfile)
    # psf_grid adds _<detector> to the file name
    auto_output = outfile.replace('.fits', '_{}.fits'.format(detector.lower()))
    shutil.move(os.path.join(lib_dir, auto_output), os.path.join(lib_dir, outfile))

    # Create psf wings file
    print('PSF_wings output file is: {}'.format(wing_outfile))
    nrc_wing = webbpsf.NIRCam()
    # Use the OPD measured closest to the observation date
    nrc_wing.load_wss_opd_by_date(date_obs, plot=False)
    if stpsf_filter == "F150W2":
        # Work around for known issue in STPSF when simulating F150W2 PSFs
        nrc_wing.SHORT_WAVELENGTH_MAX = 2.5e-6
    nrc_wing.filter = stpsf_filter
    nrc_wing.detector = detector
    nrc_wing.calc_psf(fov_pixels=wing_fov, oversample=wing_oversample, add_distortion=True,
                      outfile=os.path.join(lib_dir, wing_outfile))
    return lib_dir


if __name__ == '__main__':
    h0 = fits.getheader(sys.argv[1])
    # same date and detector as make_seed (from the yaml: DATE-OBS, TIME-OBS, APERNAME), e.g. NRCB2_FULL -> NRCB2
    print(make_psf_library(f"{h0['DATE-OBS']}T{h0['TIME-OBS']}", h0['APERNAME'].split('_')[0], h0['FILTER'], h0['PUPIL']))
