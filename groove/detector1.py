"""calwebb_detector1 on the real uncal file, with the fake target's linear ramp added after the
linearity step (modified jwst 3.0.0: patched/jwst/pipeline/calwebb_detector1.py, loaded in place of
the installed one). By default the steps after linearity run on a 256 x 256 px cutout around the target.

Usage: python -m groove.detector1 path/to/uncal.fits path/to/fake_frame_to_ramp.fits [x y]
    (x y: the cutout's centre, a 0-based full-frame pixel near the real target; without them, the full frame)
From Python:
    from groove.detector1 import run_detector1, linearize
    lin = linearize(uncal_file)                     # the steps up to linearity, once per uncal
    ramp = run_detector1(uncal_file, fake_ramp, center=(189, 1241), linearized=lin, in_memory=True)  # RampModel
"""
import os, sys

import numpy as np
from astropy.io import fits

# installed jwst 3.0.0, with the fake ramp added after the linearity step in the altered
# patched/jwst/pipeline/calwebb_detector1.py (loaded in place of the installed one; import groove)
from . import config, overlay
from jwst.pipeline import calwebb_detector1
from jwst.pipeline.calwebb_detector1 import Detector1Pipeline
from jwst.dark_current.dark_current_step import dark_output_data_2_ramp_model
from stcal.dark_current import dark_sub
from stdatamodels.jwst import datamodels
print(calwebb_detector1.__file__)
if not calwebb_detector1.__file__.startswith(overlay.patched_dir):
    raise ImportError(f'jwst was already imported, with calwebb_detector1 from {calwebb_detector1.__file__}. '
                      f'Import groove before anything imports jwst (e.g. Mirage).')

sim_dir = config.sim_dir


# params = {'jump' : {'save_results': True},
#          }

# cutout runs: size (px) of the square cutout, and the largest radius (px)
# the jump step flags around a snowball (its max_extended_radius argument); full-frame runs keep the
# pipeline's value (200 in the CRDS parameters)
cutout_size = 256
cutout_max_extended_radius = 50

# step settings that differ from the pipeline's (cutout and full-frame runs): clean_flicker_noise
# (1/f noise removal), charge_migration and persistence are turned on; the pipeline skips them by default.
# persistence_time: groups up to 900 s after a pixel first saturates are flagged PERSISTENCE (without it,
# the persistence step does nothing)
step_overrides = {'clean_flicker_noise': {'skip': False},
                  'charge_migration': {'skip': False},
                  'persistence': {'skip': False, 'persistence_time': 900}}


def _pipeline(uncal, output_dir):
    """Detector1Pipeline set up the same way as Detector1Pipeline.call (including the CRDS parameter
    reference files), so the steps run with the same settings, plus step_overrides."""
    config, config_file = Detector1Pipeline.build_config(uncal, save_results=False, save_calibrated_ramp=False,
                                                         output_dir=output_dir)
    config.pop('class', None)
    pipe = Detector1Pipeline.from_config_section(config, name=config.get('name', None), config_file=config_file)
    for step, pars in step_overrides.items():
        for par, value in pars.items():
            setattr(getattr(pipe, step), par, value)
    return pipe


def _linearized(pipe, uncal):
    """The real uncal after the detector1 steps that come before the fake is added
    (group_scale ... linearity), run on the full frame."""
    ramp = pipe.prepare_output(uncal, open_as_ramp=True)
    if ramp.meta.instrument.name == 'MIRI':
        raise ValueError('cutouts are only set up for the Near-IR step order')
    for step in (pipe.group_scale, pipe.dq_init, pipe.saturation, pipe.ipc, pipe.superbias, pipe.refpix,
                 pipe.linearity):
        ramp = step.run(ramp)
    return ramp


def linearize(uncal, output_dir=sim_dir):
    """The real uncal after the detector1 steps that come before the fake is added (group_scale, dq_init,
    saturation, ipc, superbias, refpix, linearity), on the full frame, as a RampModel.
    These steps don't depend on the fake: run this once and pass the result to every
    run_detector1(uncal, fake, ..., linearized=...) call for the same uncal (cutout or full frame), so that
    they skip these steps (results are the same). run_detector1 doesn't change it (a cutout run copies
    the cutout out of it, a full-frame run works on a copy of it), so one result can be used by every call
    (e.g. made before parallel workers start, so they share it).
    A file that was already run through these steps (S_LINEAR = COMPLETE, e.g. ..._fixed_implant_linearity.fits)
    is read instead (in native byte order, as run_detector1 needs), for run_detector1(that file, fake, ...,
    linearized=...)."""
    if _is_linearized(uncal):
        return _read_linearized(uncal)
    return _linearized(_pipeline(uncal, output_dir), uncal)


def _is_linearized(uncal):
    """True for a ramp file already run through the steps up to linearity (S_LINEAR = COMPLETE)."""
    return fits.getheader(uncal).get('S_LINEAR') == 'COMPLETE'


def _read_linearized(lin_file):
    """A ramp file already run through the steps up to linearity, as a RampModel in native byte order:
    arrays read from a FITS file are big-endian, and the steps after linearity give garbage on them (nan and
    ~1e33 values in the ramp)."""
    lin = datamodels.RampModel(lin_file)
    for name in ('data', 'err', 'groupdq', 'pixeldq', 'zeroframe'):
        if lin.hasattr(name):
            arr = getattr(lin, name)
            setattr(lin, name, arr.astype(arr.dtype.newbyteorder('=')))
    return lin


def _dark_cutout(pipe, ramp, x0, y0, size):
    """The dark reference file of `ramp`, cut to the cutout: the dark current step does not cut a
    full-frame dark to the data itself."""
    ys, xs = slice(y0, y0 + size), slice(x0, x0 + size)
    with datamodels.DarkModel(pipe.dark_current.get_reference_file(ramp, 'dark')) as dark:
        arrays = {name: np.array(getattr(dark, name)[..., ys, xs])
                  for name in ('data', 'dq', 'err', 'average_dark_current') if dark.hasattr(name)}
        cut = datamodels.DarkModel(**arrays)
        cut.update(dark)
    cut.meta.subarray.xstart, cut.meta.subarray.ystart = x0 + 1, y0 + 1
    cut.meta.subarray.xsize, cut.meta.subarray.ysize = size, size
    return cut


def _run_cutout(uncal, fake, center, output_dir, in_memory, linearized=None):
    """detector1 with the steps up to linearity on the full-frame real uncal (or their result from
    linearize, if given), and the steps from the point where the fake is added on a
    cutout_size x cutout_size cutout of it, centred on center."""
    x, y = center
    size = cutout_size
    pipe = _pipeline(uncal, output_dir)
    lin = _linearized(pipe, uncal) if linearized is None else linearized
    nint, ngroup, ny, nx = lin.data.shape
    x0 = int(np.clip(round(x) - size // 2, 0, nx - size))
    y0 = int(np.clip(round(y) - size // 2, 0, ny - size))
    ys, xs = slice(y0, y0 + size), slice(x0, x0 + size)

    # the cutout as a subarray exposure: the steps cut their reference files to SUBSTRT/SUBSIZE
    arrays = {name: getattr(lin, name)[..., ys, xs].copy()
              for name in ('data', 'err', 'groupdq', 'pixeldq', 'zeroframe') if lin.hasattr(name)}
    ramp = datamodels.RampModel(**arrays)
    ramp.update(lin)
    for name in ('int_times', 'group'):
        if lin.hasattr(name):
            setattr(ramp, name, getattr(lin, name))
    ramp.meta.subarray.xstart, ramp.meta.subarray.ystart = x0 + 1, y0 + 1
    ramp.meta.subarray.xsize, ramp.meta.subarray.ysize = size, size

    ramp.data += datamodels.RampModel(fake).data[..., ys, xs]   ###add fake sources

    pipe.dark_current.output_dir = output_dir
    pipe.ramp_fit.output_dir = output_dir
    pipe.jump.max_extended_radius = cutout_max_extended_radius
    # dark current, as DarkCurrentStep.process does it, with the dark cut to the cutout
    if pipe.dark_current.skip:
        ramp = pipe.dark_current.run(ramp)
    else:
        dark = _dark_cutout(pipe, ramp, x0, y0, size)
        pipe.dark_current.set_average_dark_current(ramp, dark)
        ramp = dark_output_data_2_ramp_model(dark_sub.do_correction(ramp, dark, None)[0], ramp)
    for step in (pipe.charge_migration, pipe.jump, pipe.picture_frame, pipe.clean_flicker_noise,
                 pipe.persistence):
        ramp = step.run(ramp)

    # ramp fitting and gain scale, as in the pipeline
    if pipe.ramp_fit.skip:
        rate, ints = pipe.ramp_fit.run(ramp), None
    else:
        rate, ints = pipe.ramp_fit.run(ramp)
    if rate is not None:
        pipe.gain_scale.suffix = 'gain_scale'
        rate = pipe.gain_scale.run(rate)
    if ints is not None:
        pipe.gain_scale.suffix = 'gain_scaleints'
        ints = pipe.gain_scale.run(ints)
    # the products as cutout_size x cutout_size cutouts: SUBSTRT1/2 give the cutout's place on the detector,
    # and CRPIX1/2 are shifted to the cutout's pixels (as in JWST subarray files), so the WCS applies to
    # cutout pixels
    for model in (ramp, ints, rate):
        if model is not None:
            model.meta.filename = lin.meta.filename
            model.meta.wcsinfo.crpix1 = lin.meta.wcsinfo.crpix1 - x0
            model.meta.wcsinfo.crpix2 = lin.meta.wcsinfo.crpix2 - y0
    if in_memory:
        return ramp

    # the files the full-frame pipeline writes (ramp, rateints, rate), with _cutout added to the names
    # ({name}_cutout_ramp.fits, ...)
    # (named after the input file: without _uncal.fits for an uncal, without .fits otherwise)
    name = os.path.basename(uncal)
    name = name[:-len('_uncal.fits')] if name.endswith('_uncal.fits') else os.path.splitext(name)[0]
    products = [(ramp, 'ramp'), (ints, 'rateints')]
    if rate is not None:
        products.append((rate, 'rate' if rate.meta.cal_step.ramp_fit == 'COMPLETE' else 'ramp'))
    for model, suffix in products:
        if model is not None:
            model.save(os.path.join(output_dir, f'{name}_cutout_{suffix}.fits'))
    return rate


def run_detector1(uncal, fake, center=None, output_dir=sim_dir, in_memory=False, full_frame=False,
                  linearized=None):
    """Run the (modified) calwebb_detector1 on the real uncal file, adding the fake linear
    ramp after the linearity step. Outputs go to output_dir.

    Default (cutout): the steps up to linearity run on the full-frame real uncal; the steps from the
    point where the fake is added (dark current, jump, ramp fitting, ...) run on a cutout_size x
    cutout_size (256 px) cutout of it, centred on center = (x, y), a 0-based full-frame pixel: best
    near the real object, e.g. (672, 1172) for GK56 in jw01568001013_02101_00001_nrcb2. The jump step's
    snowball flagging is limited to cutout_max_extended_radius (50 px). The files written are
    cutout_size x cutout_size cutouts: SUBSTRT1/2 give the cutout's place on the detector (1-based), and
    the WCS (CRPIX1/2) is shifted so it gives cutout pixel positions (full-frame x = cutout x + SUBSTRT1 - 1).
    Pixel values in the cutout are the same as from the full frame; the jump flags are the same wherever
    no snowball outside the cutout reaches, i.e. further than cutout_max_extended_radius from the cutout's
    edge.

    linearized: the result of linearize(uncal), made once; the steps up to linearity are then not run
    again in this call (cutout or full frame; same results, ~4-8 s faster). None (default): they are run
    here.

    full_frame=True: the whole pipeline on the full frame, with the pipeline's own settings plus
    step_overrides (center not needed).

    Both run clean_flicker_noise (1/f noise removal, after jump), charge_migration and persistence, which
    the pipeline skips by default (step_overrides).

    in_memory=False (default): writes ramp.fits, rateints.fits and rate.fits to output_dir and returns
    the rate model ({name}_cutout_ramp.fits, ... for a cutout; {name}_ramp.fits, ... for full_frame=True).
    in_memory=True: nothing is written; the calibrated ramp is returned as a RampModel (for a cutout,
    the same cutout_size x cutout_size cutout, with the same WCS and SUBSTRT, as {name}_cutout_ramp.fits;
    its header WCS is that of {name}_cutout_ramp.fits, e.g. for check_tno_position's header_file). The pipeline is set up the same way as Detector1Pipeline.call (including the
    CRDS parameter reference files), so the steps run with the same settings.

    uncal can also be a ramp file that was already run through the steps up to linearity (S_LINEAR =
    COMPLETE in its header, e.g. ..._fixed_implant_linearity.fits: the real uncal after linearity, with an
    implant added): it is then used as linearized, so those steps are skipped and the run starts at adding the
    fake. The products are named after it (e.g. ..._fixed_implant_linearity_cutout_ramp.fits)."""
    if linearized is None and _is_linearized(uncal):
        linearized = _read_linearized(uncal)
    if linearized is not None and linearized.meta.filename != os.path.basename(uncal):
        raise ValueError(f'linearized was made from {linearized.meta.filename}, not {os.path.basename(uncal)}')
    if not full_frame:
        if center is None:
            raise ValueError('pass the cutout centre, center=(x, y) (near the real object), or full_frame=True')
        return _run_cutout(uncal, fake, center, output_dir, in_memory, linearized)

    if not in_memory:
        return Detector1Pipeline.call(uncal, fake, linearized,
                                      save_results=True,
                                      save_calibrated_ramp=True,
                                      output_dir=output_dir,
                                      steps=step_overrides)

    pipe = _pipeline(uncal, output_dir)
    pipe.keep_calibrated_ramp = True
    pipe.run(uncal, fake, linearized)
    return pipe.calibrated_ramp


if __name__ == '__main__':
    if len(sys.argv) == 5:
        run_detector1(sys.argv[1], sys.argv[2], center=(float(sys.argv[3]), float(sys.argv[4])))
    else:
        run_detector1(sys.argv[1], sys.argv[2], full_frame=True)

    print('Done!!!')
