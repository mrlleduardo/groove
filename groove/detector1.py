"""calwebb_detector1 on the real uncal file, with the fake target's linear ramp added after the
linearity step (modified jwst 3.0.0: patched/jwst/pipeline/calwebb_detector1.py, loaded in place of
the installed one).

Usage: python -m groove.detector1 path/to/uncal.fits path/to/fake_frame_to_ramp.fits
From Python:
    from groove.detector1 import run_detector1
    ramp = run_detector1(uncal_file, fake_ramp, in_memory=True)    # RampModel
"""
import os, sys

from . import config, overlay
from jwst.pipeline import calwebb_detector1
from jwst.pipeline.calwebb_detector1 import Detector1Pipeline
print(calwebb_detector1.__file__)
if not calwebb_detector1.__file__.startswith(overlay.patched_dir):
    raise ImportError(f'jwst was already imported, with calwebb_detector1 from {calwebb_detector1.__file__}. '
                      f'Import groove before anything imports jwst (e.g. Mirage).')


# params = {'jump' : {'save_results': True},
#          }

def run_detector1(uncal, fake, output_dir=config.sim_dir, in_memory=False):
    """Run the (modified) calwebb_detector1 on the real uncal file, adding the fake linear
    ramp after the linearity step. Outputs go to output_dir.

    in_memory=True: nothing is written; the calibrated ramp (what would be ramp.fits) is returned
    as a RampModel. The pipeline is set up the same way as Detector1Pipeline.call (including the
    CRDS parameter reference files), so the steps run with the same settings."""
    if not in_memory:
        return Detector1Pipeline.call(uncal, fake,
                                      # steps=params,
                                      save_results=True,
                                      save_calibrated_ramp=True,
                                      output_dir=output_dir)

    config_, config_file = Detector1Pipeline.build_config(uncal, save_results=False, save_calibrated_ramp=False,
                                                          output_dir=output_dir)
    config_.pop('class', None)
    pipe = Detector1Pipeline.from_config_section(config_, name=config_.get('name', None), config_file=config_file)
    pipe.keep_calibrated_ramp = True
    pipe.run(uncal, fake)
    return pipe.calibrated_ramp


if __name__ == '__main__':
    run_detector1(sys.argv[1], sys.argv[2])
    print('Done!!!')
