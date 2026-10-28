"""Mirage seed image of the fake target.

Seed Image - This is generally a 2D noiseless countrate image
that contains only simulated astronomical sources.
No noise, no cosmic rays.

Usage: python -m groove.seed path/to/mirage.yaml [...]
From Python:
    from groove.seed import make_seed
    seed = make_seed(yaml_file, in_memory=True)     # (seed image, segmentation map, header keywords)
"""
import os, sys
import yaml

from . import config
from mirage.seed_image import catalog_seed_image
print(catalog_seed_image.__file__)

from .psf_library import make_psf_library


def make_seed(yaml_file, in_memory=False):
    """Make the Mirage seed image for yaml_file and return the seed image file name.
    With in_memory=True the seed image files are not written, and (seed image, segmentation map,
    header keywords) are returned instead (pass them to make_ramp(..., seed=...)).
    The PSFs come from a gridded library made with the OPD measured closest to the observation date
    (make_psf_library; one library per date/detector/filter, with the date in the file names), and the
    yaml's psfpath is set to its folder. The exposure's gWCS is read from config.gwcs_dir."""
    with open(yaml_file) as f:
        params = yaml.safe_load(f)
    date_obs = f"{params['Output']['date_obs']}T{params['Output']['time_obs']}"
    detector = params['Readout']['array_name'].split('_')[0]        # NRCB2_FULL -> NRCB2
    params['simSignals']['psfpath'] = make_psf_library(date_obs, detector, params['Readout']['filter'],
                                                       params['Readout']['pupil'])
    print(f"Note: the simulated PSF ({detector} {params['Readout']['filter']}/{params['Readout']['pupil']}) is made "
          f"with STPSF from the OPD measured closest to the date of the observation ({date_obs}); "
          f"the PSF library files in {params['simSignals']['psfpath']} have that date in their names.")
    with open(yaml_file, 'w') as f:
        yaml.dump(params, f, sort_keys=False)

    cat = catalog_seed_image.Catalog_seed()
    cat.paramfile=yaml_file
    if in_memory:
        cat.saveSingleFits = lambda *args, **kwargs: None     # don't write the (~2 GB) seed image
    cat.make_seed(gwcs_dir=config.gwcs_dir)
    if in_memory:
        return cat.seedimage, cat.seed_segmap, cat.seedinfo
    return cat.seed_file


if __name__ == '__main__':
    for yaml_file in sys.argv[1:]:
        make_seed(yaml_file)
