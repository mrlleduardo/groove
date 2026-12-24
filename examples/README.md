# Examples: TNOs 2015 GK56, 2023 BX21 and 2023 BY21 (JWST program 1568)

| File | What it is |
|---|---|
| `2015-GK56/ephemeris/2015GK56_ephem.txt` | Horizons ephemeris of 2015 GK56 seen from JWST, 1-minute steps, around exposure `jw01568003013_02101_00001_nrcb2` (as written by `groove.horizons`, with the `dRA*cosD` and `d(DEC)/dt` rate columns); the notebooks fetch their target's ephemeris from Horizons themselves, or read this file with `grab_jpl_ephem = False` |
| `2015-GK56/ephemeris/GK56_ephem.txt` | an older Horizons ephemeris of GK56 (2023 January 15 to February 15), without the rate columns (`groove.ephemeris` then works the rates out from the positions) |
| `<target>/make_fake_inputs_<target>.ipynb` | one step of the fit, cell by cell, for each target (`2015-GK56/`, `2023-BX21/`, `2023-BY21/`); its figures go to one pdf, `output/figures/<target>/inputs_figures_<target>_<uncal name>.pdf` |
| `<target>/make_fake_mcmc_<target>.ipynb` | the MCMC fit, for each target; the chain goes to `output/dump/mcmc_chain_<target>_<uncal name>.h5` and the figures to one pdf, `output/figures/<target>/mcmc_figures_<target>_<uncal name>.pdf` |
| `<target>/figures/` | the figures of runs of the notebooks on every exposure of each target (2015-GK56: 6 exposures, 2023-BX21: 8, 2023-BY21: 6): `inputs_figures_<target>_<uncal name>.pdf` (the inputs notebook at the target's JPL rate and APmag: positions, aperture positions, sky masks and up-the-ramp aperture sums) and `mcmc_figures_<target>_<uncal name>.pdf` (the MCMC fit, 20 walkers, 200 steps: trace plot, corner plot and best-fit check). Both made with the current method: group 1 subtracted in every integration, background annulus 4x to 6x the aperture |
| `catalog2.cat` | Mirage point-source catalog written into the yaml (`simSignals: pointsource`) |
| `gWCS/<exposure>_tweakreg_gwcs.asdf` | each notebook exposure's aligned gWCS, from the stage-3 `tweakreg` step |

The notebooks are saved without outputs. Each is set up for one exposure (`uncal_name` in its settings cell):

| Notebook | Exposure |
|---|---|
| `2015-GK56/make_fake_inputs_GK56.ipynb` | `jw01568003013_02101_00001_nrcb2` |
| `2015-GK56/make_fake_mcmc_GK56.ipynb` | `jw01568001013_02101_00001_nrcb2` |
| `2023-BX21/make_fake_inputs_BX21.ipynb`, `make_fake_mcmc_BX21.ipynb` | `jw01568001006_02101_00002_nrca1` |
| `2023-BY21/make_fake_inputs_BY21.ipynb`, `make_fake_mcmc_BY21.ipynb` | `jw01568001007_02101_00001_nrca2` |

## The uncal files

The exposures themselves (240 MB each) are not in the repository. Download the ones above (JWST program
1568) from [MAST](https://mast.stsci.edu) into `jwst_uncals/` in this folder, where the notebooks look for
them. With astroquery:

```python
from astroquery.mast import Observations
for exposure in ['jw01568003013_02101_00001_nrcb2', 'jw01568001013_02101_00001_nrcb2',
                 'jw01568001006_02101_00002_nrca1', 'jw01568001007_02101_00001_nrca2']:
    Observations.download_file(f'mast:JWST/product/{exposure}_uncal.fits',
                               local_path=f'examples/jwst_uncals/{exposure}_uncal.fits')
```
