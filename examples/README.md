# Example: TNO GK56 in exposure jw01568001013_02101_00001_nrcb2

| File | What it is |
|---|---|
| `GK56_ephem.txt` | Horizons ephemeris of GK56 seen from JWST, 1-minute steps |
| `catalog2.cat` | Mirage point-source catalog written into the yaml (`simSignals: pointsource`) |
| `jw01568001013_02101_00001_nrcb2_tweakreg_gwcs.asdf` | the exposure's aligned gWCS, from the stage-3 `tweakreg` step |
| `test_runs/` | outputs of example runs (below) |

## The uncal file

The exposure itself (241 MB) is not in the repository. Download
`jw01568001013_02101_00001_nrcb2_uncal.fits` (JWST program 1568) from [MAST](https://mast.stsci.edu)
into this folder, where the notebooks look for it. With astroquery:

```python
from astroquery.mast import Observations
Observations.download_file('mast:JWST/product/jw01568001013_02101_00001_nrcb2_uncal.fits',
                           local_path='examples/jw01568001013_02101_00001_nrcb2_uncal.fits')
```

## Example runs (`test_runs/`)

The outputs below are kept as they were run, so their logs show the paths of the machine they were
run on, and the older ones the module names from before GROOVE was made a package.

| File | Run |
|---|---|
| `make_fake_mcmc_vel1.2_6walkers_50steps.ipynb` / `.pdf` | MCMC, start (vel_ra_mult, vel_dec_mult, dmag) = (1.2, 1.2, 0), 6 walkers, 50 steps (notebook with outputs, and as PDF) |
| `mcmc_figures_vel1.2_6walkers_50steps.pdf` | that run's figures: trace plot, corner plot, best-fit check |
| `mcmc_chain_vel1.2_6walkers_50steps.h5` | that run's chain (`emcee.backends.HDFBackend`) |
| `make_fake_mcmc_vel1.2_6walkers_100steps.ipynb` / `.pdf` | MCMC, start (1.2, 1.2, 0), 6 walkers, 100 steps |
| `make_fake_mcmc_vel1.05_6walkers_50steps.pdf` | MCMC, start (1.05, 1.05, 0), 6 walkers, 50 steps |
| `make_fake_mcmc_20walkers_200steps.pdf` | an earlier MCMC run, 20 walkers, 200 steps |
| `run_mcmc_test_6walkers_1step_figures.pdf` | a 1-step test of `scripts/run_mcmc.py` |
| `make_fake_inputs_grid_step0.1_dmag0.pdf` | `make_fake_inputs.ipynb` with the log-likelihood grid over vel_ra_mult, vel_dec_mult = −1.5 … 1.5 in steps of 0.1, dmag = 0 |
| `make_fake_inputs_grid_step0.1_dmag-0.7.ipynb`, `heatmap_grid_step0.1_dmag-0.7.pdf` | the same grid with dmag = −0.7 (notebook with outputs, and the heatmap alone) |
