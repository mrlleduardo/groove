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

## Results

The RA and Dec rates (″/hr) of the runs in `<target>/figures/`, for every exposure of each target:

- **MCMC:** the median of the posterior, with +(84th − 50th) and −(50th − 16th) percentiles (20 walkers, 200
  steps, the first 40 discarded).
- **Centroid:** from the target's position in group 10 of integrations 1 and 3, measured as the notebooks do
  (`check_tno_position`: `centroid_2dg` on a 6 × 6 px stamp around `targ_xy`): the distance travelled between
  the two, over the time between their starts (`INT_TIMES`).
- **JPL:** the Horizons rate at the exposure start.

The exposure labels come from the file names, `jw01568<observation><visit>_02101_<dither>`: for GK56, E1D1 =
`jw01568001013_02101_00001_nrcb2` (epoch = observation 001, dither 1); for BX21 and BY21, the observation and
visit, then the dither, e.g. BX21 1006 D2 = `jw01568001006_02101_00002_nrca1` (observation 001, visit 006,
dither 2).

**2015 GK56**

| Exposure | MCMC RA | Centroid RA | JPL RA | MCMC Dec | Centroid Dec | JPL Dec |
|---|---|---|---|---|---|---|
| E1D1 | 0.257 +0.125 −0.057 | 0.324 | 0.294 | −0.088 +0.166 −0.105 | −0.054 | −0.043 |
| E1D2 | 0.266 +0.117 −0.047 | 0.288 | 0.294 | −0.030 +0.056 −0.089 | −0.031 | −0.043 |
| E2D1 | 0.070 +0.046 −0.075 | 0.056 | 0.056 | 0.054 +0.045 −0.046 | 0.055 | 0.042 |
| E2D2 | 0.011 +0.079 −0.082 | 0.045 | 0.056 | 0.041 +0.062 −0.088 | 0.043 | 0.042 |
| E3D1 | −0.364 +0.040 −0.037 | −0.271 | −0.264 | 0.262 +0.037 −0.083 | 0.171 | 0.157 |
| E3D2 | −0.322 +0.076 −0.075 | −0.268 | −0.265 | 0.138 +0.163 −0.080 | 0.171 | 0.158 |

**2023 BX21**

| Exposure | MCMC RA | Centroid RA | JPL RA | MCMC Dec | Centroid Dec | JPL Dec |
|---|---|---|---|---|---|---|
| 1006 D1 | 0.339 +0.109 −0.061 | 0.321 | 0.322 | −0.080 +0.049 −0.078 | −0.052 | −0.051 |
| 1006 D2 | 0.280 +0.143 −0.084 | 0.308 | 0.322 | −0.031 +0.087 −0.132 | −0.046 | −0.051 |
| 1007 D1 | 0.297 +0.160 −0.045 | 0.319 | 0.321 | −0.171 +0.208 −0.033 | −0.047 | −0.051 |
| 1007 D2 | 0.381 +0.050 −0.078 | 0.319 | 0.321 | −0.054 +0.056 −0.077 | −0.052 | −0.051 |
| 2007 D1 | 0.049 +0.129 −0.097 | 0.072 | 0.074 | 0.038 +0.095 −0.051 | 0.041 | 0.038 |
| 2007 D2 | 0.028 +0.087 −0.066 | 0.087 | 0.073 | 0.077 +0.090 −0.112 | 0.055 | 0.038 |
| 3007 D1 | −0.365 +0.068 −0.029 | −0.252 | −0.249 | 0.266 +0.040 −0.043 | 0.160 | 0.154 |
| 3007 D2 | −0.254 +0.167 −0.108 | −0.259 | −0.250 | 0.214 +0.039 −0.068 | 0.160 | 0.154 |

**2023 BY21**

| Exposure | MCMC RA | Centroid RA | JPL RA | MCMC Dec | Centroid Dec | JPL Dec |
|---|---|---|---|---|---|---|
| 1007 D1 | 0.415 +0.113 −0.170 | 0.380 | 0.363 | −0.390 +0.269 −0.048 | −0.242 | −0.192 |
| 1007 D2 | 0.471 +0.050 −0.063 | 0.361 | 0.362 | −0.192 +0.094 −0.076 | −0.209 | −0.192 |
| 2007 D1 | 0.047 +0.095 −0.073 | 0.075 | 0.086 | −0.038 +0.071 −0.080 | −0.076 | −0.093 |
| 2007 D2 | 0.108 +0.062 −0.051 | 0.070 | 0.086 | −0.082 +0.076 −0.085 | −0.072 | −0.093 |
| 3007 D1 | −0.344 +0.176 −0.113 | −0.305 | −0.276 | 0.118 +0.084 −0.108 | 0.036 | 0.036 |
| 3007 D2 | −0.238 +0.051 −0.061 | −0.293 | −0.276 | 0.055 +0.088 −0.144 | 0.050 | 0.036 |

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
