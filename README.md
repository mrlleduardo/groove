# GROOVE

**GRO**up-by-group ph**O**tometry **O**f mo**V**ing obj**E**cts

> **Disclaimer in the use of agentic AI**
>
> The development of this software made use of agentic AI (Claude - Opus 5.5 by Anthropic). The authors
> defined the scientific problem and designed the methodological framework of the pipeline: implanting a
> simulated moving source into the real JWST ramp, measuring it group by group, and fitting it to the
> real target. Claude was used to develop the original code into a reusable, documented pipeline. All
> AI-assisted changes were reviewed and tested by the authors. The core code of this pipeline was first
> developed for the image implantation step described in
> [Eduardo et al. (2026)](https://doi.org/10.3847/1538-3881/ae907f).

GROOVE measures the brightness and rate of motion of a moving point source (e.g. a trans-Neptunian
object) in a JWST NIRCam exposure, directly from the up-the-ramp data. A simulated copy of the object
is implanted into the real exposure and fitted until its group-by-group photometry matches the real
object's.

> **Status:** research code, tested on NIRCam short-wavelength full-frame imaging
> (NRCB2, F150W2/CLEAR). TODO: list other configurations as they are tested.

---

## How it works

For one exposure (`*_uncal.fits`) and a real target in it (any small body JPL Horizons knows, e.g. `2015 GK56`):

1. **Target.** You give the target's JPL name, its approximate pixel position in the exposure (`targ_xy`),
   and its JPL rate and APmag at the exposure start (`jpl_ra_rate`, `jpl_dec_rate`, `jpl_apmag`, for
   reference). Its ephemeris, seen from JWST, is fetched from Horizons (`groove/horizons.py`).
2. **Fake target (the trial implant).** A clone of the target is made from its JPL ephemeris, shifted by
   the input offset (`offset_ras`, `offset_decs`, e.g. 1.2″). It moves at the trial rate (`trial_ra_rate`,
   `trial_dec_rate`, arcsec/hour on the sky) and has magnitude `trial_mag`.
3. **Simulation (Mirage).** Mirage makes a noiseless seed image of the fake target alone, and from it
   a linear ramp with Poisson noise (no dark is added: the real data already have it).
   - It uses the exposure's own gWCS (from `tweakreg`), so the fake lands where the real astrometry puts it.
   - The PSF is a gridded STPSF library built from the wavefront (OPD) measurement closest in time to
     the observation (see [PSFs](#psfs)).
4. **Implant (calwebb_detector1).** The steps up to `linearity` run once on the full-frame real data
   (`linearize`). The fake ramp is added after `linearity`, and the rest of detector1 (`dark_current`,
   `jump`, `clean_flicker_noise`, …) runs on a 256 × 256 px cutout centred on `targ_xy`, so the fake goes
   through those steps the same way as the real signal (see [The detector1 cutout](#the-detector1-cutout)).
5. **Up-the-ramp photometry.** Both objects are centroided in group 10 of integration 1, with
   `centroid_2dg` on a 6 × 6 px stamp (the target's search starts at `targ_xy`; the fake's at its
   ephemeris position at the exposure start through the exposure's gWCS, where Mirage places it). Their
   3 × 3 px apertures are then moved to every group of the integrations used (`use_integs`), both at the
   trial rate. Group 1 is subtracted from every group of every integration, pixel by pixel (for both
   objects), and left out. In each group from 2 on, the aperture sum minus the local background (median of
   a rectangular annulus 4 to 6 times the aperture's side) is measured, with error
   err = sqrt(`sky_sigma_sub`² + raw aperture sum). `sky_sigma_sub` is the scatter of the aperture sum
   on empty sky, with group 1 subtracted, measured in every group at 50 random source-free positions
   (sources and GROUPDQ-flagged pixels masked).
6. **Fit (emcee).** An MCMC samples (`trial_ra_rate`, `trial_dec_rate`, `trial_mag`), with flat priors.
   Each trial re-simulates the fake (steps 2–5) and compares its aperture sums with the real target's,
   group by group, over all the integrations used, with the log-likelihood
   lnL = −½ Σ (flux_real − flux_fake)² / (err_real² + err_fake²).
   The posteriors give the target's measured RA/Dec rate (arcsec/hour, on the sky) and magnitude, to
   compare with the Horizons values.

One fake target is implanted per simulation. In the MCMC, the seed image, fake ramp and detector1
output of each trial stay in memory; only a few small files (ephemeris, catalog, yaml) are written.

---

## Requirements

- `python>=3.12,<3.14` (Mirage does not install on Python 3.14)
- [`jwst==3.0.0`](https://github.com/spacetelescope/jwst)
- [`mirage==2.5.0`](https://github.com/spacetelescope/mirage) (commit `e00895f`)
- [`stpsf>=2.2.0`](https://github.com/spacetelescope/stpsf) (STPSF 2.3 needs the 2.3.0 STPSF data)
- `emcee==3.1.6`
- `corner>=2.2.3`
- `photutils>=3.0.0`
- `astropy>=7.2.0`
- `numpy>=2.4.6`
- `scipy>=1.17.1`
- `pandas>=2.3.3`
- `pyyaml>=6.0.3`
- `asdf>=5.3.0,<6` (jwst 3.0.0 does not allow asdf 6)
- `gwcs>=1.0.3`
- `h5py==3.16.0`
- `threadpoolctl>=3.6.0`
- `matplotlib>=3.10.9`
- `tqdm>=4.68.2`

GROOVE ships modified copies of Mirage 2.5.0 and jwst 3.0.0 files (see [Modified Mirage and jwst
files](#modified-mirage-and-jwst-files)). It loads them in place of the installed versions, so these
two versions must match exactly.

### Reference data

| Data | Environment variable | Notes |
|---|---|---|
| CRDS reference files | `CRDS_PATH`, `CRDS_SERVER_URL` | used by detector1 and Mirage |
| Mirage reference data | `MIRAGE_DATA` | [download instructions](https://mirage-data-simulator.readthedocs.io/en/latest/reference_files.html); darks, cosmic rays, PSF library folder |
| STPSF data | `STPSF_PATH` | [download instructions](https://stpsf.readthedocs.io/en/latest/installation.html) |

Only the NIRCam reference files are needed: download just the NIRCam CRDS files and the NIRCam Mirage
reference data (`from mirage.reference_files import downloader;
downloader.download_reffiles('/path/to/mirage_data', instrument='nircam')`), not those of the other
instruments.

OPD measurements are downloaded from MAST by STPSF the first time a PSF library is made for a date.

---

## Installation

```bash
git clone https://github.com/mrlleduardo/groove.git
cd groove
pip install --no-deps git+https://github.com/spacetelescope/mirage.git@e00895ff8bc17d6fee3789df88a3770807ec696d
pip install -e .        # jwst 3.0.0, STPSF and the other dependencies
```

Mirage is installed without its dependencies, so that its requirements don't change the jwst
version. TODO: installation has only been tested in the environment GROOVE was developed in.

Set the reference data paths. `groove/config.py` has every path and setting in one place; the defaults
there are the paths on the machine GROOVE was developed on.

```bash
export CRDS_PATH=/path/to/crds_cache
export CRDS_SERVER_URL=https://jwst-crds.stsci.edu
export MIRAGE_DATA=/path/to/mirage_data
export STPSF_PATH=/path/to/stpsf-data
```

Optional:

| Variable | Default | What it is |
|---|---|---|
| `GROOVE_OUTPUT_DIR` | `output/` | fake ephemerides and catalogs, yaml files, simulations, per-process scratch files, MCMC chains |
| `GROOVE_GWCS_DIR` | `examples/gWCS/` | folder with each exposure's `<exposure>_tweakreg_gwcs.asdf` |
| `GROOVE_POINTSOURCE_CATALOG` | `examples/catalog2.cat` | Mirage point-source catalog written into the yaml. Mirage does not accept an empty point-source catalog; as workaround the catalog contains a source outside the observation footprint that does not appear in the simulation |

`import groove` sets these up and loads the modified Mirage/jwst files, so it must come before
anything imports mirage or jwst.

---

## Inputs

| Input | What it is |
|---|---|
| `*_uncal.fits` | the JWST exposure, from [MAST](https://mast.stsci.edu) |
| `target` | the real target's JPL name or designation, e.g. `'2015 GK56'` |
| `targ_xy` | the target's approximate (x, y) position in the exposure (0-based full-frame pixels), found by you |
| `jpl_ra_rate`, `jpl_dec_rate`, `jpl_apmag` | the target's Horizons rate (arcsec/hour, RA rate × cos Dec) and APmag at DATE-BEG, typed in from its ephemeris (reference values: the plots' and corner plot's "truths") |
| Horizons ephemeris | fetched by `groove.horizons.get_horizons_ephemeris(target, uncal_file)`: the target seen from JWST (observer `500@-170`), 1-minute steps, from 2 days before to 2 days after the exposure; columns: date, time, RA (h m s), Dec (d m s), APmag, `dRA*cosD`, `d(DEC)/dt` (arcsec/hour). Written to `output/catalogs/ephemeris/` |
| gWCS (`*_tweakreg_gwcs.asdf`) | the exposure's aligned WCS, made by running the stage-3 `tweakreg` step and saving `model.meta.wcs`; Mirage uses it to place the fake target |
| Mirage point-source catalog | `examples/catalog2.cat` |

The examples in `examples/` use exposures of program 1568 and the TNOs 2015 GK56, 2023 BX21 and 2023 BY21
(`examples/README.md` lists which exposure each notebook is set up for). The uncal files (240 MB each) are not
included; see `examples/README.md` to download them into `examples/jwst_uncals/`. `examples/gWCS/` has those
exposures' gWCS, `examples/ephemeris/` a Horizons ephemeris of 2015 GK56, and `examples/notebooks/` the
notebooks below, one pair per target.

---

## Quick start

1. `examples/notebooks/make_fake_inputs_<target>.ipynb` (GK56, BX21, BY21) is one step of the fit, done cell by
   cell: it makes one fake target with a given rate and magnitude, runs it through Mirage and detector1 (outputs
   written to `output/sim_files/`), finds both objects, measures them up the ramp, and compares them (χ², and a
   plot of both objects' aperture sums against time). Its figures go to one PDF,
   `output/figures/<target>/inputs_figures_<target>_<uncal name>.pdf`.
2. `examples/notebooks/make_fake_mcmc_<target>.ipynb` runs the MCMC fit and shows trace and corner plots, the
   best-fit magnitude and RA/Dec rates, and a check of the best-fit ramp against the real one. Its chain is saved
   to `output/dump/mcmc_chain_<target>_<uncal name>.h5` and its figures to one PDF,
   `output/figures/<target>/mcmc_figures_<target>_<uncal name>.pdf`. It doesn't need step 1 to be run first.

Inputs are set in the notebooks' first cells:

```python
uncal_name = 'jw01568003013_02101_00001_nrcb2_uncal.fits'
target = '2015 GK56'
targ_xy = (189, 1241)       # approximate position of `target` in the uncal file (you find it)
jpl_ra_rate, jpl_dec_rate, jpl_apmag = -0.26445, 0.157387, 24.543   # Horizons, at DATE-BEG

offset_ras, offset_decs = 1.2, 1.2      # fake target's offset from the target's JPL position (arcsec)
# MCMC starting point: the fake target's RA/Dec rate (arcsec/hour, on the sky) and magnitude
trial_ra_rate, trial_dec_rate, trial_mag = jpl_ra_rate*2, jpl_dec_rate*2, jpl_apmag
```

From Python, each step is a function, e.g.:

```python
import groove
from groove.horizons import get_horizons_ephemeris
from groove.ephemeris import make_fake_ephemeris, make_fake_catalog
ephem_file = get_horizons_ephemeris('2015 GK56', uncal_file)
fake_ephems = make_fake_ephemeris(uncal_file, ephem_file, offset_ras=1.2, offset_decs=1.2,
                                  delta_ra_per_time=-0.264, delta_dec_per_time=0.157, mag=24.54)
cat_file = make_fake_catalog(uncal_file, ephem_file, fake_ephems, mag=24.54)
```

Offsets can also be given in detector pixels (`offset_unit='pixel'`, with `gwcs_file=`).

The notebooks are saved without outputs; `examples/figures/<target>/` has the figures (inputs and MCMC PDFs) of
runs on every exposure of each target.

---

## PSFs

Mirage's PSFs come from a gridded library made with STPSF, using the OPD measured closest in time to
the observation date. One library (plus PSF wings) is made per observation date, detector and filter.
It is written to `$MIRAGE_DATA/nircam/gridded_psf_library`, with the date in the file name:

```
nircam_nrcb2_f150w2_clear_fovp59_samp5_npsf9_predicted_realization0_2023-01-25T01-11-54.751.fits
psf_wings/nircam_nrcb2_f150w2_clear_fovp401_samp1_predicted_realization0_2023-01-25T01-11-54.751.fits
```

The library is made the first time it is needed (~1.5 min) and reused after that
(`groove/psf_library.py`). The MCMC makes it before the parallel workers start.

---

## The detector1 cutout

`groove.detector1.run_detector1(uncal, fake, center=targ_xy, linearized=lin)` runs the steps up to
`linearity` on the full frame (or takes their result, `lin = linearize(uncal)`, made once), adds the fake
ramp, and runs the rest on a 256 × 256 px cutout centred on `center`. The products
(`*_cutout_ramp.fits`, `*_cutout_rateints.fits`, `*_cutout_rate.fits`) are the cutout, with SUBSTRT1/2
giving its place on the detector and the WCS shifted to the cutout's pixels. `full_frame=True` runs
everything on the full frame.

- The `jump` step's snowball flagging is limited to `max_extended_radius = 50` px in cutout runs
  (`cutout_max_extended_radius` in `groove/detector1.py`; the pipeline's default is 200). The largest
  flagged disk in the GK56 exposures had a radius of about 30 px.
- A snowball just outside the cutout can flag pixels up to 50 px inside it in a full-frame run, but not
  in a cutout run: keep the target and the fake more than 50 px from the cutout's edges.
- `clean_flicker_noise` (1/f noise removal), `charge_migration` and `persistence`
  (`persistence_time = 900` s) are turned on; the pipeline skips them by default.

---

## Running the MCMC

- Each evaluation (Mirage simulation + detector1 on the cutout + photometry) needs ~11 GB of memory.
- emcee moves half of the walkers at a time, so at most `nwalkers / 2` evaluations run in parallel.
  The pool size is `min(ncores, nwalkers // 2)`, where `ncores` (10 in the notebooks) is the number of
  cores to use for the MCMC. Check that the pool size × 11 GB fits in memory.
- The PSF library and the detector1 steps up to `linearity` are made once, before the workers start,
  and shared by them.
- With 20 walkers (10 workers), each step takes ~50 s: 200 steps take ~2 h 45 min.
- The chain is saved as it runs (`emcee` HDF5 backend, in `output/dump/`), so an interrupted run is
  not lost. A chain file with the same name is overwritten when a new run starts.

---

## Modified Mirage and jwst files

`groove/patched/` holds modified copies of four files, at the same paths as in the original packages.
`groove/overlay.py` loads them in place of the installed versions.

| File | Base version | Change |
|---|---|---|
| `mirage/seed_image/catalog_seed_image.py` | Mirage 2.5.0 | RA/Dec ↔ pixel conversions use the exposure's gWCS instead of SIAF + pointing; PSF libraries are chosen by observation date; the frame timing of each integration (for moving targets) follows the NIRCam readout timing |
| `mirage/seed_image/ephemeris_tools.py` | Mirage 2.5.0 | the ephemeris file is converted to RA/Dec with one `SkyCoord` call instead of one per row (faster; same result) |
| `mirage/psf/psf_selection.py` | Mirage 2.5.0 | the PSF library is chosen by the observation date in its file name; the WFE type is read from the file name |
| `jwst/pipeline/calwebb_detector1.py` | jwst 3.0.0 | `Detector1Pipeline.process(input, fake=None, linearized=None)` adds the fake ramp after `linearity`, and can start from a given result of the steps up to `linearity` |

See `groove/patched/PATCHES.md` for the details and `groove/patched/diffs/` for the diffs. The
original files are © AURA, BSD-3-Clause; their license notices are in `groove/patched/`.

---

## Known limitations

- Only NIRCam short-wavelength full-frame imaging has been tested.

---

## Citation

If you use GROOVE, please cite: TODO (GROOVE paper / Zenodo DOI).

The core code of GROOVE was first developed for the image implantation step described in:

> Eduardo, M. R., Morgan, A. N., Fraser, W. C., Trilling, D. E., Bernstein, G. M., Stansberry, J. A.,
> Hilbert, B., Holman, M. J., Grundy, W. M., Storer, T. L., & Napier, K. J. 2026,
> *The Luminosity Function of Ultrafaint Trans-Neptunian Objects Detected by JWST*,
> AJ, 172, 187. [doi:10.3847/1538-3881/ae907f](https://doi.org/10.3847/1538-3881/ae907f)

GROOVE builds on [Mirage](https://github.com/spacetelescope/mirage),
the [JWST calibration pipeline](https://github.com/spacetelescope/jwst),
[STPSF](https://github.com/spacetelescope/stpsf) and [emcee](https://emcee.readthedocs.io); please
cite them as well.

## License

TODO. The modified Mirage and jwst files keep their original BSD-3-Clause license.

## Contact

TODO
