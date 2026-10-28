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

For one exposure (`*_uncal.fits`) and the Horizons ephemeris of the real target:

1. **Fake target.** An ephemeris for a fake target is written. It is offset from the real target
   (e.g. 1.2″ in RA and Dec) and moves at `delta_ra_per_time`, `delta_dec_per_time` in RA/Dec
   (arcsec/hour; the RA rate is in the RA coordinate, not multiplied by cos(Dec)):
   new_ra = (base_ra + offset_ra) + delta_ra_per_time × dt, and the same for Dec. Its magnitude is the
   real target's Horizons APmag + `dmag`.
2. **Simulation (Mirage).** Mirage makes a noiseless seed image of the fake target alone, and from it
   a linear ramp (with Poisson noise, on a zeroed dark).
   - It uses the exposure's own gWCS (from `tweakreg`), not the nominal SIAF pointing, so the fake
     lands where the real astrometry puts it.
   - The PSF is a gridded STPSF library built from the wavefront (OPD) measurement closest in time to
     the observation (see [PSFs](#psfs)).
3. **Implant (calwebb_detector1).** The fake ramp is added to the real data after the `linearity`
   step, so the fake goes through the rest of detector1 (`jump`, `ramp_fit`, …) the same way as the
   real signal.
4. **Up-the-ramp photometry.** The target is centroided in the last group and propagated to every
   group at its rate. A rectangular aperture sum is then measured in each group, for both the real
   target and the fake.
5. **Fit (emcee).** An MCMC samples (`delta_ra_per_time`, `delta_dec_per_time`, `dmag`). Each trial re-simulates
   the fake (steps 1–4) and compares its aperture sums with the real target's, group by group, with
   the log-likelihood lnL = −½ Σ (flux_real − flux_fake)² / (err_real² + err_fake²).
   - The posterior on `dmag` gives the target's magnitude: APmag + dmag.
   - The rates give its measured RA/Dec rate (arcsec/hour), to compare with the Horizons rate
     (GK56: 0.288, −0.036″/h).

One fake target is implanted per simulation. In the MCMC, the seed image, fake ramp and detector1
output of each trial stay in memory; only a few small files (ephemeris, catalog, yaml) are written.

---

## Requirements

- Python 3.12
- [jwst](https://github.com/spacetelescope/jwst) **3.0.0**
- [Mirage](https://github.com/spacetelescope/mirage) **2.5.0** (commit `e00895f`)
- [STPSF](https://github.com/spacetelescope/stpsf) **2.2.0**
- emcee, corner, photutils, astropy, numpy, scipy, pandas, pyyaml, asdf, gwcs, h5py, threadpoolctl,
  matplotlib, tqdm (developed with emcee 3.1.6, photutils 3.0.0, astropy 7.2.0, numpy 2.4.6)

GROOVE ships modified copies of three Mirage/jwst files (see [Modified Mirage and jwst
files](#modified-mirage-and-jwst-files)). It loads them in place of the installed versions, so the
versions above must match exactly.

### Reference data

| Data | Environment variable | Notes |
|---|---|---|
| CRDS reference files | `CRDS_PATH`, `CRDS_SERVER_URL` | used by detector1 and Mirage |
| Mirage reference data | `MIRAGE_DATA` | [download instructions](https://mirage-data-simulator.readthedocs.io/en/latest/reference_files.html); darks, cosmic rays, PSF library folder |
| STPSF data | `STPSF_PATH` | [download instructions](https://stpsf.readthedocs.io/en/latest/installation.html) |

OPD measurements are downloaded from MAST by STPSF the first time a PSF library is made for a date.

---

## Installation

```bash
git clone https://github.com/mrlleduardo/groove.git
cd groove
pip install --no-deps git+https://github.com/spacetelescope/mirage.git@e00895ff8bc17d6fee3789df88a3770807ec696d
pip install -e .        # jwst 3.0.0, STPSF 2.2.0 and the other dependencies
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
| `GROOVE_GWCS_DIR` | `examples/` | folder with each exposure's `<exposure>_tweakreg_gwcs.asdf` |
| `GROOVE_POINTSOURCE_CATALOG` | `examples/catalog2.cat` | Mirage point-source catalog written into the yaml |

`import groove` sets these up and loads the modified Mirage/jwst files, so it must come before
anything imports mirage or jwst.

---

## Inputs

| Input | What it is |
|---|---|
| `*_uncal.fits` | the JWST exposure, from [MAST](https://mast.stsci.edu) |
| Horizons ephemeris | the real target seen from JWST, 1-minute steps, covering the exposure and the hour after it; columns: date, time, RA (h m s), Dec (d m s), APmag. TODO: exact Horizons settings |
| gWCS (`*_tweakreg_gwcs.asdf`) | the exposure's aligned WCS, made by running the stage-3 `tweakreg` step and saving `model.meta.wcs` (`scripts/make_gwcs.py`) |
| Mirage point-source catalog | `examples/catalog2.cat` |

The example in `examples/` uses exposure `jw01568001013_02101_00001_nrcb2` (program 1568) and the TNO
GK56. The uncal file (241 MB) is not included; see `examples/README.md` to download it.

---

## Quick start

1. `notebooks/make_fake_inputs.ipynb` makes one fake target and runs it through Mirage and
   detector1 (outputs written to `output/sim_files/`). It checks the positions of the real and fake
   targets, compares their up-the-ramp aperture sums, and maps the log-likelihood over a grid of
   RA/Dec rates.
2. `notebooks/make_fake_mcmc.ipynb` runs the MCMC fit and shows trace and corner plots, the best-fit
   magnitude and RA/Dec rates, and a check of the best-fit ramp against the real one. Its chain and
   figures (one PDF) are saved to `output/dump/`, named after the inputs, walkers and steps. It
   measures the real target on the ramp file from step 1, so run step 1 first.

`scripts/run_mcmc.py` is the same MCMC as a script, for long runs in a terminal (e.g. inside tmux);
all its figures go into one PDF.

Inputs are set in the notebooks' inputs cell:

```python
offset_ras, offset_decs = 1.2, 1.2      # fake target's offset from the real one (arcsec)
# fake target's RA/Dec rate (arcsec/hour) and magnitude offset; ra_rate, dec_rate are the real target's
delta_ra_per_time, delta_dec_per_time, dmag = ra_rate*1.2, dec_rate*1.2, 0.
```

From Python, each step is a function, e.g.:

```python
import groove
from groove.ephemeris import make_fake_ephemeris, make_fake_catalog
fake_ephems = make_fake_ephemeris(uncal_file, ephem_file, offset_ras=1.2, offset_decs=1.2,
                                  delta_ra_per_time=0.288, delta_dec_per_time=-0.036, dmag=0.0)
```

Offsets can also be given in detector pixels (`offset_unit='pixel'`, with `gwcs_file=`).

The notebooks keep the outputs of example runs; `examples/test_runs/` has more (see
`examples/README.md`).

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

## Running the MCMC

- Each evaluation (simulation + detector1 + photometry) takes ~90 s on one core and needs ~11 GB of
  memory.
- emcee moves half of the walkers at a time, so at most `nwalkers / 2` evaluations run in parallel.
  The pool size is `min(CPU limit, nwalkers // 2)`, where the CPU limit is read from the container's
  cgroup quota if there is one. Check that `nwalkers / 2 × 11 GB` fits in memory.
- Mirage's prepared dark is made once per exposure, before the workers start, and shared by them.
- With 6 walkers (3 workers), each step takes ~2.4 min: 50 steps take ~2 h.
- The chain is saved as it runs (`emcee` HDF5 backend, in `output/dump/`), so an interrupted run is
  not lost.

---

## Modified Mirage and jwst files

`groove/patched/` holds modified copies of three files, at the same paths as in the original packages.
`groove/overlay.py` loads them in place of the installed versions.

| File | Base version | Change |
|---|---|---|
| `mirage/seed_image/catalog_seed_image.py` | Mirage 2.5.0 | RA/Dec ↔ pixel conversions use the exposure's gWCS instead of SIAF + pointing; PSF libraries are chosen by observation date |
| `mirage/psf/psf_selection.py` | Mirage 2.5.0 | the PSF library is chosen by the observation date in its file name; the WFE type is read from the file name |
| `jwst/pipeline/calwebb_detector1.py` | jwst 3.0.0 | `Detector1Pipeline.process(input, fake=None)` adds the fake ramp after `linearity` |

See `groove/patched/PATCHES.md` for the details and `groove/patched/diffs/` for the diffs. The
original files are © AURA, BSD-3-Clause; their license notices are in `groove/patched/`.

---

## Known limitations

- Only NIRCam short-wavelength full-frame imaging has been tested.
- The fake target moves in a straight line at a constant rate (from the ephemeris over the hour after
  the exposure start).
- RA offsets and rates are in the RA coordinate (not multiplied by cos Dec).
- The photometry uses the first integration.
- The Horizons ephemeris is read assuming a fixed header length (72 lines). TODO: make parsing robust.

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
