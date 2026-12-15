# Modified Mirage and jwst files

GROOVE loads these four files in place of the installed ones (`groove/overlay.py`). They are modified
copies of files from:

- **Mirage 2.5.0**, git commit `e00895ff8bc17d6fee3789df88a3770807ec696d` of
  <https://github.com/spacetelescope/mirage>
- **jwst 3.0.0**, <https://github.com/spacetelescope/jwst>

Both are © Association of Universities for Research in Astronomy (AURA) and distributed under the
BSD 3-Clause license; their license notices are in `LICENSE_mirage` and `LICENSE_jwst`.

The full changes are in `diffs/` (unified diffs against the installed files). In the two Mirage files,
the main added blocks are marked with `##### added ... #####` comments.

## `mirage/seed_image/catalog_seed_image.py` (Mirage 2.5.0)

- **gWCS astrometry.** `make_seed(gwcs_dir=...)` reads the exposure's gWCS
  (`<exposure>_tweakreg_gwcs.asdf` in `gwcs_dir`; files split per integration, `..._int2_uncal.fits`,
  use their exposure's gWCS). `RADecToXY_astrometric` and `XYToRADec` use it instead of the SIAF + pointing
  transformation, so sources land where the exposure's aligned astrometry puts them.
- **PSF library by observation date.** The observation date and time from the yaml
  (`Output: date_obs, time_obs`) are passed as `obs_date` to `get_gridded_psf_library` and
  `get_psf_wings`.
- `classdir` (Mirage's config and logging files) points at the installed mirage package, since this
  file is loaded from `groove/patched/`.
- **Frame timing of each integration.** The number of frames in the exposure and the first frame of
  each integration (used to place a moving target at each frame) follow the NIRCam readout timing in
  JDox: an integration is (nframes + nskip) × (ngroups − 1) + nframes frames (no skipped frames after
  its last group), followed by the reset frames before the next integration.

## `mirage/seed_image/ephemeris_tools.py` (Mirage 2.5.0)

- `read_ephemeris_file` converts all the rows to RA/Dec with one `SkyCoord` call instead of one per row
  (about 1 s instead of 3–5 s for a 10,080-row ephemeris). The same rows are kept: those after the
  `Date__(UT)__HR:MN` line, up to the closing `*****` line, with a date, a time and six numeric RA/Dec
  fields. Extra columns after them (APmag, rates) are ignored.

## `mirage/psf/psf_selection.py` (Mirage 2.5.0)

- `get_gridded_psf_library` and `get_psf_wings` take `obs_date`: the library file name must end in
  `_<obs_date>.fits` (as written by `groove.psf_library`). If no file matches, they raise an error
  instead of searching the library by file headers, which can't tell libraries of different dates
  apart.
- `confirm_gridded_properties` reads the wavefront error type (`predicted` / `requirements`) from the
  file name instead of the `OPD_FILE` header keyword.
- `classdir` points at the installed mirage package.

## `jwst/pipeline/calwebb_detector1.py` (jwst 3.0.0)

- `Detector1Pipeline.process(input_data, fake=None, linearized=None)`: the fake target's linear ramp
  (`fake`, a file or RampModel) is added to the data right after the `linearity` step, so the fake goes
  through the rest of detector1 (`dark_current`, `jump`, `ramp_fit`, ...) like the real signal.
- `linearized`: the input data after the steps up to `linearity` (`group_scale` ... `linearity`), made
  beforehand (`groove.detector1.linearize`). Those steps are then not run again; a copy of it is used.
- With `keep_calibrated_ramp = True` set on the pipeline, the corrected ramp is kept in memory
  (`pipeline.calibrated_ramp`) instead of only being written to `ramp.fits`.
