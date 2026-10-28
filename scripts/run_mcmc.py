#! /usr/bin/env python
"""MCMC fit of the fake TNO to GK56: the terminal version of make_fake_mcmc.ipynb.

Same steps as the notebook (inputs, GK56 aperture sums on its ramp_file, emcee over
(delta_ra_per_time, delta_dec_per_time, dmag), results, best-fit check). The emcee progress bar shows in the
terminal; all figures (trace plot, corner plot, best-fit check) go into one pdf, mcmc_figures.pdf in config.dump_dir.
Run make_fake_inputs.ipynb first: GK56's aperture sums are measured on its ramp file (config.sim_dir).

Run it in a terminal inside tmux, so it keeps running when the browser is refreshed or closed:
    tmux new -s mcmc
    python scripts/run_mcmc.py
    (Ctrl-b then d to detach; tmux attach -t mcmc to come back)
"""
import os, sys
from datetime import datetime
import contextlib
import logging
import warnings
import glob
import multiprocessing as mp

import corner
import emcee
from threadpoolctl import threadpool_limits

import matplotlib
matplotlib.use('Agg')       # no display in the terminal: figures go to the pdf
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from astropy.wcs.utils import pixel_to_skycoord

# Installed Mirage/jwst, with the altered files in groove/patched/ loaded in place of the installed ones:
# must come first, before anything imports mirage or jwst
import groove
from groove import config
from groove.ephemeris import make_fake_ephemeris, make_fake_catalog, real_target_rate, real_apmag
from groove.yaml_maker import make_yaml

from groove.seed import make_seed
from groove.psf_library import make_psf_library
from groove.ramp import make_ramp, prepare_dark
from groove.positions import check_tno_position
from groove.photometry import aperture_sum

# calwebb_detector1 (modified jwst 3.0.0): real uncal + fake ramp added after linearity
from groove.detector1 import run_detector1

sim_dir = config.sim_dir     # where Mirage and detector1 write their outputs

# Inputs: the uncal file (download from MAST into examples/) and the real target's Horizons ephemeris
uncal_name = 'jw01568001013_02101_00001_nrcb2_uncal.fits'
uncal_file = f'{config.examples_dir}/{uncal_name}'
ephem_file = f'{config.examples_dir}/GK56_ephem.txt'

# Fake TNO: offset from the real TNO at DATE-BEG (arcsec, RA offset not multiplied by cos(Dec))
offset_ras, offset_decs = 1.2, 1.2

# Fake TNO: RA/Dec rate (arcsec/hour, RA rate not multiplied by cos(Dec); GK56's is 0.288, -0.036)
# and magnitude offset from the real TNO's APmag
delta_ra_per_time, delta_dec_per_time, dmag = 0.346, -0.043, 0.

# flat priors
v_lo, v_hi = -2, 2      # delta_ra_per_time, delta_dec_per_time (arcsec/hour)
m_lo, m_hi = -1., 1.        # dmag

params0 = [delta_ra_per_time, delta_dec_per_time, dmag]   # starting point, assume it is the same as real

# Set up the emcee sampler
ndim = 3        # Number of parameters: delta_ra_per_time, delta_dec_per_time, dmag
nwalkers = 6   # Number of walkers
nsteps = 10   # Number of steps for each walker

# Starting spread of the walkers around params0
init_spread = 0.1

dump_dir = config.dump_dir
os.makedirs(dump_dir, exist_ok=True)
fig_file = f'{dump_dir}/mcmc_figures.pdf'       # all figures of this run

# RA/Dec rate of the real TNO (arcsec/hour) over the hour after DATE-BEG
ra_rate, dec_rate = real_target_rate(ephem_file, uncal_file)
print(ra_rate, dec_rate)
print(delta_ra_per_time, delta_dec_per_time)

"""
if the fake moved at (v_ra, v_dec) arcsec/hour in RA/Dec and were dmag brighter/fainter than it,
how well would its ramp match the real object's ramp, group by group?
"""

@contextlib.contextmanager
def quiet():
    """Hide the Mirage / detector1 / CRDS logs, prints and warnings (the emcee progress bar still shows)."""
    logging.disable(logging.CRITICAL)
    try:
        with open(os.devnull, 'w') as devnull, contextlib.redirect_stdout(devnull), \
             contextlib.redirect_stderr(devnull), warnings.catch_warnings():
            warnings.simplefilter('ignore')
            yield
    finally:
        logging.disable(logging.NOTSET)

def P_log(params, return_fake_fluxes=False):
    """
    params = (v_ra, v_dec, dmag): fake's RA/Dec rate in arcsec/hour (delta_ra_per_time, delta_dec_per_time,
    RA rate not multiplied by cos(Dec)) and its magnitude offset from the real TNO.
    Its offset from the real TNO is offset_ras/offset_decs (inputs above).
    The fake is re-simulated (ephemeris -> Mirage -> detector1); the seed image, fake ramp and detector1
    output stay in memory, the few small files (ephemeris, catalog, yaml, dark prep) go to dump/<pid>/.
    Its aperture sums along its track are compared with the real object's (pxvals_real) group by group."""
    v_ra, v_dec, dmag = params ###trial speed and magnitude offset

    with quiet():
        out = f'{dump_dir}/{os.getpid()}'          # one folder per process
        os.makedirs(out, exist_ok=True)
        for old in glob.glob(f'{out}/*_ephemeris.txt'):
            os.remove(old)

        fake_eph = make_fake_ephemeris(uncal_file, ephem_file, offset_ras=offset_ras, offset_decs=offset_decs,
                                       delta_ra_per_time=v_ra, delta_dec_per_time=v_dec, dmag=dmag, out_dir=out)
        cat = make_fake_catalog(uncal_file, ephem_file, fake_eph, dmag=dmag, cat_file=f'{out}/fake_tnos.cat')
        yml = make_yaml(uncal_file, moving_target_list=cat, yaml_dir=out, output_dir=out)
        seed = make_seed(yml, in_memory=True)
        sim = run_detector1(uncal_file, make_ramp(yml, seed=seed, in_memory=True), output_dir=out, in_memory=True)

        # fake's centroid in the last group, propagated back to every group at the trial speed
        pos = check_tno_position(sim, {'fake': fake_eph[0]}, integ=1, group=ngroup, size=25, plot=False,
                                 header_file=uncal_file)
        c = pixel_to_skycoord(pos['fake'][-2], pos['fake'][-1], w0, mode='wcs')
        dt_hr = (np.arange(1, ngroup + 1) - ngroup) * tgroup / 3600.
        track = list(zip(*w0.world_to_pixel_values(c.ra.deg + v_ra * dt_hr / 3600.,
                                                    c.dec.deg + v_dec * dt_hr / 3600.)))

        sim_data = sim.data[0]                     # integration 1
        fake = np.array([(g, *aperture_sum(sim_data[g - 1], track[g - 1], aperture_type="rectangular", size=aper_rad))
                         for g in range(1, ngroup + 1)])
    if return_fake_fluxes:
        return fake

    lnL = -0.5 * np.sum((fake[:, 1] - pxvals_real[:, 1])**2 / (pxvals_real[:, 2]**2 + fake[:, 2]**2))
    return lnL

print('Measuring GK56 (and making the PSF library if it is not there yet) ...')
# Measure GK56 quietly (no prints), so only the emcee progress bar shows
with quiet():
    # PSF library for the uncal's date/detector/filter (the same one make_seed uses): made here once,
    # before the MCMC workers start, if it isn't there yet (~100 s), so the workers' make_seed calls
    # only find it and never make it at the same time
    h0 = fits.getheader(uncal_file)
    make_psf_library(f"{h0['DATE-OBS']}T{h0['TIME-OBS']}", h0['APERNAME'].split('_')[0], h0['FILTER'], h0['PUPIL'])

    # Mirage's prepared dark for this uncal: made here once, in memory, before the workers start,
    # so that they all share this one copy (make_ramp reuses it) instead of each making its own
    out = f'{dump_dir}/{os.getpid()}'
    os.makedirs(out, exist_ok=True)
    prepare_dark(make_yaml(uncal_file, yaml_dir=out, output_dir=out))

    fake_ephems = make_fake_ephemeris(uncal_file, ephem_file, offset_ras=offset_ras, offset_decs=offset_decs,
                                      delta_ra_per_time=delta_ra_per_time, delta_dec_per_time=delta_dec_per_time, dmag=dmag)

    ramp_file = f'{sim_dir}/{uncal_name.replace('uncal', 'ramp')}'

    # Rough positions of the real GK56 and the fake TNO in the detector1 ramp
    targets = {'GK56': ephem_file, 'fake': fake_ephems[0]}

    positions = check_tno_position(ramp_file, targets, integ=1, group=10, size=25)

    with fits.open(ramp_file) as fn:
        tgroup = fn[0].header['TGROUP']
        w0 = WCS(fn['SCI'].header, naxis=2)     # same 2D WCS that check_tno_position uses

    # positions[name] = (wcs x, wcs y, centroid x, centroid y) from check_tno_position
    real_coords = pixel_to_skycoord(positions['GK56'][-2], positions['GK56'][-1], w0, mode='wcs')
    real_cent_ra, real_cent_dec = real_coords.ra.deg, real_coords.dec.deg

    imp_coords = pixel_to_skycoord(positions['fake'][-2], positions['fake'][-1], w0, mode='wcs')
    imp_cent_ra, imp_cent_dec = imp_coords.ra.deg, imp_coords.dec.deg

    # Propagate the group-10 centroids (integration 1) back to groups 1-9 with the real TNO's rate.
    # Groups are TGROUP seconds apart; rates are in arcsec/hour, in the RA coordinate (no cos(Dec)).
    # The fake moves at delta_ra_per_time / delta_dec_per_time (arcsec/hour).
    g_ref = 10                                      # group the centroids were measured in (check_tno_position above)
    ngroup = fits.getheader(ramp_file)['NGROUPS']

    group_centroids = {'GK56': {}, 'fake': {}}      # {name: {group: (x, y)}}
    for g in range(1, ngroup + 1):
        dt_hr = (g - g_ref) * tgroup / 3600.        # hours relative to group 10 (negative = earlier)

        ra = real_cent_ra + ra_rate * dt_hr / 3600.     # arcsec/hour * hour = arcsec -> degrees
        dec = real_cent_dec + dec_rate * dt_hr / 3600.
        group_centroids['GK56'][g] = tuple(map(float, w0.world_to_pixel_values(ra, dec)))

        ra = imp_cent_ra + delta_ra_per_time * dt_hr / 3600.
        dec = imp_cent_dec + delta_dec_per_time * dt_hr / 3600.
        group_centroids['fake'][g] = tuple(map(float, w0.world_to_pixel_values(ra, dec)))

    # integration 1 of the ramp (ngroup, y, x)
    integ_ref = 1                                   # integration the centroids were measured in (check_tno_position above)
    with fits.open(ramp_file) as fn:
        ramp = fn['SCI'].data[integ_ref - 1].astype(float)     # (ngroup, y, x)

    # Aperture sum of the real and fake TNO in each group, at the propagated positions (above)
    aper_rad = 2.5

    pxvals_real = []
    for g in range(1, ngroup + 1):
        # aperture sum on this group's cumulative frame
        flux, err = aperture_sum(ramp[g - 1], group_centroids['GK56'][g],
                                 aperture_type="rectangular", size=aper_rad)
        pxvals_real.append((g, flux, err))

    pxvals_real = np.array(pxvals_real)        # columns: group, aperture sum, err

def log_prior(params):
    v_ra, v_dec, dmag = params
    if v_lo <= v_ra <= v_hi and v_lo <= v_dec <= v_hi and m_lo <= dmag <= m_hi:
        return 0.0          # flat inside the box
    return -np.inf          # zero probability outside


def log_prob(params):
    lp = log_prior(params)
    if not np.isfinite(lp):
        return -np.inf      # skip the simulation for rejected steps
    return lp + P_log(params)

# Number of steps vs run time with 20 walkers (10 workers): each step is 2 rounds of 10 evaluations
# at ~96-110 s per round, plus 2 rounds for the 20 starting walkers:
#     nsteps ~ (run time / round time - 2) / 2
#
#   run time   steps (110 s - 96 s rounds)   samples (20 x steps)
#   1 h          15 - 17                        300 - 340
#   2 h          31 - 36                        620 - 720
#   3 h          48 - 55                        960 - 1,100
#   5 h          80 - 92                      1,600 - 1,840
#   8 h         129 - 149                     2,580 - 2,980
#   12 h        195 - 224                     3,900 - 4,480
#   24 h        391 - 449                     7,820 - 8,980
#   2 days      784 - 899                    15,680 - 17,980
#   5 days    1,962 - 2,249                  39,240 - 44,980

# Initialize walkers randomly around the starting point (params0), all inside the flat prior:
# a walker that starts outside has log_prob -inf and never moves. Walkers that land outside are
# drawn again (not clipped: clipping would put them all on the boundary, at the same value)
lo, hi = np.array([v_lo, v_lo, m_lo]), np.array([v_hi, v_hi, m_hi])
if np.any((np.array(params0) < lo) | (np.array(params0) > hi)):
    raise ValueError(f'params0 = {params0} is outside the prior {lo} - {hi}')
pos = params0 + init_spread * np.random.randn(nwalkers, ndim)
outside = np.any((pos < lo) | (pos > hi), axis=1)
while outside.any():
    pos[outside] = params0 + init_spread * np.random.randn(outside.sum(), ndim)
    outside = np.any((pos < lo) | (pos > hi), axis=1)

def one_thread():
    threadpool_limits(1)    # 1 numpy/MKL/OpenMP thread per worker (10 workers on 12 cores)

# save the chain as it runs (dump/mcmc_chain.h5), so an interruption doesn't lose it
backend = emcee.backends.HDFBackend(f'{dump_dir}/mcmc_chain.h5')
backend.reset(nwalkers, ndim)

# CPU limit of this container/job (cgroup quota), else the CPUs this process may use
# (mp.Pool() alone would use os.cpu_count(), the whole host: 192 here, with a 12-core quota)
try:
    quota, period = open('/sys/fs/cgroup/cpu.max').read().split()
    ncores = int(quota) // int(period) if quota != 'max' else len(os.sched_getaffinity(0))
except FileNotFoundError:
    ncores = len(os.sched_getaffinity(0))

print(f'Running the MCMC: {nwalkers} walkers, {nsteps} steps')
# emcee only runs nwalkers/2 evaluations at once (it moves half of the walkers at a time),
# so more than nwalkers // 2 workers would sit idle. Each evaluation needs ~11 GB.
with mp.Pool(min(ncores, nwalkers // 2)) as pool:
    # Set up the sampler
    sampler = emcee.EnsembleSampler(nwalkers, ndim, log_prob, pool=pool, backend=backend)
    # Run the sampler
    sampler.run_mcmc(pos, nsteps, progress=True)

# Get the samples (also saved in dump/mcmc_chain.h5)
samples = sampler.get_chain()

# Flatten the samples, discarding the first 10% of the steps as burn-in
flat_samples = sampler.get_chain(discard=int(nsteps*0.1), thin=1, flat=True)
print(flat_samples.shape)

labels = [r"delta\_ra\_per\_time", r"delta\_dec\_per\_time", "dmag"]

with PdfPages(fig_file) as pdf:
    # trace plot
    fig, axes = plt.subplots(ndim, figsize=(10, 7), sharex=True)
    for i in range(ndim):
        ax = axes[i]
        ax.plot(samples[:, :, i], "k", alpha=0.3)
        ax.set_xlim(0, len(samples))
        ax.set_ylabel(f'${labels[i]}$')
        ax.yaxis.set_label_coords(-0.1, 0.5)
    axes[-1].set_xlabel("step number")
    pdf.savefig(fig)
    plt.close(fig)

    # corner plot (truths: params0, the walkers' starting point)
    fig = corner.corner(flat_samples, labels=[r'$delta\_ra\_per\_time$', r'$delta\_dec\_per\_time$', r'$dmag$'],
                        truths=params0, show_titles=True)
    pdf.savefig(fig)
    plt.close(fig)

    # 16/50/84 percentiles of each parameter
    med_params = []
    for i, name in enumerate(['delta_ra_per_time', 'delta_dec_per_time', 'dmag']):
        mcmc = np.percentile(flat_samples[:, i], [16, 50, 84])
        q = np.diff(mcmc)
        med_params.append([mcmc[1], q[0], q[1]])
        print(f'{name} = {mcmc[1]:.3f} -{q[0]:.3f} +{q[1]:.3f}')

    # dmag from the MCMC -> GK56's magnitude in the uncal's filter (F150W2)
    # Each trial dmag simulated a fake of magnitude APmag(GK56) + dmag; the posterior of dmag is the offset that
    # makes the fake's cumulative aperture sums match GK56's, so APmag + dmag is GK56's measured magnitude.
    dmag_samples = flat_samples[:, 2]
    lo, med, hi = np.percentile(dmag_samples, [16, 50, 84])
    print(f'dmag = {med:.3f} +{hi - med:.3f} -{med - lo:.3f}')

    apmag = real_apmag(ephem_file, datetime.fromisoformat(fits.getheader(uncal_file)['DATE-BEG']))
    print(f'Horizons APmag = {apmag:.3f}  ->  GK56 F150W2 mag = {apmag + med:.3f} +{hi - med:.3f} -{med - lo:.3f}')

    # RA/Dec rates from the MCMC (arcsec/hour)
    for i, name in enumerate(['delta_ra_per_time', 'delta_dec_per_time']):
        lo, med, hi = np.percentile(flat_samples[:, i], [16, 50, 84])
        print(f'{name} = {med:.3f} +{hi - med:.3f} -{med - lo:.3f}')

    # the single best sample
    print('best (delta_ra_per_time, delta_dec_per_time, dmag):', np.array(med_params)[:,0])

    print('real(vel_ra, vel_dec, mag):', ra_rate, dec_rate, apmag)
    print('best (vel_ra, vel_dec, mag):', med_params[0][0], med_params[1][0], apmag+med_params[2][0])

    print('Best-fit check: simulating the fake at the best fit and at the initial guess ...')
    # Check: re-simulate the fake at the initial guess (params0) and at the MCMC best fit (medians above),
    # and compare their up-the-ramp aperture sums with GK56's
    best_params = np.array(med_params)[:, 0]
    pxvals_best = P_log(best_params, return_fake_fluxes=True)    # columns: group, aperture sum, err
    pxvals_init = P_log(params0, return_fake_fluxes=True)

    fig = plt.figure()
    fnum = np.arange(1,11,1)
    plt.errorbar(fnum, pxvals_real[:,1], yerr=pxvals_real[:,2], fmt='o', c='b', capsize=3, label='real')
    plt.errorbar(fnum, pxvals_init[:,1], yerr=pxvals_init[:,2], fmt='o', c='gray', capsize=3, label='fake (initial guess)')
    plt.errorbar(fnum, pxvals_best[:,1], yerr=pxvals_best[:,2], fmt='o', c='r', capsize=3, label='fake (best fit)')

    plt.xticks(fnum)
    plt.legend()

    pdf.savefig(fig)
    plt.close(fig)

print(f'Figures saved to {fig_file}')
