"""Paths and settings for GROOVE, in one place.

Reference data: set these environment variables to your own copies (the defaults are the paths
on the machine GROOVE was developed on):
    CRDS_PATH, CRDS_SERVER_URL   CRDS reference files (detector1 and Mirage)
    MIRAGE_DATA                  Mirage reference data (darks, cosmic rays, gridded PSF library)
    STPSF_PATH                   STPSF data

GROOVE's own folders (environment variables, with defaults in the repository):
    GROOVE_OUTPUT_DIR            outputs: Horizons and fake ephemerides, catalogs, yaml files, simulations,
                                 per-process scratch files, MCMC chains, figures (default: output/)
    GROOVE_GWCS_DIR              folder with each exposure's <exposure>_tweakreg_gwcs.asdf (default: examples/gWCS/)
    GROOVE_POINTSOURCE_CATALOG   Mirage point-source catalog written into the yaml (default: examples/catalog2.cat)

Mirage, jwst and STPSF read their environment variables when they are imported, so this is imported
first (import groove does it).
"""
import os

# Reference data
os.environ.setdefault('CRDS_PATH', '/arc/projects/jwst-tnos/crds_cache_June2026')
os.environ.setdefault('CRDS_SERVER_URL', 'https://jwst-crds.stsci.edu')
os.environ.setdefault('MIRAGE_DATA', '/arc/projects/jwst-tnos/crds_cache_June2026/mirage_data')
os.environ.setdefault('STPSF_PATH', '/arc/projects/jwst-tnos/crds_cache_June2026/stpsf-data')

repo_dir = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
examples_dir = os.path.join(repo_dir, 'examples')

# Outputs
output_dir = os.environ.get('GROOVE_OUTPUT_DIR', os.path.join(repo_dir, 'output'))
catalog_dir = os.path.join(output_dir, 'catalogs')      # fake_tnos.cat
ephem_dir = os.path.join(catalog_dir, 'ephemeris')     # Horizons ephemerides (groove.horizons) and fake ephemerides
yaml_dir = os.path.join(output_dir, 'yaml_files')       # Mirage yaml files
sim_dir = os.path.join(output_dir, 'sim_files')         # Mirage and detector1 outputs
dump_dir = os.path.join(output_dir, 'dump')             # per-process scratch files (dump/<pid>/) and MCMC chains
figures_dir = os.path.join(output_dir, 'figures')       # the notebooks' figures
uncal_ints_dir = os.path.join(output_dir, 'uncal_ints')  # split_integrations output

# Inputs
gwcs_dir = os.environ.get('GROOVE_GWCS_DIR', os.path.join(examples_dir, 'gWCS'))
pointsource_catalog = os.environ.get('GROOVE_POINTSOURCE_CATALOG', os.path.join(examples_dir, 'catalog2.cat'))
