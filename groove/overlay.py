"""Use the installed Mirage 2.5.0 and jwst 3.0.0, with the files altered for GROOVE (in patched/)
loaded in place of the installed ones.

patched/ keeps only the altered files, at the same paths as in the packages:
    patched/mirage/psf/psf_selection.py
    patched/mirage/seed_image/catalog_seed_image.py
    patched/mirage/seed_image/ephemeris_tools.py
    patched/jwst/pipeline/calwebb_detector1.py
Installed packages: mirage 2.5.0 (git commit e00895ff8bc17d6fee3789df88a3770807ec696d of
https://github.com/spacetelescope/mirage) and jwst 3.0.0. See patched/PATCHES.md.

This is imported before anything imports mirage or jwst (import groove does it).
"""
import importlib.abc
import importlib.util
import os, sys

patched_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'patched')


class OverlayFinder(importlib.abc.MetaPathFinder):
    """Load module a.b.c from patched/a/b/c.py when that file exists; everything else
    (including the packages themselves) comes from the installed packages."""
    def find_spec(self, name, path=None, target=None):
        filename = os.path.join(patched_dir, *name.split('.')) + '.py'
        if os.path.isfile(filename):
            return importlib.util.spec_from_file_location(name, filename)
        return None


if not any(isinstance(f, OverlayFinder) for f in sys.meta_path):
    loaded = [m for m in ('mirage', 'jwst') if m in sys.modules]
    if loaded:
        raise ImportError(f'{loaded} already imported: import groove before anything imports mirage or jwst')
    sys.meta_path.insert(0, OverlayFinder())
