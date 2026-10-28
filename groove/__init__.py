"""GROOVE: GROup-by-group phOtometry Of moVing objEcts.

Importing groove sets the reference data paths (config) and loads the modified Mirage/jwst files
in place of the installed ones (overlay), so import it before anything imports mirage or jwst.
"""
from . import config
from . import overlay
