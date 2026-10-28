import os, glob, sys

from jwst import datamodels
import asdf
from asdf import AsdfFile

from astropy.io import fits
from astropy.wcs import WCS

nircam_filter = sys.argv[1]
visit_id = sys.argv[2]

base_dir = "/arc/projects/jwst-tnos/MarsSandbox/Panoramic"

files = sorted(glob.glob(f"{base_dir}/calwebb3/{nircam_filter}/{visit_id}/tweakreg/*tweakreg.fits"))

outdir = f"{base_dir}/gwcs_files/{nircam_filter}/{visit_id}"
os.makedirs(outdir, exist_ok=True)

for file in files:
    fn = os.path.basename(file)
    outfile = fn.replace(".fits", "_gwcs.asdf")
    outfile_path = f"{outdir}/{outfile}"

    print(f"Saving gWCS into {outfile_path}")

    with datamodels.open(file) as model:
        tree = {"wcs": model.meta.wcs}

        with AsdfFile(tree) as wcs_file:
            wcs_file.write_to(outfile_path)