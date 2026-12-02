"""Check the two presentation PNGs and the two-page regional / C PDF."""
import argparse
from pathlib import Path
import re
import subprocess

from PIL import Image


def check_figures(out):
    for stem in ("North_Inlet_distance_changes", "Test_C_distance_changes"):
        with Image.open(out/(stem+".png")) as im:
            im.load()
            if min(im.size) < 1000 or len(im.convert("RGB").resize((220,220)).getcolors(48400)) < 20:
                raise ValueError(f"The {stem} overview does not contain a complete rendered map.")
    pdf = str(out/"North_Inlet_distance_changes.pdf")
    info = subprocess.check_output(["pdfinfo",pdf],text=True)
    if not re.search(r"^Pages:\s+2$", info, re.M):
        raise ValueError("Expected one regional and one Test C page.")
    for page in (1,2):
        idx=str(page)
        images=subprocess.check_output(["pdfimages","-f",idx,"-l",idx,"-list",pdf],text=True)
        if not re.search(rf"^\s*{idx}\s+\d+\s+image\s+", images,re.M):
            raise ValueError(f"Missing map raster on PDF page {page}.")
        labels=subprocess.check_output(["pdftotext","-f",idx,"-l",idx,pdf,"-"],text=True)
        if any(str(w) not in labels for w in (3,4,5)):
            raise ValueError(f"Missing width labels on PDF page {page}.")
    print("Verified both PNGs and both PDF pages.")


if __name__ == "__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("out",type=Path)
    check_figures(p.parse_args().out)
