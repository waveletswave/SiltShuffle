"""Check the regional map against independent geometry, DEM and reach results."""
import argparse
import csv
import re
import subprocess
from pathlib import Path

from PIL import Image

TITLE = "North_Inlet_regional_3m_4m_5m"
# Independent full-area native-cell search and full-domain exterior-water calculation.
COVERED_M = {0: 142221.924, 4: 28473.085, 6: 16551.396, 7: 162446.996}
TOTAL_M = {0: 195518.423, 4: 38578.217, 6: 23262.947, 7: 277356.096}


def check(out):
    with (out/"bank_lengths.csv").open(newline="") as f:
        lengths = list(csv.DictReader(f))
    if sorted(int(r["code"]) for r in lengths) != list(range(8)):
        raise ValueError("Incomplete regional bank classes")
    for r in lengths:
        code = int(r["code"])
        classified = sum(int(r[f"kept_{w}m"]) * bit for w,bit in ((3,4),(4,2),(5,1)))
        shown = float(r["dem_supported_m"])
        total = shown + float(r["outside_dem_support_m"])
        if classified != code or abs(shown-COVERED_M.get(code,0)) > .02 or abs(total-TOTAL_M.get(code,0)) > .02:
            raise ValueError(f"Regional bank lengths differ for class {code}")
    with (out/"coverage.csv").open(newline="") as f:
        domain, = csv.DictReader(f)
    if (int(domain["valid_elevation_cells"]) != 63442205 or int(domain["valid_relief_cells"]) != 63418505
            or abs(float(domain["north_platform_m2"]) - 25026100.5062) > .02):
        raise ValueError("North area or native DEM coverage differs")
    with (out/"sampled_banks.csv").open(newline="") as f:
        reaches = list(csv.DictReader(f))
    ridges = [r for r in reaches if r["morphology"] == "clear candidate ridge"]
    if len({r["reach"] for r in reaches}) != 25 or len(ridges) != 7:
        raise ValueError("Unexpected C/N ridge sample")
    expected = {3: {"C103","C317","C576","N111","N139"}, 4: {"C103","N139"}, 5: {"C103","N139"}}
    for w, sites in expected.items():
        if {r["reach"] for r in ridges if float(r[f"retained_fraction_{w}m"]) >= .5} != sites:
            raise ValueError(f"Ridge retention differs at {w} m")
    with Image.open(out/(TITLE+".png")) as im:
        im.load()
        if im.size != (3840,3744) or len(im.convert("RGB").resize((200,200)).getcolors(40000)) < 100:
            raise ValueError("PNG dimensions or rendered map content differ")
    pdf = str(out/(TITLE+".pdf"))
    info = subprocess.check_output(["pdfinfo",pdf],text=True)
    if not re.search(r"^Pages:\s+2$",info,re.M):
        raise ValueError("Expected an overview and a native-resolution detail page")
    imgs = subprocess.check_output(["pdfimages","-f","2","-l","2","-list",pdf],text=True)
    tiles = [line.split() for line in imgs.splitlines() if re.match(r"\s*2\s+\d+\s+image\s",line)]
    if len(tiles) < 50 or not any(row[3:5] == ["1024","1024"] for row in tiles):
        raise ValueError("PDF detail page is missing its native-resolution basemap tiles")
    # Confirm physical PDF image scale, using the data-space extent and the detail-page layout.
    # With a 0.5 m pixel, 10508 m shown in 0.871 * 23 inches gives ~1049 pixels per inch.
    if any(abs(float(row[12]) - 1049) > 3 or abs(float(row[13]) - 1049) > 3 for row in tiles):
        raise ValueError("Detail tiles did not retain their native ground resolution")
    for page, phrase in [(1,"Candidate supply banks"), (2,"Regional bank detail")]:
        txt = subprocess.check_output(["pdftotext","-f",str(page),"-l",str(page),pdf,"-"],text=True)
        if phrase not in txt:
            raise ValueError(f"PDF page {page} text missing")
    print("PASS — 3/4/5 m regional bank lengths, coverage, ridge sample, PNG and two-page PDF verified.")


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("out", type=Path)
    check(p.parse_args().out)
