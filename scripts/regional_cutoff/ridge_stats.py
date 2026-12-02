"""Re-evaluate the frozen, width-blinded C/N reach sample at 3, 4, and 5 m."""

import csv
from pathlib import Path
import sys

import numpy as np
import shapely


WIDTHS = (3, 4, 5)
RIDGE = "clear candidate ridge"


def measure_sample(repo, original_platform, scenarios):
    """Return one record per historical 30 m bank; scenario polygons must be unclipped."""
    repo = Path(repo)
    package = repo / "scripts" / "north_inlet_3m_5m"
    sys.path.insert(0, str(package / "banks"))
    sys.path.insert(0, str(repo / "SiltShuffle_stage03"))
    from reproduce_reaches import morphology, retained_fractions, select_reaches
    from width_pruning import clean_footprint

    platform = clean_footprint(original_platform).platform
    shapely.prepare(platform)
    stage = repo / "results" / "03_width_vs_order_20261120" / "stage03_network_definition.gpkg"
    reaches = select_reaches(stage, platform)
    readings = morphology(package / "banks" / "frozen_terrain_readings.csv")
    reference_file = package / "reference" / "independent_reaches_3m_5m.csv"
    with reference_file.open(newline="") as stream:
        reference = {row["reach"]: row for row in csv.DictReader(stream)}
    if {site["reach"] for site in reaches} != set(readings) or set(readings) != set(reference):
        raise ValueError("Sample IDs differ from the frozen C/N bank readings or reference.")

    rows = []
    for site in reaches:
        key = site["reach"]
        ref = reference[key]
        centre = site["centre"]
        expected_xy = [float(ref["central_bank_e_m"]), float(ref["central_bank_n_m"])]
        if (not np.allclose(centre, expected_xy, rtol=0, atol=1e-4)
                or site["area"] != ref["area"] or readings[key] != ref["morphology"]):
            raise ValueError(f"Bank position, area, or frozen morphology differs for {key}.")
        rows.append(dict(reach=key, area=site["area"], easting_m=float(centre[0]),
                         northing_m=float(centre[1]), morphology=readings[key]))
    for width in WIDTHS:
        fractions = retained_fractions(scenarios[width], reaches)
        for row, frac in zip(rows, fractions, strict=True):
            if width in (3, 5):
                expected = float(reference[row["reach"]][f"candidate_bank_fraction_w{width}"])
                if not np.isclose(frac, expected, rtol=0, atol=1e-9):
                    raise ValueError(f"{row['reach']} at {width} m differs from the archived run.")
            row[f"retained_fraction_{width}m"] = frac
    return rows


def summarize_sample(rows):
    """Count agreed candidate ridges with at least half of the original bank eligible."""
    candidates = [row for row in rows if row["morphology"] == RIDGE]
    return {w: (sum(row[f"retained_fraction_{w}m"] >= .5 for row in candidates), len(candidates))
            for w in WIDTHS}
