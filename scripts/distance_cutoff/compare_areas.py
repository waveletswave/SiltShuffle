"""Compare the fixed C platform to the same DEM-sampled population inside and outside C."""
import argparse
import csv
from pathlib import Path

import numpy as np
import rasterio
from rasterio.windows import Window, from_bounds


STEPS = [(3, 4), (4, 5)]


def sums(delta, valid):
    """One row per step: source pixel count, sum of changes, count with change > 1 m."""
    n = np.count_nonzero(valid)
    return np.array([[n, np.sum(values, where=valid, dtype="float64"),
                      np.count_nonzero((values > 1) & valid)] for values in delta])


def compare_areas(out):
    """Write eight matched summaries and return them with overlap errors in metres."""
    out = Path(out)
    total = np.zeros((2, 3))
    full_c = np.zeros_like(total)
    observed_c = np.zeros_like(total)
    max_error = np.zeros(3)
    south_margin = np.inf
    with rasterio.open(out / "regional_distances.tif") as region, rasterio.open(
            out / "Test_C_distances_3m_4m_5m.tif") as center:
        if region.crs != center.crs or region.res != center.res or region.res != (.5, .5):
            raise ValueError("C and regional rasters must share a CRS and native 0.5 m cells")
        location = from_bounds(*center.bounds, transform=region.transform)
        alignment = np.array([location.col_off, location.row_off, location.width, location.height])
        if not np.allclose(alignment, np.round(alignment), atol=1e-6, rtol=0):
            raise ValueError("The C and regional raster grids have different cell centers")
        x0, y0, width, height = np.rint(alignment).astype(int)
        if not (width == center.width and height == center.height and x0 >= 0 and y0 >= 0
                and x0 + width <= region.width and y0 + height <= region.height):
            raise ValueError("Test C falls outside the regional grid")
        for y in range(0, region.height, 256):
            win = Window(0, y, region.width, min(256, region.height - y))
            fields = region.read(window=win)
            valid = fields[0] != region.nodata
            total += sums(fields[3:], valid)
            # A southern source cannot be closer than the north-south separation.
            northings = region.transform.f + region.transform.e * (
                np.arange(int(win.height)) + y + .5)
            margin = northings[:, None] - 3683800.0 - fields[:3].max(axis=0)
            south_margin = min(south_margin, np.min(margin, where=valid, initial=np.inf))
        for y in range(0, height, 128):
            h = min(128, height - y)
            c = center.read(window=Window(0, y, width, h))
            r = region.read(window=Window(x0, y0 + y, width, h))
            land = c[0] != center.nodata
            observed = r[0] != region.nodata
            if np.any(observed & ~land):
                raise ValueError("Region contains observed platform cells outside the original C platform")
            if np.any(observed):
                errors = np.max(np.abs(c[:3, observed] - r[:3, observed]), axis=1)
                max_error = np.maximum(max_error, errors)
            full_c += sums(c[3:], land)
            observed_c += sums(r[3:], observed)
        if np.max(max_error) > .25 + 1e-4:
            raise ValueError(f"Regional and C distances disagree on shared cells (m): {max_error}")
        cell_ha = region.res[0] * region.res[1] / 10_000
    if south_margin <= 0:
        raise ValueError(f"Cannot exclude southern sources by separation: margin {south_margin:.3f} m")
    print(f"Minimum separation from South minus nearest-bank distance: {south_margin:.3f} m", flush=True)
    rows = []
    for domain, metrics in [("C_original", full_c), ("C_DEM", observed_c),
                            ("north_DEM_outside_C", total - observed_c), ("north_DEM", total)]:
        for (lo, hi), (n, distance_sum, above_one) in zip(STEPS, metrics, strict=True):
            if n == 0:
                raise ValueError(f"No reporting pixels in {domain}")
            rows.append(dict(domain=domain, from_m=lo, to_m=hi, platform_cells=int(n),
                             platform_ha=n * cell_ha, mean_delta_m=distance_sum / n,
                             pct_increase_gt_1m=100 * above_one / n))
    with (out / "area_comparison.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
    print("Maximum C-regional disagreement on shared pixels at 3, 4, 5 m (m):",
          ", ".join(f"{e:.6g}" for e in max_error), flush=True)
    return rows, max_error


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True)
    compare_areas(parser.parse_args().out)
