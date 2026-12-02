"""Nearest eligible mapped-bank midpoint on each northern platform pixel with observed elevation."""

import argparse
import csv
import math
import os
from pathlib import Path
import sys
import tempfile

import numpy as np
import rasterio
from rasterio.windows import Window
from scipy.spatial import cKDTree
from shapely.geometry import box


WIDTHS = (3, 4, 5)
STEPS = ((3, 4), (4, 5))
NODATA = -9999.0
BANDS = (
    "distance_to_source_w3m_m",
    "distance_to_source_w4m_m",
    "distance_to_source_w5m_m",
    "distance_increase_w4m_minus_w3m_m",
    "distance_increase_w5m_minus_w4m_m",
)


def complete_sources(repo):
    sys.path.insert(0, str(repo / "SiltShuffle_stage03"))
    sys.path.insert(0, str(repo / "scripts/north_inlet_3m_5m/fixed"))
    import fixed_pair as fixed
    from width_pruning import clean_footprint, width_prune

    original = fixed.read_one(repo / fixed.F_GEOM, "full_union")
    base = clean_footprint(original)
    # No DEM or study-area clipping on the source side, including at the southern reporting edge.
    shore = fixed.outer_edges(base.platform)
    fragments = fixed.segments(shore, step=fixed.SEGMENT)
    xy = fragments.mean(axis=1)
    del fragments
    clip = box(*original.bounds).buffer(2)
    mask = {}
    for width in WIDTHS:
        if width == 5:
            scenario = fixed.read_one(repo / fixed.F_STAGE, "pruned_platform_w5m")
        else:
            scenario = width_prune(base, width, fill_factor=3.0).platform
        mask[width] = fixed.bank_hits(xy, fixed.outer_edges(scenario), clip)
    return xy, mask


class ScenarioTrees:
    """Reuse an exact nearest match under a stricter cutoff when that match still qualifies."""

    def __init__(self, xy, mask, workers):
        self.workers = workers
        self.trees = {w: cKDTree(xy[mask[w]], leafsize=16) for w in WIDTHS}
        self.nested = {w: not np.any(mask[w + 1] & ~mask[w]) for w in (3, 4)}
        self.next_role = {w: mask[w + 1][mask[w]] for w in (3, 4)}
        self.next_index = {}
        for w in (3, 4):
            if self.nested[w]:
                # Rank of next-width members in input order, even where a wider cutoff removes all local banks.
                self.next_index[w] = np.cumsum(self.next_role[w], dtype=np.int32) - 1

    def distances(self, xy):
        distance, idx = self.trees[3].query(xy, workers=self.workers)
        result = [distance.astype("float32")]
        for previous, current in STEPS:
            if self.nested[previous]:
                redo = ~self.next_role[previous][idx]
                next_idx = self.next_index[previous][idx]
                next_d = distance.copy()
                if redo.any():
                    next_d[redo], next_idx[redo] = self.trees[current].query(
                        xy[redo], workers=self.workers
                    )
            else:
                next_d, next_idx = self.trees[current].query(xy, workers=self.workers)
            distance, idx = next_d, next_idx
            result.append(distance.astype("float32"))
        return result


def init_stats():
    return dict(
        count=0,
        sums=np.zeros(5),
        minima=np.full(5, np.inf),
        maxima=np.full(5, -np.inf),
        increases=np.zeros(2, dtype=np.int64),
        decreases=np.zeros(2, dtype=np.int64),
    )


def accumulate(stats, bands, idx):
    n = len(bands[0][idx])
    if not n:
        return
    stats["count"] += n
    for i, v in enumerate(bands):
        v = v[idx]
        stats["sums"][i] += v.sum(dtype=np.float64)
        stats["minima"][i] = min(stats["minima"][i], v.min())
        stats["maxima"][i] = max(stats["maxima"][i], v.max())
        if i >= 3:
            stats["increases"][i - 3] += np.count_nonzero(v > 1)
            stats["decreases"][i - 3] += np.count_nonzero(v < -1)


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def run_regional(repo, out, workers=4):
    repo, out = Path(repo).resolve(), Path(out).resolve()
    out.mkdir(exist_ok=True, parents=True)
    print("Preparing full mapped candidate shoreline for regional distance calculations ...", flush=True)
    xy, mask = complete_sources(repo)
    trees = ScenarioTrees(xy, mask, workers)
    print("Bank midpoints by cutoff:", {w: int(mask[w].sum()) for w in WIDTHS}, flush=True)
    del xy, mask
    import fixed_pair as fixed

    h = fixed.H
    left = math.ceil((fixed.CX - fixed.HALF - h / 2) / h) * h
    top = math.ceil((fixed.CY + fixed.HALF - h / 2) / h) * h
    right, bottom = left + 2 * fixed.HALF, top - 2 * fixed.HALF
    stats = {name: init_stats() for name in ("north_DEM", "C_DEM")}
    tif = out / "regional_distances.tif"
    srcfile = repo / "results/regional_levees/north_inlet_platform_relief.tif"
    with tempfile.TemporaryDirectory(prefix=".regional_", dir=out) as td:
        work = Path(td) / tif.name
        with rasterio.Env(GDAL_CACHEMAX=128_000_000), rasterio.open(srcfile) as src:
            if (
                src.crs.to_epsg() != 32617
                or src.res != (0.5, 0.5)
                or float(src.tags()["south_limit_northing"]) != 3683800
                or src.transform.b != 0
                or src.transform.d != 0
                or src.transform.e != -0.5
            ):
                raise ValueError("Expected the northern native 0.5 m relief and elevation GeoTIFF")
            profile = src.profile.copy()
            profile.update(
                dtype="float32",
                count=5,
                nodata=NODATA,
                compress="deflate",
                predictor=3,
                zlevel=3,
                tiled=True,
                blockxsize=256,
                blockysize=256,
                interleave="band",
                BIGTIFF="IF_SAFER",
                sparse_ok=True,
                num_threads="2",
            )
            with rasterio.open(work, "w", **profile) as dst:
                dst.update_tags(
                    distance="Euclidean pixel center to nearest eligible original bank fragment midpoint",
                    fragment_max_m="0.25",
                    match_tolerance_m="0.5",
                    source_extent="Complete original mapped network, before clipping to the reporting grid",
                    report_mask="Observed mapped northern platform; validity of source TIFF band 1",
                    role="Eligible candidate direct supply edge",
                    minimum_northing_report_m="3683800",
                )
                for i, name in enumerate(BANDS, 1):
                    dst.set_band_description(i, name)
                    dst.set_band_unit(i, "m")
                # Align strips with storage blocks; smaller query batches keep tree scratch memory bounded.
                for y in range(0, src.height, 256):
                    height = min(256, src.height - y)
                    win = Window(0, y, src.width, height)
                    original = src.read(1, window=win, masked=True)
                    valid = ~np.ma.getmaskarray(original) & np.isfinite(original.data)
                    rr, cc = np.nonzero(valid)
                    if len(rr):
                        x = src.transform.c + (cc + 0.5) * h
                        ny = src.transform.f - (rr + y + 0.5) * h
                        if ny.min() < 3683800:
                            raise ValueError("Southern pixels entered the northern reporting mask")
                        dist = trees.distances(np.column_stack((x, ny)))
                        bands = [*dist, dist[1] - dist[0], dist[2] - dist[1]]
                        comparable = (x >= left) & (x < right) & (ny >= bottom) & (ny < top)
                        accumulate(stats["north_DEM"], bands, slice(None))
                        accumulate(stats["C_DEM"], bands, comparable)
                        for i, values in enumerate(bands, 1):
                            band = np.full(valid.shape, NODATA, dtype="float32")
                            band[rr, cc] = values
                            dst.write(band, i, window=win)
                    if (y // 256) % 10 == 0:
                        print(f"Regional rows {y+height:,}/{src.height:,}", flush=True)
        os.replace(work, tif)
    levels, changes = [], []
    for domain, s in stats.items():
        n = s["count"]
        for i, w in enumerate(WIDTHS):
            levels.append(
                dict(
                    domain=domain,
                    width_m=w,
                    platform_cells=n,
                    platform_ha=n * h * h / 1e4,
                    mean_distance_m=s["sums"][i] / n,
                    max_distance_m=s["maxima"][i],
                )
            )
        for j, (a, b) in enumerate(STEPS):
            i = j + 3
            changes.append(
                dict(
                    domain=domain,
                    from_m=a,
                    to_m=b,
                    platform_cells=n,
                    platform_ha=n * h * h / 1e4,
                    mean_delta_m=s["sums"][i] / n,
                    pct_increase_gt_1m=100 * s["increases"][j] / n,
                    pct_decrease_gt_1m=100 * s["decreases"][j] / n,
                    min_delta_m=s["minima"][i],
                    max_delta_m=s["maxima"][i],
                )
            )
    write_csv(out / "regional_metrics.csv", levels)
    write_csv(out / "regional_changes.csv", changes)
    return tif


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    run_regional(args.repo, args.out, args.workers)
