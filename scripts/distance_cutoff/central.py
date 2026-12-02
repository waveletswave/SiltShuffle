"""Reproduce the original Test C platform distances and evaluate the 4 m cutoff."""
import argparse
import csv
import json
import math
import sys
from pathlib import Path

import numpy as np
import rasterio
from rasterio.transform import from_origin
import shapely
from shapely.geometry import box


NODATA = -9999.0
BASELINE = "C_distances_3m_5m.tif"
NAME = "Test_C_distances_3m_4m_5m.tif"


def write_table(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def baseline_path(repo, explicit):
    """Use an explicitly supplied old TIFF or the latest successfully verified run."""
    if explicit is not None:
        return Path(explicit).resolve(strict=True)
    matches = []
    for proof in (repo / "results/north_inlet_3m_5m").glob("run_*/PASS.txt"):
        path = proof.parent / "fixed" / BASELINE
        if path.is_file() and "PASS — 3 m / 5 m reproduction verified." in proof.read_text():
            matches.append(path)
    return max(matches, key=lambda path: path.parent.parent.name) if matches else None


def verify_c_raster(tif, legacy, refs, signature):
    # These archived unrounded signatures cover all D3/D5 cells, including off-platform pixels.
    with rasterio.open(tif) as new:
        for j, k in [(1, 0), (3, 1)]:
            if signature(new.read(j)) != refs["rasters"][BASELINE]["bands"][k]:
                raise ValueError(f"C distance band {j} differs from the accepted 3/5 m reference")
        if legacy is not None:
            with rasterio.open(legacy) as old:
                if (new.transform != old.transform or new.shape != old.shape or new.crs != old.crs
                        or new.nodata != old.nodata):
                    raise ValueError(f"Test C grid differs from {legacy}")
                for _, win in old.block_windows(1):
                    for j, k in ((1,1),(3,2)):
                        if not np.array_equal(new.read(j, window=win), old.read(k, window=win)):
                            raise ValueError(f"Test C distance differs from {legacy}, old band {k}")


def run_c(repo, out, original, scenarios, *, reference=None):
    """Return (GeoTIFF path, three width summaries, two paired-change summaries)."""
    repo, out = Path(repo).resolve(), Path(out)
    prior = repo / "scripts/north_inlet_3m_5m"
    sys.path[:0] = [str(prior), str(prior / "fixed"), str(repo / "SiltShuffle_stage03")]
    import fixed_pair as fixed
    from verify_run import band_signature
    from width_pruning import clean_footprint

    out.mkdir(parents=True, exist_ok=True)
    refs = json.loads((prior / "reference/spatial_signatures.json").read_text())
    h = fixed.H
    left = math.ceil((fixed.CX - fixed.HALF - h/2) / h) * h
    top = math.ceil((fixed.CY + fixed.HALF - h/2) / h) * h
    n = int(2 * fixed.HALF / h)
    transform = from_origin(left, top, h, h)
    bounds = box(left, top-n*h, left+n*h, top)
    search = box(left-fixed.HALO, top-n*h-fixed.HALO, left+n*h+fixed.HALO, top+fixed.HALO)
    land = fixed.draw_polygons(shapely.get_parts(original), dict(shape=(n,n),transform=transform), bounds)
    if band_signature(land.astype("uint8")) != refs["rasters"]["C_exchange_roles_3m_5m.tif"]["bands"][0]:
        raise ValueError("Original C platform mask differs from the accepted legacy run")
    count = int(land.sum())
    base = dict(platform_cells=count, platform_ha=count*h*h/1e4)
    original_edges = fixed.outer_edges(clean_footprint(original).platform)
    seg = fixed.segments(original_edges.intersection(search), step=fixed.SEGMENT)
    mid = seg.mean(axis=1)
    lengths = np.linalg.norm(seg[:, 1] - seg[:, 0], axis=1)
    inside = ((mid[:,0] >= left) & (mid[:,0] < left+n*h)
              & (mid[:,1] >= top-n*h) & (mid[:,1] < top))

    tmp = out / (NAME + ".partial")
    fields, scenario_rows, change_rows = {}, [], []
    with rasterio.open(tmp, "w", driver="GTiff", height=n, width=n, count=5,
                       crs="EPSG:32617", transform=transform, nodata=NODATA, dtype="float32",
                       tiled=True, blockxsize=256, blockysize=256, compress="deflate", predictor=3) as dest:
        dest.update_tags(domain="Original Test C platform, all original cells regardless of DEM",
                         source="Original bank fragment centers eligible under each exterior-connected width rule",
                         source_halo_m=str(fixed.HALO), max_fragment_length_m=str(fixed.SEGMENT),
                         bank_match_m=str(fixed.MATCH), distance_unit="metres")
        for j, w in enumerate((3,4,5), 1):
            print(f"Test C: distance to {w} m source banks", flush=True)
            eligible = fixed.bank_hits(mid, fixed.outer_edges(scenarios[w]), search.buffer(1))
            d = fixed.bank_distances(land, transform, mid[eligible])
            values = d[land]
            fixed.check_search_halo(float(values.max()))
            fields[w] = d
            dest.write(np.where(land,d,NODATA), j)
            dest.set_band_description(j, f"distance_to_source_w{w}m_m")
            scenario_rows.append(dict(
                width_m=w, **base, source_bank_km=float(lengths[inside & eligible].sum()/1000),
                distance_mean_m=float(values.mean(dtype="float64")), distance_median_m=float(np.median(values)),
                distance_p90_m=float(np.quantile(values,.9)), distance_max_m=float(values.max())))
        for j, (lo, hi) in enumerate(((3,4),(4,5)), 4):
            delta = fields[hi] - fields[lo]
            values = delta[land]
            dest.write(np.where(land,delta,NODATA), j)
            dest.set_band_description(j, f"distance_w{hi}m_minus_w{lo}m_m")
            change_rows.append(dict(
                from_m=lo, to_m=hi, **base, mean_distance_delta_m=float(values.mean(dtype="float64")),
                pct_distance_increase_gt_1m=float(100*np.mean(values > 1)),
                pct_distance_decrease_gt_1m=float(100*np.mean(values < -1)),
                distance_delta_max_m=float(values.max())))
    verify_c_raster(tmp, baseline_path(repo, reference), refs, band_signature)
    final = out / NAME
    tmp.replace(final)
    write_table(out / "test_C_distances.csv", scenario_rows)
    write_table(out / "test_C_changes.csv", change_rows)
    return final, scenario_rows, change_rows


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", type=Path, required=True)
    p.add_argument("--out", type=Path, required=True)
    p.add_argument("--reference", type=Path, help="Optional original, verified C 3/5 m distance GeoTIFF")
    args = p.parse_args()
    sys.path.insert(0, str(args.repo.resolve() / "scripts/regional_cutoff"))
    from bank_roles import prepare_network
    original, scenarios = prepare_network(args.repo.resolve())
    out, widths, changes = run_c(args.repo, args.out, original, scenarios, reference=args.reference)
    print(out, widths, changes, sep="\n")
