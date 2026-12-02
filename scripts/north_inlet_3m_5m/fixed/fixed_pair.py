"""Fixed C-domain comparison of the 3 m and 5 m candidate source-bank scenarios."""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import shutil
import subprocess
import tempfile
import rasterio
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.patches import Patch
import numpy as np
from rasterio.features import rasterize
from rasterio.transform import from_origin
from scipy import ndimage
from scipy.spatial import cKDTree
import shapely
from shapely.geometry import box, Polygon
from shapely.strtree import STRtree

WIDTHS = (0, 3, 5)
H = 0.5
CX, CY = 669181.8, 3686655.5
HALF = 800.0
HALO = 450.0
MATCH = 0.5
SEGMENT = 0.25
LAMBDA, QSTAR = 3.0, 0.1
F_GEOM = "results/01_geometry_review/derived_geometry.gpkg"
F_STAGE = "results/03_width_vs_order_20261120/stage03_network_definition.gpkg"


def read_one(path, layer):
    # Decode the standard GeoPackage binary header; keep SQLite input read-only.
    with sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True) as db:
        row = db.execute(
            "SELECT column_name, srs_id FROM gpkg_geometry_columns WHERE table_name=?", (layer,)
        ).fetchone()
        if row != ("geom", 32617):
            raise ValueError(f"Unexpected geometry column or CRS: {row}")
        blobs = db.execute(f'SELECT geom FROM "{layer}"').fetchall()
    if len(blobs) != 1:
        raise ValueError(f"{layer} must contain a single union feature.")
    blob = blobs[0][0]
    env_size = (0, 4, 6, 6, 8)[(blob[3] >> 1) & 7]
    return shapely.from_wkb(blob[8 + 8 * env_size :])


def outer_edges(geom):
    # Filling original polygon shells before union suppresses ring shores
    # and islands inside enclosed water bodies. Edge extraction precedes clipping.
    solids = shapely.union_all([Polygon(part.exterior) for part in shapely.get_parts(geom)])
    return shapely.union_all([part.exterior for part in shapely.get_parts(solids)])


def segments(lines, *, step=None):
    if step:
        lines = shapely.segmentize(lines, step)
    lines = shapely.get_parts(lines)
    coords, index = shapely.get_coordinates(lines, return_index=True)
    keep = index[:-1] == index[1:]
    seg = np.stack((coords[:-1][keep], coords[1:][keep]), axis=1)
    length2 = ((seg[:, 1] - seg[:, 0]) ** 2).sum(1)
    return seg[length2 > 0]


def shape_path(repo, cache):
    sys.path.insert(0, str(repo / "SiltShuffle_stage03"))
    import width_pruning as wp

    original = read_one(repo / F_GEOM, "full_union")
    cleaned = wp.clean_footprint(original)
    stage = read_one(repo / F_STAGE, "pruned_platform_w5m")
    cache.mkdir(parents=True, exist_ok=True)
    outputs = {0: cleaned.platform}
    fingerprint = hashlib.sha256()
    for src in [repo / F_GEOM, repo / "SiltShuffle_stage03/width_pruning.py"]:
        with src.open("rb") as f:
            for chunk in iter(lambda: f.read(2**20), b""):
                fingerprint.update(chunk)
    for w in WIDTHS[1:]:
        cache_key = fingerprint.copy()
        cache_key.update(
            repr((w, "fill_factor=3", shapely.__version__, shapely.geos_version)).encode()
        )
        target = cache / f"w{w}.wkb"
        sig = cache / f"w{w}.sha256"
        if target.is_file() and sig.is_file() and sig.read_text() == cache_key.hexdigest():
            result = shapely.from_wkb(target.read_bytes())
        else:
            print(f"Pruning complete footprint at {w} m ...", flush=True)
            result = wp.width_prune(cleaned, w, fill_factor=3.0).platform
            target.write_bytes(shapely.to_wkb(result))
            sig.write_text(cache_key.hexdigest())
        outputs[w] = result
    return original, outputs, stage


def ascii_csv(path, records):
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=records[0].keys())
        w.writeheader()
        w.writerows(records)


def check_search_halo(max_dist):
    # Any omitted external source lies at least HALO from any reporting point.
    if max_dist >= HALO:
        raise ValueError(f"Nearest-source search requires more than {HALO} m halo.")


def bank_distances(land, transform, midpoints):
    """Pixel-centre to nearest retained fragment midpoint (error <= SEGMENT/2 m)."""
    tree = cKDTree(midpoints)
    d = np.full(land.shape, np.nan, dtype=np.float32)
    for start in range(0, land.shape[0], 40):
        rows, cols = np.nonzero(land[start : start + 40])
        if not rows.size:
            continue
        rows += start
        px = transform.c + H * (cols + 0.5)
        py = transform.f - H * (rows + 0.5)
        d[rows, cols] = tree.query(np.column_stack((px, py)), workers=2)[0]
    return d


def bank_hits(midpts, pruned_lines, clip):
    clipped = pruned_lines.intersection(clip)
    edge = STRtree(shapely.linestrings(segments(clipped)))
    hits = np.zeros(len(midpts), dtype=bool)
    for i in range(0, len(midpts), 50000):
        jj = edge.query(shapely.points(midpts[i : i + 50000]), predicate="dwithin", distance=MATCH)
        hits[i + np.unique(jj[0])] = True
    return hits


def shell_surface(geom):
    shells = shapely.union_all([Polygon(g.exterior) for g in shapely.get_parts(geom)])
    return [Polygon(g.exterior) for g in shapely.get_parts(shells)]


def draw_polygons(parts, grid, bounds):
    shapes = [(part, 1) for part in parts if part.intersects(bounds)]
    return rasterize(
        shapes, out_shape=grid["shape"], transform=grid["transform"], dtype="uint8"
    ).astype(bool)


def merged_paths(seg, role3, role5):
    """Join consecutive fragments only when the coordinates and both roles match."""
    follows = (seg[1:, 0, :] == seg[:-1, 1, :]).all(axis=1)
    same = (role3[1:] == role3[:-1]) & (role5[1:] == role5[:-1])
    starts = np.concatenate(([0], np.flatnonzero(~(follows & same)) + 1))
    stops = np.append(starts[1:], len(seg))
    for start, stop in zip(starts, stops):
        coords = np.vstack([seg[start:stop, 0, :], seg[stop - 1, 1, :]])
        yield shapely.LineString(coords), bool(role3[start]), bool(role5[start])


def export_lines(outfile, paths):
    exe = shutil.which("ogr2ogr")
    if exe is None:
        raise RuntimeError("GDAL ogr2ogr is required for GeoPackage export")
    # Stream records to a temporary GeoJSONSeq; no axis reprojection is performed.
    with tempfile.TemporaryDirectory() as scratch:
        seq = Path(scratch) / "banks.geojsonl"
        with seq.open("w") as stream:
            for geom, s3, s5 in paths:
                feature = dict(
                    type="Feature",
                    geometry=geom.__geo_interface__,
                    properties={
                        "source_3m": int(s3),
                        "source_5m": int(s5),
                        "length_m": geom.length,
                    },
                )
                stream.write(json.dumps(feature, separators=(",", ":")) + "\n")
        tmp = Path(scratch) / "bank_roles.gpkg"
        subprocess.run(
            [
                exe,
                "-f",
                "GPKG",
                "-a_srs",
                "EPSG:32617",
                "-nln",
                "original_bank_roles",
                str(tmp),
                "GeoJSONSeq:" + str(seq),
            ],
            check=True,
        )
        shutil.copyfile(tmp, outfile)


def render(out, extent, delta, classes, data, transition):
    fig, axes = plt.subplots(1, 3, figsize=(13.0, 5.7))
    fig.subplots_adjust(left=0.035, right=0.987, bottom=0.24, top=0.79, wspace=0.042)
    fig.text(
        0.035,
        0.92,
        "Sediment access under the 3 m and 5 m width rules",
        fontsize=22,
        weight="bold",
        color="#193440",
    )
    fig.text(
        0.035,
        0.858,
        "North Inlet · Test area C  |  199.00 ha of original platform on the same 0.5 m grid",
        fontsize=12,
        color="#334c57",
    )
    cols = ["#dbe5e9", "#f7f3ec", "#b9a8d5", "#503677"]
    cmap = plt.get_cmap("YlOrRd").copy()
    cmap.set_bad(cols[0])
    div = axes[0].imshow(
        delta[::2, ::2], extent=extent, cmap=cmap, vmin=0, vmax=50, interpolation="nearest"
    )
    axes[0].set_title("Additional distance at 5 m", weight="bold", fontsize=13, pad=7)
    axes[0].text(
        0.02,
        0.025,
        f"Mean increase  {transition['mean_distance_delta_m']:.1f} m",
        transform=axes[0].transAxes,
        color="#233640",
        fontsize=10,
        bbox=dict(fc="white", ec="none", alpha=0.90, pad=3),
    )
    for ax, w, row in zip(axes[1:], (3, 5), data):
        ax.imshow(
            classes[w][::2, ::2],
            extent=extent,
            interpolation="nearest",
            cmap=ListedColormap(cols),
            vmin=0,
            vmax=3,
        )
        ax.set_title(f"Low supply under the {w} m rule", weight="bold", fontsize=13, pad=7)
        ax.text(
            0.02,
            0.025,
            f"Largest patch  {row['largest_patch_ha']:.1f} ha",
            transform=ax.transAxes,
            color="#233640",
            fontsize=10,
            bbox=dict(fc="white", ec="none", alpha=0.9, pad=3),
        )
    for ax in axes:
        ax.set_xticks([])
        ax.set_yticks([])
        for spine in ax.spines.values():
            spine.set_visible(False)
    a = axes[2]
    left, right, bot, top = extent
    a.plot([right - 312, right - 62], [bot + 76, bot + 76], c="#253944", lw=2)
    a.text(
        right - 187,
        bot + 103,
        "250 m",
        ha="center",
        fontsize=8,
        color="#21333b",
        bbox=dict(fc="white", ec="none", pad=0.7, alpha=0.86),
    )
    cb = fig.colorbar(
        div, cax=fig.add_axes([0.04, 0.162, 0.258, 0.019]), orientation="horizontal", extend="max"
    )
    cb.set_ticks([0, 10, 20, 30, 40, 50])
    cb.set_label("Distance to candidate source bank, 5 m minus 3 m (m)", fontsize=9)
    legend = [
        Patch(fc=c, label=s)
        for c, s in zip(
            cols, ["Off platform", "Higher supply", "Low supply", "Largest low-supply patch"]
        )
    ]
    fig.legend(
        handles=legend,
        loc="lower center",
        bbox_to_anchor=(0.677, 0.12),
        ncol=4,
        frameon=False,
        fontsize=9,
        columnspacing=1.1,
        handlelength=1.35,
    )
    fig.text(
        0.035,
        0.035,
        "Low supply is the relative index S(d)³ < 0.1. Patches use eight-neighbour connectivity within C. North is up.",
        fontsize=9,
        color="#475964",
    )
    fig.savefig(out / "C_3m_5m_fixed_platform.png", dpi=240, facecolor="white")
    plt.close(fig)


def run(repo, out, cache):
    sys.path.insert(0, str(repo / "SiltShuffle_stage02"))
    from supply_closure import patch_metrics, threshold_exceedance

    out.mkdir(parents=True, exist_ok=True)
    original, geoms, saved = shape_path(repo, cache)
    if not shapely.equals_exact(saved, geoms[5], 0, normalize=True):
        raise ValueError("Rebuilt w5 disagrees with the requested saved layer")
    left = math.ceil((CX - HALF - H / 2) / H) * H
    top = math.ceil((CY + HALF - H / 2) / H) * H
    n = int(2 * HALF / H)
    bounds = box(left, top - n * H, left + n * H, top)
    grid = dict(shape=(n, n), transform=from_origin(left, top, H, H))
    ext = (left, left + n * H, top - n * H, top)
    search = box(left - HALO, top - n * H - HALO, left + n * H + HALO, top + HALO)
    assert search.bounds[1] >= 3683800
    land = draw_polygons(shapely.get_parts(original), grid, bounds)
    universe = draw_polygons(shell_surface(geoms[0]), grid, bounds)
    count = int(land.sum())
    exterior = outer_edges(geoms[0]).intersection(search)
    segs = segments(exterior, step=SEGMENT)
    mid = segs.mean(axis=1)
    lens = np.linalg.norm(np.diff(segs, axis=1)[:, 0], axis=1)
    inc = (
        (mid[:, 0] >= left)
        & (mid[:, 0] < left + n * H)
        & (mid[:, 1] >= top - n * H)
        & (mid[:, 1] < top)
    )
    hits = {w: bank_hits(mid, outer_edges(geoms[w]), search.buffer(1)) for w in (3, 5)}
    paths = list(merged_paths(segs, hits[3], hits[5]))
    if not np.isclose(sum(line.length for line, _, _ in paths), lens.sum(), rtol=1e-10):
        raise ValueError("Line merge changed total original-bank length")
    export_lines(out / "C_original_bank_roles.gpkg", paths)
    # Role taxonomy is geometric: assign reservoir forcing / tracer routing in the solver.
    # 1 original platform, 2 exterior-connected gap, 3 filled gap, 4 enclosed remnant, 5 original hole.
    rows = []
    role_counts = []
    low = {}
    display = {}
    field = {}
    save = dict(
        driver="GTiff",
        width=n,
        height=n,
        count=7,
        dtype="uint8",
        crs="EPSG:32617",
        transform=grid["transform"],
        compress="deflate",
        tiled=True,
        blockxsize=256,
        blockysize=256,
    )
    with rasterio.open(out / "C_exchange_roles_3m_5m.tif", "w", **save) as dst:
        dst.write(land.astype("uint8"), 1)
        dst.set_band_description(1, "original_platform")
        dst.update_tags(
            pixel_size_m="0.5",
            role_codes="1 original platform; 2 exterior-connected original gap; 3 filled original gap; 4 enclosed retained original gap; 5 original hole/unknown",
            bank_mask="Candidate retained original vector fragment touched by cell; split by platform or exterior-connected gap side. Source geometry supplied separately.",
            source_halo_m=str(HALO),
            permeability="unassigned",
            units="geometry flags",
        )
        for j, w in enumerate((3, 5)):
            poly = draw_polygons(shapely.get_parts(geoms[w]), grid, bounds)
            solid = draw_polygons(shell_surface(geoms[w]), grid, bounds)
            role = np.full(land.shape, 2, dtype="uint8")
            role[solid & ~poly] = 4
            role[poly] = 3
            role[universe] = 5
            role[land] = 1
            dst.write(role, 2 + j)
            dst.set_band_description(2 + j, f"geometry_role_w{w}m")
            selected = [g for g, a, b in paths if (a if w == 3 else b) and g.intersects(bounds)]
            touched = rasterize(
                [(g, 1) for g in selected],
                out_shape=grid["shape"],
                transform=grid["transform"],
                all_touched=True,
                dtype="uint8",
            ).astype(bool)
            dst.write((touched & land).astype("uint8"), 4 + j)
            dst.set_band_description(4 + j, f"original_platform_cell_touched_by_source_w{w}m")
            dst.write((touched & (role == 2)).astype("uint8"), 6 + j)
            dst.set_band_description(6 + j, f"exterior_gap_cell_touched_by_source_w{w}m")
            role_counts.append(
                dict(
                    width_m=w,
                    original_platform_cells=int((role == 1).sum()),
                    exterior_gap_cells=int((role == 2).sum()),
                    geometrically_filled_gap_cells=int((role == 3).sum()),
                    enclosed_retained_gap_cells=int((role == 4).sum()),
                    original_hole_or_unknown_cells=int((role == 5).sum()),
                    touched_land_cells=int((touched & land).sum()),
                    touched_exterior_gap_cells=int((touched & (role == 2)).sum()),
                )
            )
            print(f"Computing vector-bank distances at {w} m", flush=True)
            d = bank_distances(land, grid["transform"], mid[hits[w]])
            v = d[land]
            check_search_halo(v.max())
            rank = math.floor(count * (1.0 - threshold_exceedance(QSTAR, LAMBDA)))
            dstar = np.partition(v, rank)[rank]
            mask = land & (d >= dstar)
            labels, patch = patch_metrics(mask, H, 8)
            totals = np.bincount(labels.ravel())
            totals[0] = 0
            largest = labels == totals.argmax()
            r, c = np.nonzero(largest)
            field[w] = d
            low[w] = mask
            display[w] = np.where(~land, 0, np.where(largest, 3, np.where(mask, 2, 1))).astype(
                "uint8"
            )
            rows.append(
                dict(
                    width_m=w,
                    platform_cells=count,
                    platform_ha=count * H**2 / 1e4,
                    source_bank_km=lens[hits[w] & inc].sum() / 1000,
                    distance_mean_m=v.mean(dtype="float64"),
                    distance_median_m=np.median(v),
                    distance_p90_m=np.quantile(v, 0.9),
                    distance_max_m=v.max(),
                    low_distance_cutoff_m=dstar,
                    low_percent=100 * mask.sum() / count,
                    patch_count_ge_100m2=patch["n_patches_ge_100m2"],
                    largest_patch_ha=patch["largest_patch_m2"] / 10000,
                    largest_centroid_e_m=left + (c.mean() + 0.5) * H,
                    largest_centroid_n_m=top - (r.mean() + 0.5) * H,
                )
            )
    delta = field[5] - field[3]
    changes = dict(
        from_m=3,
        to_m=5,
        mean_distance_delta_m=delta[land].mean(dtype="float64"),
        pct_distance_increase_gt_1m=100 * (delta[land] > 1).mean(),
        pct_distance_decrease_gt_1m=100 * (delta[land] < -1).mean(),
        distance_delta_max_m=np.max(delta[land]),
        source_length_lost_km=lens[inc & hits[3] & ~hits[5]].sum() / 1000,
        gained_low_ha=(low[5] & ~low[3]).sum() * H**2 / 10000,
        lost_low_ha=(low[3] & ~low[5]).sum() * H**2 / 10000,
        common_low_ha=(low[3] & low[5]).sum() * H**2 / 10000,
        low_jaccard=(low[3] & low[5]).sum() / (low[3] | low[5]).sum(),
        largest_centroid_separation_m=math.hypot(
            rows[1]["largest_centroid_e_m"] - rows[0]["largest_centroid_e_m"],
            rows[1]["largest_centroid_n_m"] - rows[0]["largest_centroid_n_m"],
        ),
    )
    ascii_csv(out / "fixed_pair_metrics.csv", rows)
    ascii_csv(out / "fixed_pair_transitions.csv", [changes])
    ascii_csv(out / "exchange_role_counts.csv", role_counts)
    render(out, ext, delta, display, rows, changes)
    # Dense distance surfaces and low-patch membership are fully reproducible, and
    # can be exported for quantitative GIS comparisons without recomputing distances.
    aligned = dict(save, count=3, dtype="float32", nodata=-9999, predictor=3)
    with rasterio.open(out / "C_distances_3m_5m.tif", "w", **aligned) as dst:
        for j, (band, title) in enumerate(
            [
                (field[3], "distance_to_source_w3m_m"),
                (field[5], "distance_to_source_w5m_m"),
                (delta, "distance_w5m_minus_w3m_m"),
            ],
            start=1,
        ):
            dst.write(np.where(land, band, -9999).astype("float32"), j)
            dst.set_band_description(j, title)
    with rasterio.open(out / "C_low_patches_3m_5m.tif", "w", **dict(save, count=2)) as dst:
        dst.update_tags(
            classes="0 off platform; 1 higher supply; 2 low supply; 3 largest low-supply patch inside C."
        )
        for j, w in enumerate((3, 5), start=1):
            dst.write(display[w], j)
            dst.set_band_description(j, f"fixed_C_supply_class_w{w}m")
    for row in rows:
        print(row, flush=True)
    print(changes, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--repo", required=True, type=Path)
    p.add_argument("--out", default=Path.cwd(), type=Path)
    p.add_argument("--cache", type=Path)
    a = p.parse_args()
    run(a.repo.resolve(), a.out.resolve(), a.cache or a.out / ".width_cache")
