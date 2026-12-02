"""Compare the North Inlet 3/5 m results to the accepted reference on their native grid.

Run this file from any directory with --out /path/to/results. Exit 0 on success,
1 on mismatch. Numerical arrays and spatial content are compared independent
of GeoTIFF compression, SQLite row IDs, feature order and output timestamps.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import sqlite3
import sys

import numpy as np
from PIL import Image
import rasterio
from scipy.spatial import cKDTree
import shapely

REF = Path(__file__).resolve().parent / "reference"
TABLES = {
    "focal/central_bank_lengths.csv": ("width_m",),
    "fixed/fixed_pair_metrics.csv": ("width_m",),
    "fixed/fixed_pair_transitions.csv": ("from_m", "to_m"),
    "fixed/exchange_role_counts.csv": ("width_m",),
    "banks/independent_reaches_3m_5m.csv": ("reach",),
    "exchange/straight_platform_check.csv": ("cells", "settling_ratio"),
}
IMAGES = ("focal/C_central_bank_3m_vs_5m.png", "fixed/C_3m_5m_fixed_platform.png")
DIST = "C_distances_3m_5m.tif"
ROLE = "C_exchange_roles_3m_5m.tif"
LOW = "C_low_patches_3m_5m.tif"
PACK = "C_original_bank_roles.gpkg"
D_TOL = 2e-4  # metres, also permits equivalent float32 reductions/writers


def require(ok, message):
    if not ok:
        raise ValueError(message)


def rows_by_key(path, keys):
    with path.open(newline="", encoding="utf-8-sig") as stream:
        reader = csv.DictReader(stream)
        require(
            reader.fieldnames and len(set(reader.fieldnames)) == len(reader.fieldnames),
            f"{path.name}: invalid/duplicate column name",
        )
        rows = {}
        for row in reader:

            def normalize(k):
                value = row[k]
                return value if k == "reach" else float(value)

            key = tuple(normalize(k) for k in keys)
            require(key not in rows, f"{path.name}: duplicate key {key}")
            rows[key] = row
    return set(reader.fieldnames), rows


def verify_tables(out):
    for rel, keys in TABLES.items():
        filename = Path(rel).name
        columns, expected = rows_by_key(REF / filename, keys)
        actual_columns, actual = rows_by_key(out / rel, keys)
        require(
            columns == actual_columns and actual.keys() == expected.keys(),
            f"{rel}: unexpected columns, missing rows, or unexpected keys",
        )
        for key, row in expected.items():
            for name, base in row.items():
                found = actual[key][name]
                label = f"{rel} {key} {name}: {found} (expected {base})"
                try:
                    target = float(base)
                except ValueError:
                    require(found == base, label)
                    continue
                if name in keys:
                    tol = 0.0
                elif rel.startswith("focal/"):
                    tol = 0.005
                elif rel.startswith("exchange/"):
                    tol = 1e-12
                elif name.endswith("_cells") or name in (
                    "complete_DEM_profiles",
                    "positive_profiles",
                    "patch_count_ge_100m2",
                ):
                    tol = 0.0
                elif name.endswith("_m"):
                    tol = D_TOL
                else:
                    tol = 1e-7
                require(math.isclose(float(found), target, abs_tol=tol, rel_tol=0.0), label)
    print(
        "PASS  6 tables: focal arcs, 25 reaches, 2 fixed-platform scenarios, paired changes, role counts and 12 analytical cases"
    )


def geometry_wkb(blob):
    require(blob[:2] == b"GP" and len(blob) > 8, "Invalid GeoPackage geometry header")
    byteorder = "little" if blob[3] & 1 else "big"
    require(
        int.from_bytes(blob[4:8], byteorder, signed=True) == 32617, "Wrong GeoPackage feature CRS"
    )
    size = (0, 4, 6, 6, 8)[(blob[3] >> 1) & 7]
    return blob[8 + size * 8 :]


def banks(path):
    ends, role_bits = [], []
    with sqlite3.connect(path.resolve().as_uri() + "?mode=ro", uri=True) as conn:
        require(
            conn.execute("PRAGMA quick_check").fetchone() == ("ok",),
            "GeoPackage failed SQLite integrity check",
        )
        info = conn.execute(
            "SELECT column_name,geometry_type_name,srs_id FROM gpkg_geometry_columns WHERE table_name='original_bank_roles'"
        ).fetchone()
        require(info == ("geom", "LINESTRING", 32617), f"Unexpected bank layer metadata: {info}")
        rows = conn.execute("SELECT geom,source_3m,source_5m,length_m FROM original_bank_roles")
        for blob, s3, s5, length_m in rows:
            g = shapely.from_wkb(geometry_wkb(blob))
            require(
                g.geom_type == "LineString"
                and not g.is_empty
                and g.is_valid
                and (s3, s5) in {(0, 0), (1, 0), (1, 1)}
                and abs(length_m - g.length) < 1e-6,
                "Invalid original bank geometry, source roles or stored length",
            )
            xy = shapely.get_coordinates(g)
            line = np.concatenate((xy[:-1], xy[1:]), axis=1)
            ends.append(line)
            role_bits.append(np.full(len(line), s3 + 2 * s5, dtype="uint8"))
    return np.concatenate(ends), np.concatenate(role_bits)


def bank_signature(endpoints, roles):
    # Canonical directed-independent original fragments, mm-quantized only for the
    # signature. The retained original endpoints are used unrounded for distances.
    xy = np.rint(endpoints * 1000).astype("int64")
    a, b = xy[:, :2], xy[:, 2:]
    swap = (a[:, 0] > b[:, 0]) | ((a[:, 0] == b[:, 0]) & (a[:, 1] > b[:, 1]))
    canonical = np.column_stack((np.where(swap[:, None], b, a), np.where(swap[:, None], a, b), roles))
    order = np.lexsort(canonical[:, ::-1].T)
    return hashlib.sha256(canonical[order].astype("<i8", copy=False).tobytes()).hexdigest()


def band_signature(values):
    canonical = values.astype(values.dtype.newbyteorder("<"), copy=False)
    return hashlib.sha256(canonical.tobytes(order="C")).hexdigest()


def check_distances_from_lines(land, transform, mid, roles, actual, width):
    # Float payloads may differ by a few ULPs between numerical environments.
    # If the accepted bytes differ, independently check every platform centre.
    eligible = (roles & (1 if width == 3 else 2)) != 0
    tree = cKDTree(mid[eligible])
    for r0 in range(0, land.shape[0], 64):
        r, c = np.nonzero(land[r0 : r0 + 64])
        if not r.size:
            continue
        r += r0
        query = np.column_stack(
            (transform.c + (c + 0.5) * transform.a, transform.f + (r + 0.5) * transform.e)
        )
        exact = tree.query(query, workers=2)[0]
        err = np.max(np.abs(actual[r, c] - exact))
        require(
            err <= D_TOL,
            f"w{width} distances differ from verified original bank midpoints by {err:g} m",
        )


def verify_spatial(folder, refs):
    end, roles = banks(folder / PACK)
    require(
        bank_signature(end, roles) == refs["bank_fragments_mm_sha256"],
        "Original bank coordinate or source-role signature differs from the accepted geometry",
    )
    mid = 0.5 * (end[:, :2] + end[:, 2:])
    print("PASS  GeoPackage: original shoreline fragment geometry, source roles and lengths")
    datasets = {}
    for filename in (ROLE, LOW, DIST):
        ref = refs["rasters"][filename]
        with rasterio.open(folder / filename) as ds:
            trans = ds.transform
            require(
                ds.crs is not None
                and ds.crs.to_epsg() == 32617
                and ds.shape == (3200, 3200)
                and np.allclose(
                    tuple(trans)[:6], (0.5, 0, 668382, 0, -0.5, 3687455.5), atol=1e-9, rtol=0
                ),
                f"{filename}: unexpected CRS or pixel grid",
            )
            require(
                ds.count == len(ref["bands"])
                and list(ds.descriptions) == ref["descriptions"]
                and all(t == ref["dtype"] for t in ds.dtypes)
                and ds.nodata == ref["nodata"],
                f"{filename}: unexpected band count, role, dtype or NoData",
            )
            datasets[filename] = ds.read()
            for j, array in enumerate(datasets[filename]):
                valid = ds.read_masks(j + 1) > 0
                expected_valid = datasets[ROLE][0] > 0 if filename == DIST else None
                require(
                    (
                        np.array_equal(valid, expected_valid)
                        if expected_valid is not None
                        else np.all(valid)
                    ),
                    f"{filename} band {j+1}: unexpected GDAL validity mask",
                )
                signature = band_signature(array)
                if signature == ref["bands"][j]:
                    continue
                if filename != DIST:
                    raise ValueError(
                        f"{filename} band {j+1}: categorical pixel data differ from reference"
                    )
                if j < 2:
                    check_distances_from_lines(
                        datasets[ROLE][0].astype(bool), trans, mid, roles, array, (3, 5)[j]
                    )
                # The delta band is checked numerically over the entire grid below.
    geo, low, d = datasets[ROLE], datasets[LOW], datasets[DIST]
    land = geo[0] == 1
    require(land.sum() == 7960147, "Original platform denominator changed")
    require(
        np.all(d[:, ~land] == -9999) and np.all(np.isfinite(d[:, land])),
        "Distances have invalid NoData, NaNs or infinities",
    )
    require(
        np.max(np.abs(d[2, land] - (d[1, land] - d[0, land]))) <= D_TOL,
        "5m-minus-3m distance band fails",
    )
    for j in (0, 1):
        vals = d[j, land]
        require(
            vals.min() >= 0 and vals.max() < 450,
            "Invalid distance range or insufficient source-search halo",
        )
        rank = math.floor(len(vals) * (1 - 0.1 ** (1 / 3)))
        threshold = np.partition(vals, rank)[rank]
        require(
            np.array_equal((low[j] >= 2), land & (d[j] >= threshold)),
            f"w{(3,5)[j]} rank-based low-supply mask differs",
        )
        require(
            np.array_equal(low[j] > 0, land) and np.array_equal(geo[j + 1] == 1, land),
            "Original platform support changed",
        )
        require(
            not np.any((geo[3 + j] > 0) & ~land) and not np.any((geo[5 + j] > 0) & (geo[1 + j] != 2)),
            "Bank-side flag outside its permitted geometry role",
        )
    print(
        "PASS  3 GeoTIFFs: CRS, exact original platform, all role/patch cells, full distance fields and paired difference"
    )


def verify_images(out, refs):
    for rel in IMAGES:
        path = out / rel
        with Image.open(path) as im:
            im.load()
            require(
                im.format == "PNG" and list(im.size) == refs["images"][path.name],
                f"{rel}: PNG format or dimensions changed",
            )
            thumb = np.asarray(
                im.convert("RGB").resize((64, 36), Image.Resampling.LANCZOS), dtype="int16"
            )
        with Image.open(REF / (path.stem + "_thumb.png")) as t:
            delta = np.abs(thumb - np.asarray(t, dtype="int16"))
        require(
            delta.mean() <= 4 and np.quantile(delta, 0.95) <= 14,
            f"{rel}: rendered map content diverged, thumbnail mean/p95 RGB error {delta.mean():.2f}/{np.quantile(delta,.95):.1f}",
        )
    print("PASS  2 PNGs: full decode, expected size and rendered map content")


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--out",
        type=Path,
        required=True,
        help="Result directory containing focal, banks, fixed and exchange",
    )
    args = ap.parse_args()
    try:
        out = args.out.resolve()
        refs = json.loads((REF / "spatial_signatures.json").read_text())
        verify_tables(out)
        verify_spatial(out / "fixed", refs)
        verify_images(out, refs)
    except (
        OSError,
        ValueError,
        KeyError,
        IndexError,
        TypeError,
        csv.Error,
        sqlite3.Error,
        shapely.errors.ShapelyError,
    ) as e:
        print(f"FAIL  {e}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
