"""Stage 04, step 1: analysis domain and non-source banks (North Inlet, AGU 2026).

Rules approved by Brad Murray on 1 Dec 2026 and written as code instead of
hand-drawn QGIS polygons:

Domain (complete islands)
  The islands of the 5 m network (platform bounded by channels >= 5 m) that
  are at least half covered by the main block of lidar DEM coverage, minus
  those east of the eastern main channel (Brad: DEM coverage there is
  limited; "east" = inside the units bounded by channels >= 30 m that contain
  EAST_SEEDS). Every 3 m island lies inside one 5 m island, so both widths use
  the same complete islands and the same cells, and no domain edge cuts an
  island. The straight DEM-block edge is kept only as a reference layer.

Non-source banks (never direct supply banks)
  road_bridge  The NW elevated ridge mapped as a gap in the marsh polygons
               (the > 10 ha water body that becomes enclosed at w = 4 m), plus
               straight digitized edges (single segments >= 25 m) within
               600 m of it that run along elevated ground (DEM p90 >= 0.8 m).
  upland       Banks on the marsh outer envelope (all gaps < 300 m closed)
               whose outer side is land: mean elevation of off-platform cells
               4-14 m away >= 0.6 m. The elevations of those cells are
               bimodal (water -0.6..0.2 m, land 0.8..1.6 m). Where the DEM
               does not reach, the label of the nearest DEM-checked outer
               bank is used (basis 'inferred'; checked on the map).

Outer-envelope banks whose outer side is water (< 0.6 m) stay supply banks.
q itself does not use the DEM; the DEM only sets the domain and bank roles.

Usage (repo root):
  python SiltShuffle_stage04/make_boundaries.py \
      --geometry results/01_geometry_review/derived_geometry.gpkg \
      --dem data/interim/SC_DEM_2022_2m_mean.tif --out results/04_boundaries
  Add --dem-raw data/raw/SC_DEM_2022_0_5m_TB.tif to (re)build the 2 m DEM.
"""
from __future__ import annotations

import argparse
import json
import os
import sys
import time
from pathlib import Path

for _k in ('PROJ_LIB', 'PROJ_DATA'):        # a Homebrew PROJ breaks the rasterio/fiona wheels
    if 'homebrew' in os.environ.get(_k, ''):
        os.environ.pop(_k)

import numpy as np
import shapely
from scipy import ndimage as ndi

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'SiltShuffle_stage03'))
import width_pruning as wp  # noqa: E402

EPSG = 32617
STEP_M = 0.25                       # bank piece length (as in the 24 Nov distance work)
EAST_SEEDS = [(669940.0, 3686069.0), (670121.0, 3687104.0)]
EAST_UNIT_WIDTH_M = 30.0
ENVELOPE_GAP_M = 300.0
LAND_MIN_M = 0.6
ROAD_P90_MIN_M = 0.8
ROAD_SEGMENT_MIN_M = 25.0
ROAD_SEARCH_M = 600.0
FEATURE_MIN_AREA_M2 = 1e5
MARGIN_M = 1000.0                 # banks this close to the domain get roles; > max cell-bank distance
ISLAND_WIDTH_M = 5.0
ISLAND_MIN_DEM_SHARE = 0.5
PROPAGATE_MAX_M = 2000.0


# ----------------------------------------------------------------------------- DEM
def build_dem_2m(raw, out, k=4):
    """Block-average the 0.5 m DEM to 2 m (nodata -> NaN)."""
    import warnings
    import rasterio
    from rasterio.transform import from_origin
    from rasterio.windows import Window
    with rasterio.open(raw) as src:
        H, W = (src.height // k) * k, (src.width // k) * k
        arr = np.full((H // k, W // k), np.nan, dtype='float32')
        for r0 in range(0, H, 2000):
            n = min(2000, H - r0)
            a = src.read(1, window=Window(0, r0, W, n)).astype('float32')
            a[~np.isfinite(a) | (a < -1e30)] = np.nan
            if src.nodata is not None and abs(src.nodata) < 1e30:
                a[a == src.nodata] = np.nan
            with warnings.catch_warnings():
                warnings.simplefilter('ignore', RuntimeWarning)
                arr[r0 // k:(r0 + n) // k] = np.nanmean(a.reshape(n // k, k, W // k, k), axis=(1, 3))
        prof = dict(driver='GTiff', width=arr.shape[1], height=arr.shape[0], count=1, dtype='float32',
                    crs=src.crs, transform=from_origin(src.bounds.left, src.bounds.top, 0.5 * k, 0.5 * k),
                    nodata=np.nan, compress='deflate', predictor=3, tiled=True)
    Path(out).parent.mkdir(parents=True, exist_ok=True)
    with rasterio.open(out, 'w', **prof) as dst:
        dst.write(arr, 1)


def read_dem(path):
    import rasterio
    with rasterio.open(path) as s:
        return s.read(1), s.transform


def dem_main_block(z, T):
    """Largest connected block of DEM coverage, small gaps closed and holes filled."""
    from rasterio.features import shapes
    valid = ndi.binary_fill_holes(ndi.binary_closing(np.isfinite(z), iterations=3))
    parts = [shapely.geometry.shape(g) for g, v in shapes(valid.astype('uint8'), mask=valid, transform=T) if v]
    return max(parts, key=lambda p: p.area), parts


def to_pixels(T, x, y, shape):
    c, r = (~T) * (x, y)
    c = np.floor(c).astype(int)
    r = np.floor(r).astype(int)
    ok = (r >= 0) & (r < shape[0]) & (c >= 0) & (c < shape[1])
    return r, c, ok


# ----------------------------------------------------------------------------- banks
def ring_midpoints(rings, step=STEP_M):
    """Midpoints of pieces no longer than `step` along every ring, in ring order."""
    out = []
    for ring in rings:
        xy = np.asarray(ring.coords)[:, :2]
        p0, p1 = xy[:-1], xy[1:]
        L = np.hypot(*(p1 - p0).T)
        keep = L > 0
        p0, p1, L = p0[keep], p1[keep], L[keep]
        n = np.ceil(L / step).astype(int)
        e = np.repeat(np.arange(len(n)), n)
        j = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        f = (j + 0.5) / n[e]
        out.append(p0[e] + (p1[e] - p0[e]) * f[:, None])
    return np.concatenate(out)


def outer_envelope(platform, mid, gap=ENVELOPE_GAP_M, h=4.0, near=8.0):
    """True for bank points on the marsh outer envelope (all gaps < `gap` closed)."""
    from rasterio.features import rasterize
    from rasterio.transform import from_origin
    b = platform.bounds
    pad = gap
    W = int(np.ceil((b[2] - b[0] + 2 * pad) / h))
    H = int(np.ceil((b[3] - b[1] + 2 * pad) / h))
    T = from_origin(b[0] - pad, b[3] + pad, h, h)
    plat = rasterize([(platform, 1)], out_shape=(H, W), transform=T, fill=0, dtype='uint8').astype(bool)
    r = gap / 2
    dil = ndi.distance_transform_edt(~plat, sampling=h) <= r
    closed = (ndi.distance_transform_edt(dil, sampling=h) > r) | plat
    env = ndi.binary_fill_holes(closed)
    d_out = ndi.distance_transform_edt(env, sampling=h)
    rr, cc, ok = to_pixels(T, mid[:, 0], mid[:, 1], (H, W))
    res = np.zeros(len(mid), bool)
    res[ok] = d_out[rr[ok], cc[ok]] <= near
    return res


def outside_elevation(z, T, platform, mid, inner=4.0, outer=14.0, half=8):
    """Mean elevation of off-platform cells `inner`-`outer` m from the platform edge, near each point."""
    from rasterio.features import rasterize
    plat = rasterize([(platform, 1)], out_shape=z.shape, transform=T, fill=0, dtype='uint8').astype(bool)
    fin = np.isfinite(z)
    d = ndi.distance_transform_edt(~plat, sampling=abs(T.a))
    m = (~plat) & fin & (d >= inner) & (d <= outer)
    num = ndi.uniform_filter(np.where(m, np.where(fin, z, 0.0), 0.0), size=2 * half + 1, mode='constant')
    den = ndi.uniform_filter(m.astype(float), size=2 * half + 1, mode='constant')
    with np.errstate(invalid='ignore', divide='ignore'):
        mean = np.where(den > 0.02, num / den, np.nan)
    rr, cc, ok = to_pixels(T, mid[:, 0], mid[:, 1], z.shape)
    zout = np.full(len(mid), np.nan)
    zout[ok] = mean[rr[ok], cc[ok]]
    return zout


def road_corridor(fp, z, T):
    """NW elevated ridge (enclosed at w = 4 m) plus straight digitized edges along elevated ground."""
    pn4 = wp.width_prune(fp, 4.0, fill_factor=3.0)
    feats = [g for g in pn4.trapped_kept if g.area > FEATURE_MIN_AREA_M2]
    if len(feats) != 1:
        raise RuntimeError(f'expected one enclosed body > 10 ha at w = 4 m, found {len(feats)}')
    feat = feats[0]
    zone = feat.buffer(ROAD_SEARCH_M)
    segs = []
    for p in wp.polygon_parts(fp.platform):
        if not p.intersects(zone):
            continue
        for ring in [p.exterior, *p.interiors]:
            xy = np.asarray(ring.coords)[:, :2]
            L = np.hypot(*(xy[1:] - xy[:-1]).T)
            for i in np.flatnonzero(L >= ROAD_SEGMENT_MIN_M):
                s = shapely.LineString([xy[i], xy[i + 1]])
                if zone.contains(s.centroid):
                    segs.append(s)
    kept, rejected = [], []
    for s in segs:
        pts = np.array([s.interpolate(t, normalized=True).coords[0] for t in np.linspace(0, 1, 25)])
        vals = []
        for dx in (-4, -2, 0, 2, 4):
            for dy in (-4, -2, 0, 2, 4):
                rr, cc, ok = to_pixels(T, pts[:, 0] + dx, pts[:, 1] + dy, z.shape)
                vals.append(z[rr[ok], cc[ok]])
        v = np.concatenate(vals)
        v = v[np.isfinite(v)]
        (kept if v.size and np.percentile(v, 90) >= ROAD_P90_MIN_M else rejected).append(s)
    corridor = shapely.union_all([feat.buffer(3.0)] + [s.buffer(4.0) for s in kept])
    return feat, corridor, kept, rejected


# ----------------------------------------------------------------------------- output
def write_layer(path, layer, geoms, props, schema_props):
    import fiona
    from fiona.crs import CRS
    schema = {'geometry': 'MultiPolygon', 'properties': schema_props}
    with fiona.open(path, 'w', driver='GPKG', layer=layer, crs=CRS.from_epsg(EPSG), schema=schema) as dst:
        for g, p in zip(geoms, props):
            mp = wp.as_multipolygon(wp.polygon_parts(g))
            dst.write({'geometry': shapely.geometry.mapping(mp), 'properties': p})


def points_to_strip(pts, width=1.5):
    if len(pts) == 0:
        return shapely.geometry.Polygon()
    return shapely.union_all(shapely.buffer(shapely.points(pts), width, quad_segs=2))


def complete_island_domain(fp, block, east):
    pn = wp.width_prune(fp, ISLAND_WIDTH_M, fill_factor=3.0)
    keep = []
    for isl in wp.polygon_parts(pn.platform):
        if isl.area < 1.0:
            continue
        share = isl.intersection(block).area / isl.area
        is_east = isl.intersection(east).area / isl.area > 0.5
        if share >= ISLAND_MIN_DEM_SHARE and not is_east:
            keep.append(isl)
    return shapely.union_all(keep), len(keep)


def label_outer(mid, outer, zout):
    """Land/water for outer-envelope banks: DEM where it reaches, else nearest DEM-checked bank."""
    from scipy.spatial import cKDTree
    land = outer & (zout >= LAND_MIN_M)
    water = outer & (zout < LAND_MIN_M)
    basis = np.full(len(mid), '', dtype='<U8')
    basis[land | water] = 'dem'
    todo = np.flatnonzero(outer & np.isnan(zout))
    ref = np.flatnonzero(land | water)
    if todo.size and ref.size:
        d, j = cKDTree(mid[ref]).query(mid[todo], distance_upper_bound=PROPAGATE_MAX_M)
        ok = np.isfinite(d)
        src = ref[j[ok]]
        land[todo[ok]] = land[src]
        water[todo[ok]] = water[src]
        basis[todo[ok]] = 'inferred'
        rest = todo[~ok]
    else:
        rest = todo
    land[rest] = True
    basis[rest] = 'default'
    return land, water, basis


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--geometry', required=True)
    ap.add_argument('--layer', default='full_union')
    ap.add_argument('--dem', required=True, help='2 m DEM (built with --dem-raw if missing)')
    ap.add_argument('--dem-raw', default=None)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    t0 = time.time()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)
    if a.dem_raw and not Path(a.dem).exists():
        build_dem_2m(a.dem_raw, a.dem)

    union, _ = wp.load_recovered_footprint(a.geometry, a.layer)
    fp = wp.clean_footprint(union)
    z, T = read_dem(a.dem)
    block, blocks = dem_main_block(z, T)

    pn30 = wp.width_prune(fp, EAST_UNIT_WIDTH_M, fill_factor=3.0)
    east_units = [u for u in wp.polygon_parts(pn30.platform) if any(u.contains(shapely.Point(s)) for s in EAST_SEEDS)]
    if len(east_units) != len(EAST_SEEDS):
        raise RuntimeError('each east seed must fall in one 30 m unit')
    east = shapely.union_all(east_units)
    block_domain = shapely.union_all([p for p in wp.polygon_parts(block.difference(east)) if p.area > 1e4])
    domain, n_islands = complete_island_domain(fp, block, east)

    mid = ring_midpoints([p.exterior for p in wp.polygon_parts(fp.platform)])
    near_domain = shapely.contains_xy(domain.buffer(MARGIN_M), mid[:, 0], mid[:, 1])
    outer = outer_envelope(fp.platform, mid) & near_domain
    zout = outside_elevation(z, T, fp.platform, mid)
    land, water_outer, basis = label_outer(mid, outer, zout)

    feat, corridor, road_kept, road_rej = road_corridor(fp, z, T)
    road = shapely.contains_xy(corridor, mid[:, 0], mid[:, 1]) & near_domain & ~outer
    upland = land

    gpkg = out / 'boundaries.gpkg'
    if gpkg.exists():
        gpkg.unlink()
    km = lambda m: round(float(m.sum()) * STEP_M / 1e3, 2)
    write_layer(gpkg, 'analysis_domain', [domain],
                [{'name': 'complete_5m_islands_dem_share_ge_0.5_west_of_main_channel',
                  'area_ha': round(domain.area / 1e4, 2), 'n_islands': n_islands}],
                {'name': 'str', 'area_ha': 'float', 'n_islands': 'int'})
    write_layer(gpkg, 'dem_block_reference', [block_domain],
                [{'name': 'main_dem_block_minus_east_units', 'area_ha': round(block_domain.area / 1e4, 2)}],
                {'name': 'str', 'area_ha': 'float'})
    ns = [('road_bridge', corridor, road), ('upland_dem', None, upland & (basis == 'dem')),
          ('upland_inferred', None, upland & (basis != 'dem'))]
    write_layer(gpkg, 'non_source', [g if g is not None else points_to_strip(mid[m]) for _, g, m in ns],
                [{'reason': r, 'bank_km': km(m)} for r, _, m in ns], {'reason': 'str', 'bank_km': 'float'})
    wk = [('dem', water_outer & (basis == 'dem')), ('inferred', water_outer & (basis != 'dem'))]
    write_layer(gpkg, 'outer_edge_water_kept_as_source', [points_to_strip(mid[m]) for _, m in wk],
                [{'basis': b, 'bank_km': km(m)} for b, m in wk], {'basis': 'str', 'bank_km': 'float'})
    np.savez_compressed(out / 'bank_roles.npz', mid=mid, outer=outer, zout=zout, upland=upland, road=road,
                        water_outer=water_outer, basis=basis, near_domain=near_domain)

    plat = fp.platform
    plat_dom = plat.intersection(domain)
    summary = {
        'geometry': str(a.geometry), 'dem': str(a.dem), 'epsg': EPSG,
        'dem_blocks_ha': sorted([round(p.area / 1e4, 1) for p in blocks], reverse=True),
        'east_seeds': EAST_SEEDS, 'east_units_ha': [round(u.area / 1e4, 1) for u in east_units],
        'domain_rule': f'complete {ISLAND_WIDTH_M:g} m islands with DEM share >= {ISLAND_MIN_DEM_SHARE}',
        'domain_islands': n_islands, 'domain_ha': round(domain.area / 1e4, 1),
        'platform_in_domain_ha': round(plat_dom.area / 1e4, 1),
        'platform_in_domain_outside_dem_ha': round(plat_dom.difference(block).area / 1e4, 1),
        'dem_block_reference_platform_ha': round(plat.intersection(block_domain).area / 1e4, 1),
        'dem_block_platform_not_in_domain_ha': round(plat.intersection(block_domain).difference(domain).area / 1e4, 1),
        'nw_feature_ha': round(feat.area / 1e4, 2),
        'nw_feature_centroid': [round(feat.centroid.x), round(feat.centroid.y)],
        'road_segments_kept': len(road_kept), 'road_segments_rejected': len(road_rej),
        'banks_near_domain_km': km(near_domain), 'outer_envelope_km': km(outer),
        'non_source_road_bridge_km': km(road),
        'non_source_upland_dem_km': km(upland & (basis == 'dem')),
        'non_source_upland_inferred_km': km(upland & (basis == 'inferred')),
        'non_source_upland_default_km': km(upland & (basis == 'default')),
        'outer_edge_water_kept_dem_km': km(water_outer & (basis == 'dem')),
        'outer_edge_water_kept_inferred_km': km(water_outer & (basis == 'inferred')),
        'thresholds': {'land_min_m': LAND_MIN_M, 'road_p90_min_m': ROAD_P90_MIN_M,
                       'envelope_gap_m': ENVELOPE_GAP_M, 'east_unit_width_m': EAST_UNIT_WIDTH_M,
                       'island_width_m': ISLAND_WIDTH_M, 'island_min_dem_share': ISLAND_MIN_DEM_SHARE,
                       'propagate_max_m': PROPAGATE_MAX_M},
        'runtime_s': round(time.time() - t0, 1),
    }
    (out / 'boundaries_summary.json').write_text(json.dumps(summary, indent=2))
    print(json.dumps(summary, indent=2))


if __name__ == '__main__':
    main()
