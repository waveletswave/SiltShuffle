#!/usr/bin/env python3
"""Stage 02 pilot: S(d), q = S^Lambda and low-supply patches on one platform,
with equal-area parallel-channel controls.

Authoritative input (on the machine that holds the source data):
    python SiltShuffle_stage02/supply_pilot.py --source marshAreaDigitization

Stand-in input (geometry recovered from the Stage 01 PDF, see tools/):
    python SiltShuffle_stage02/supply_pilot.py --geometry recovered_geometry.gpkg --layer pilot_fid69

Distances follow the Stage 01 definition exactly (Euclidean distance from
strictly interior cell centres to every mapped boundary segment). Treating the
whole mapped boundary as a sediment source is defensible for this candidate
only because it is a standalone mapped component; boundary roles are still
unverified against imagery.
"""
from __future__ import annotations

import argparse
import csv
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import json
import math
from pathlib import Path
import platform
import sys
import time

import numpy as np
import shapely
from shapely.geometry import shape
import fiona
import rasterio
from rasterio.transform import from_origin
from pyproj import CRS

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from supply_closure import (exceedance_grid, exceedance_curve, low_supply_metrics,  # noqa: E402
                            threshold_exceedance, supply_index, patch_labels)
from geometry_grid import (sample_polygon_distances, parallel_layout,  # noqa: E402
                           parallel_strip_grid, strip_exceedance, disk_exceedance,
                           strip_threshold_distance)
from flowpath_variant import bank_stations, flowpath_exceedance  # noqa: E402

VERSION = '0.1.0'
NODATA = -9999.0


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def write_csv(path, rows):
    keys = []
    for r in rows:
        keys.extend(k for k in r if k not in keys)
    with open(path, 'w', newline='', encoding='utf-8') as f:
        w = csv.DictWriter(f, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)


def check_crs(crs_like, label):
    c = CRS.from_user_input(crs_like)
    if c.to_epsg() != 32617:
        raise ValueError(f'{label}: expected EPSG:32617, got {c.to_string()}')


def load_pilot(args):
    if args.source:
        src = args.source.expanduser().resolve()
        shp = src / 'marshAreaPolygon.shp'
        before = {p.name: sha256(p) for p in sorted(src.iterdir()) if p.is_file()}
        with fiona.open(shp) as ds:
            check_crs(ds.crs_wkt or ds.crs, shp.name)
            feats = {int(f.id): shape(f.geometry) for f in ds if f.geometry is not None}
        poly = feats[args.pilot_fid]
        info = {'mode': 'source_shapefile', 'path': f'{src.name}/marshAreaPolygon.shp',
                'source_fid_zero_based': args.pilot_fid, 'source_sha256': before}
        return poly, info, src
    with fiona.open(args.geometry, layer=args.layer) as ds:
        check_crs(ds.crs_wkt or ds.crs, args.geometry.name)
        feats = [shape(f.geometry) for f in ds]
    if len(feats) != 1:
        raise ValueError('Geometry layer must contain exactly one polygon.')
    info = {'mode': 'recovered_geometry', 'path': f'{args.geometry.name}:{args.layer}',
            'sha256': sha256(args.geometry),
            'note': 'Geometry recovered from Stage 01 geometry_versions.pdf; '
                    're-run with --source for authoritative numbers.'}
    return feats[0], info, None


def write_grid(path, grid, values, description, dtype='float32', nodata=NODATA):
    h = grid['resolution_m']
    arr = np.where(np.isfinite(values), values, nodata).astype(dtype) if dtype.startswith('float') \
        else values.astype(dtype)
    with rasterio.open(path, 'w', driver='GTiff', width=grid['width'], height=grid['height'], count=1,
                       dtype=dtype, crs='EPSG:32617', transform=from_origin(grid['left'], grid['top'], h, h),
                       nodata=nodata, compress='deflate', tiled=True, blockxsize=256, blockysize=256) as dst:
        dst.write(arr, 1)
        dst.set_band_description(1, description)
        dst.update_tags(model='S(d)=A(distance>d)/A_platform; q=S^Lambda',
                        caveat='Model index under stated assumptions; boundary roles unverified; not deposition')


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    g = p.add_mutually_exclusive_group(required=True)
    g.add_argument('--source', type=Path, help='marshAreaDigitization directory (read-only, checksummed)')
    g.add_argument('--geometry', type=Path, help='GeoPackage holding one pilot polygon')
    p.add_argument('--layer', default='pilot_fid69')
    p.add_argument('--pilot-fid', type=int, default=69)
    p.add_argument('--stage01-metrics', type=Path, default=Path('reports/stage01_geometry/pilot_grid_metrics.csv'))
    p.add_argument('--resolutions', nargs='+', type=float, default=[0.5, 1, 2, 5])
    p.add_argument('--lambdas', nargs='+', type=float, default=[1, 2, 3, 5])
    p.add_argument('--q-stars', nargs='+', type=float, default=[0.05, 0.10, 0.20])
    p.add_argument('--baseline-lambda', type=float, default=3.0)
    p.add_argument('--baseline-q-star', type=float, default=0.10)
    p.add_argument('--tolerances', nargs='+', type=float, default=[0, 0.25, 0.5, 1, 2, 5],
                   help='Douglas-Peucker tolerances (m) for the bank-length scale table')
    p.add_argument('--offsets', nargs='+', type=float, default=[-1, -0.5, 0.5, 1],
                   help='Boundary offsets (m) for mapping-precision sensitivity')
    p.add_argument('--station-length', type=float, default=5.0)
    p.add_argument('--out', type=Path)
    p.add_argument('--no-plots', action='store_true')
    p.add_argument('--slide-figures', action='store_true',
                   help='Also write large-type PNGs without titles or captions to <out>/slide_figures')
    a = p.parse_args()
    out = a.out or Path('results') / ('02_supply_' + datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ'))
    if out.exists():
        p.error('Output directory already exists; nothing is overwritten.')
    if a.baseline_lambda not in a.lambdas or a.baseline_q_star not in a.q_stars:
        p.error('Baseline Lambda and q* must be among the scenario values.')
    t0 = time.monotonic()
    poly, input_info, src = load_pilot(a)
    if poly.geom_type != 'Polygon' or not poly.is_valid:
        raise ValueError('Pilot must be a valid Polygon.')
    out.mkdir(parents=True)
    h0 = min(a.resolutions)
    lam0, q0 = a.baseline_lambda, a.baseline_q_star
    area, perim = poly.area, poly.length
    print(f'Pilot area {area:,.3f} m2, perimeter {perim:,.3f} m', flush=True)

    # ---------------------------------------------------------------- grids
    grids = {}
    for h in a.resolutions:
        print(f'Sampling exact boundary distances at {h:g} m', flush=True)
        grids[h] = sample_polygon_distances(poly, h, with_nearest=(h == h0))

    crosscheck = []
    if a.stage01_metrics and a.stage01_metrics.exists():
        ref = {float(r['resolution_m']): r for r in csv.DictReader(a.stage01_metrics.open())}
        for h, gr in grids.items():
            if h in ref:
                d = gr['distance'][gr['valid']]
                crosscheck.append({'resolution_m': h, 'valid_cells': int(d.size),
                                   'stage01_valid_cells': int(ref[h]['valid_cells']),
                                   'valid_cells_equal': int(d.size) == int(ref[h]['valid_cells']),
                                   'mean_m': float(d.mean()), 'stage01_mean_m': float(ref[h]['mean_m']),
                                   'mean_abs_difference_m': abs(float(d.mean()) - float(ref[h]['mean_m'])),
                                   'max_m': float(d.max()), 'stage01_max_sampled_m': float(ref[h]['max_sampled_m'])})
        write_csv(out / 'stage01_crosscheck.csv', crosscheck)

    # ------------------------------------------------- pilot closure metrics
    rows = []
    s_grids = {}
    for h, gr in grids.items():
        s_grids[h] = exceedance_grid(gr['distance'], gr['valid'])
        for lam in a.lambdas:
            for qs in a.q_stars:
                for conn in (4, 8):
                    row, *_ = low_supply_metrics(gr['distance'], gr['valid'], h, lam, qs, conn, s=s_grids[h])
                    rows.append({'case': 'pilot', 'closure': 'platform', **row})

    # ------------------------------------- bank-length scale and matched W
    scale_rows = []
    for tol in a.tolerances:
        simp = poly if tol == 0 else shapely.simplify(poly, tol, preserve_topology=True)
        P = simp.length
        scale_rows.append({'tolerance_m': tol, 'perimeter_m': P, 'simplified_area_m2': simp.area,
                           'vertex_count': int(shapely.get_num_coordinates(simp)),
                           'equivalent_density_per_m': P / (2 * area),
                           'equivalent_strip_width_m': 2 * area / P})
    write_csv(out / 'channel_density_scale.csv', scale_rows)
    w_by_tol = {r['tolerance_m']: r['equivalent_strip_width_m'] for r in scale_rows}
    d0 = grids[h0]['distance'][grids[h0]['valid']]
    controls = [('parallel_bank_raw', w_by_tol[0], 'W = 2A/P, mapped perimeter (primary)')]
    for tol in (1, 5):
        if tol in w_by_tol:
            controls.append((f'parallel_bank_tol{tol:g}m', w_by_tol[tol],
                             f'W = 2A/P, perimeter after {tol:g} m Douglas-Peucker simplification'))
    controls.append(('parallel_mean_distance', 4 * float(d0.mean()), 'W = 4 x mean pilot distance (same mean distance)'))
    control_rows = []
    control_grids = {}
    for name, W, rule in controls:
        n_strips, length = parallel_layout(area, W)
        control_rows.append({'case': name, 'rule': rule, 'strip_width_m': W, 'n_strips': n_strips,
                             'strip_length_m': length, 'area_m2': n_strips * W * length,
                             'analytic_d_star_m_baseline': strip_threshold_distance(W, threshold_exceedance(q0, lam0)),
                             'analytic_d_max_m': W / 2})
        for h in a.resolutions:
            cg = parallel_strip_grid(W, n_strips, length, h)
            control_grids[(name, h)] = cg
            s_c = exceedance_grid(cg['distance'], cg['valid'])
            for lam in a.lambdas:
                for qs in a.q_stars:
                    for conn in (4, 8):
                        row, *_ = low_supply_metrics(cg['distance'], cg['valid'], h, lam, qs, conn, s=s_c)
                        rows.append({'case': name, 'closure': 'platform', 'strip_width_m': W,
                                     'n_strips': n_strips, 'strip_length_m': length, **row})
    write_csv(out / 'parallel_controls.csv', control_rows)

    # ------------------------------------ boundary-offset (mapping) sensitivity
    offset_rows = []
    for off in a.offsets:
        moved = poly.buffer(off, join_style='mitre', mitre_limit=5.0)
        rec = {'offset_m': off, 'geometry_type': moved.geom_type, 'area_m2': moved.area,
               'perimeter_m': moved.length}
        if moved.geom_type == 'MultiPolygon':
            parts = sorted(moved.geoms, key=lambda g: g.area, reverse=True)
            rec['parts'] = len(parts); rec['largest_part_area_fraction'] = parts[0].area / moved.area
            moved = parts[0]
        else:
            rec['parts'] = 1; rec['largest_part_area_fraction'] = 1.0
        rec['holes'] = len(moved.interiors)
        og = sample_polygon_distances(moved, h0)
        for conn in (4, 8):
            row, *_ = low_supply_metrics(og['distance'], og['valid'], h0, lam0, q0, conn)
            offset_rows.append({**rec, **row})
    write_csv(out / 'boundary_offset_sensitivity.csv', offset_rows)

    # ----------------------------------------- exploratory flow-path closure
    g0 = grids[h0]
    stations = bank_stations(poly, g0['segments'], a.station_length)
    s_flow, tube_info = flowpath_exceedance(g0['distance'], g0['valid'], g0['nearest_segment'], stations)
    for lam in a.lambdas:
        for qs in a.q_stars:
            for conn in (4, 8):
                row, *_ = low_supply_metrics(g0['distance'], g0['valid'], h0, lam, qs, conn, s=s_flow)
                rows.append({'case': 'pilot', 'closure': f'flowpath_station{a.station_length:g}m',
                             **tube_info, **row})
    write_csv(out / 'supply_metrics.csv', rows)

    # ------------------------------------------------------ exceedance curves
    dmax_all = max(float(np.nanmax(gr['distance'])) for gr in grids.values())
    d_grid = np.round(np.arange(0, math.ceil(dmax_all) + 1.0, 0.25), 6)
    curves = {'distance_m': d_grid}
    for h, gr in grids.items():
        curves[f'pilot_S_{h:g}m'] = exceedance_curve(gr['distance'][gr['valid']], d_grid)
    for name, W, _ in controls:
        curves[f'{name}_S_analytic'] = strip_exceedance(d_grid, W)
    radius = math.sqrt(area / math.pi)
    curves['equal_area_disk_S_analytic'] = disk_exceedance(d_grid, radius)
    with open(out / 'exceedance_curves.csv', 'w', newline='') as f:
        w = csv.writer(f)
        w.writerow(list(curves))
        for i in range(d_grid.size):
            w.writerow([f'{curves[k][i]:.10g}' for k in curves])

    # --------------------------------------------------------------- rasters
    q_base = supply_index(s_grids[h0], lam0)
    _, _, low0, _ = low_supply_metrics(g0['distance'], g0['valid'], h0, lam0, q0, 8, s=s_grids[h0])
    labels0, _ = patch_labels(low0, 8)
    labels0 = np.where(g0['valid'], labels0, -1)          # -1 outside the platform
    tag = f'lambda{lam0:g}_q{q0:g}_{h0:g}m'
    write_grid(out / f'pilot_S_{h0:g}m.tif', g0, s_grids[h0], 'S = A(distance > d) / A_platform')
    write_grid(out / f'pilot_q_lambda{lam0:g}_{h0:g}m.tif', g0, q_base, f'q = S^{lam0:g}')
    write_grid(out / f'pilot_lowsupply_patches8_{tag}.tif', g0, labels0, 'Low-supply patch id (8-connected); 0 = platform not low; -1 = outside platform',
               dtype='int32', nodata=-1)
    write_grid(out / f'pilot_S_flowpath_{h0:g}m.tif', g0, s_flow, 'Exploratory flow-path S (bank stations)')

    # -------------------------------------------------------------- headline
    def pick(case, closure='platform', h=h0, lam=lam0, qs=q0, conn=8):
        for r in rows:
            if (r['case'], r['closure'], r['resolution_m'], r['lambda'], r['q_star'], r['connectivity']) == \
                    (case, closure, h, lam, qs, conn):
                return r
        raise KeyError(case)
    headline = {'baseline': {'resolution_m': h0, 'lambda': lam0, 'q_star': q0, 'connectivity': 8},
                'pilot': {'area_m2': area, 'perimeter_m': perim, 'equal_area_disk_radius_m': radius},
                'pilot_metrics': pick('pilot'), 'flowpath_metrics': pick('pilot', f'flowpath_station{a.station_length:g}m'),
                'controls': {c[0]: pick(c[0]) for c in controls},
                'lambda_sensitivity': {f'{lam:g}': {'pilot_d_star_m': pick('pilot', lam=lam)['d_star_m'],
                                                    'control_d_star_m': pick('parallel_bank_raw', lam=lam)['d_star_m'],
                                                    'pilot_depth_max_m': pick('pilot', lam=lam)['depth_max_m']}
                                       for lam in a.lambdas}}
    (out / 'headline_metrics.json').write_text(json.dumps(headline, indent=2) + '\n')

    if not a.no_plots:
        from plot_supply import make_figures
        make_figures(out, poly, grids, s_grids, s_flow, control_grids, controls, rows, scale_rows, curves,
                     h0, lam0, q0, a.lambdas)
        if a.slide_figures:
            make_figures(out / 'slide_figures', poly, grids, s_grids, s_flow, control_grids, controls, rows,
                         scale_rows, curves, h0, lam0, q0, a.lambdas, slide=True)

    if src is not None:
        after = {q.name: sha256(q) for q in sorted(src.iterdir()) if q.is_file()}
        if after != input_info['source_sha256']:
            raise RuntimeError('Source checksums changed during analysis.')
    provenance = {
        'version': VERSION, 'created_utc': datetime.now(timezone.utc).isoformat(),
        'elapsed_seconds': time.monotonic() - t0, 'input': input_info,
        'pilot': {'area_m2': area, 'perimeter_m': perim, 'bounds': list(poly.bounds), 'holes': len(poly.interiors),
                  'vertex_count': int(shapely.get_num_coordinates(poly))},
        'config': {'resolutions_m': a.resolutions, 'lambdas': a.lambdas, 'q_stars': a.q_stars,
                   'baseline_lambda': lam0, 'baseline_q_star': q0, 'tolerances_m': a.tolerances,
                   'offsets_m': a.offsets, 'flowpath_station_length_m': a.station_length,
                   'exceedance': 'strict: S_i = #(d > d_i) / N over sampled platform cells',
                   'low_supply': 'q < q* (strict)', 'connectivity': [4, 8]},
        'stage01_crosscheck': crosscheck,
        'script_sha256': {f.name: sha256(f) for f in sorted(HERE.glob('*.py'))},
        'stage01_dependency_sha256': {'distance_pilot.py': sha256(HERE.parent / 'SiltShuffle_stage01' / 'distance_pilot.py')},
        'environment': {'python': sys.version, 'platform': platform.platform(), 'GEOS': shapely.geos_version_string,
                        'packages': {n: importlib.metadata.version(n) for n in
                                     ['numpy', 'scipy', 'shapely', 'fiona', 'rasterio', 'pyproj', 'matplotlib']}},
        'limits': ['Whole mapped boundary of the candidate treated as sediment source; roles unverified against imagery.',
                   'q is a normalized concentration index under the closure assumptions; not deposition or accretion.',
                   'Parallel controls are equal-area strip layouts; their patch counts depend on the chosen layout.',
                   'Flow-path closure is exploratory and not the planned closure.',
                   'Single 9.7 ha candidate; not representative of NIWB.']}
    (out / 'provenance.json').write_text(json.dumps(provenance, indent=2) + '\n')
    print(f'Finished in {time.monotonic() - t0:.1f} s: {out}', flush=True)


if __name__ == '__main__':
    main()
