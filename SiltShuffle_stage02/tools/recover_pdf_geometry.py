#!/usr/bin/env python3
"""Recover Stage 01 vector geometry from the committed geometry_versions.pdf.

Why this exists
---------------
Stage 02 was prepared in a session that could not read the original
marshAreaDigitization shapefiles. Stage 01's plot_geometry.py drew every
polygon of the repaired unions as a *filled* matplotlib PathPatch. The PDF
backend writes filled paths without simplification or clipping, using six
decimal places in PDF points, so the committed figure retains every vertex.

This tool inverts the plotting transform and rebuilds:
  * the FID 69 pilot polygon (panel c, purple patch),
  * the repaired full-footprint union (panel c background patches),
  * the repaired Small union (panel b retained patches).

The PDF-to-UTM affine map is reconstructed from the axes clip box and the axis
limits that plot_geometry.style() sets, and is independently cross-checked
against the pilot bounds recorded in pilot_selection.json. Results are
validated against Stage 01 tables. Recovered geometry is a stand-in for the
originals; final numbers should be regenerated from the shapefiles with
supply_pilot.py --source marshAreaDigitization.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import re

import numpy as np
import shapely
from shapely.geometry import Polygon, MultiPolygon, mapping
import fiona
import pikepdf

ORIGIN = (665000.0, 3680000.0)   # plot_geometry.py display origin, metres
SCALE = 1000.0                   # display units: km
PAD = 0.04                       # plot_geometry.style default padding
PILOT_MARGIN = 380.0             # plot_geometry.make_figures local window margin

COLOURS = {  # matplotlib hex colours used by plot_geometry.make_figures
    'full_panel_a': '#b5d9d2',
    'full_panel_b': '#e4e5e5',
    'small_panel_b': '#86bcb0',
    'removed_panel_b': '#df9156',
    'full_panel_c': '#d8e3df',
    'pilot_panel_c': '#8869ab',
}

_TOKEN = re.compile(rb'\[[^\]]*\]\s*TJ|\((?:\\.|[^\\)])*\)|/[^\s/\[\]()<>]+|'
                    rb'[-+]?(?:\d+\.?\d*|\.\d+)|[A-Za-z*\'"]+')


def _hex(c):
    return tuple(int(c[i:i + 2], 16) / 255 for i in (1, 3, 5))


def _same_colour(a, b, tol=6e-4):
    return a is not None and len(a) == 3 and all(abs(x - y) <= tol for x, y in zip(a, b))


def parse_filled_paths(pdf_path):
    """Return [(paint_operator, fill_rgb, subpaths)] for every painted path.

    Each subpath is an (n, 2) float array in PDF points. Paths containing Bezier
    curves (circle markers) are flagged with op suffix '+curve' and are never
    used for polygon recovery: the plotted polygons contain straight segments only.
    """
    with pikepdf.open(pdf_path) as pdf:
        page = pdf.pages[0]
        data = page.Contents.read_bytes()
    out, stack, fill, cur, sub, curved = [], [], None, [], [], False
    for m in _TOKEN.finditer(data):
        t = m.group(0)
        c = t[:1]
        if c.isdigit() or c in b'-+.':
            stack.append(float(t)); continue
        if c in b'/([':
            stack.append(t); continue
        op = t.decode('latin1')
        if op == 'rg':
            fill = tuple(stack[-3:])
        elif op == 'g':
            fill = (stack[-1],) * 3
        elif op == 'm':
            if sub: cur.append(sub)
            sub = [(stack[-2], stack[-1])]
        elif op == 'l':
            sub.append((stack[-2], stack[-1]))
        elif op == 'h':
            if sub: cur.append(sub)
            sub = []
        elif op == 'c':
            curved = True
            sub.append((stack[-2], stack[-1]))
        elif op in ('f', 'f*', 'B', 'B*', 'S', 's', 'b', 'b*', 'n'):
            if sub: cur.append(sub)
            if cur:
                out.append((op + ('+curve' if curved else ''), fill,
                            [s if isinstance(s, tuple) and s and s[0] == 're'
                             else np.asarray(s, dtype=np.float64) for s in cur]))
            cur, sub, curved = [], [], False
        elif op == 're':
            cur.append(('re', tuple(stack[-4:])))  # clip boxes
        stack = []
    return out


def clip_boxes(paths):
    boxes = {}
    for op, _, subs in paths:
        for s in subs:
            if isinstance(s, tuple) and s[0] == 're':
                boxes[s[1]] = boxes.get(s[1], 0) + 1
    return boxes


def polygons_for_colour(paths, hexcolour, op_set=('B', 'f')):
    """Rebuild one Polygon per painted path: first subpath exterior, rest holes."""
    rgb = _hex(hexcolour)
    polys = []
    for op, fill, subs in paths:
        if op not in op_set or not _same_colour(fill, rgb):
            continue
        rings = [s for s in subs if not isinstance(s, tuple)]
        if rings:
            polys.append(rings)  # legend swatches use 'f' and are excluded by op_set
    return polys


def axis_map(box, xlim, ylim):
    """Display (pt) -> UTM metres for an axes with linear limits in km offsets."""
    bx, by, bw, bh = box
    def to_utm(xy):
        xy = np.asarray(xy, dtype=np.float64)
        xd = xlim[0] + (xy[:, 0] - bx) / bw * (xlim[1] - xlim[0])
        yd = ylim[0] + (xy[:, 1] - by) / bh * (ylim[1] - ylim[0])
        return np.column_stack([ORIGIN[0] + SCALE * xd, ORIGIN[1] + SCALE * yd])
    return to_utm


def style_limits(bounds, pad=PAD):
    """Replicates plot_geometry.style() limits (display km offsets)."""
    x0, y0, x1, y1 = bounds
    dx, dy = x1 - x0, y1 - y0
    xlim = ((x0 - pad * dx - ORIGIN[0]) / SCALE, (x1 + pad * dx - ORIGIN[0]) / SCALE)
    ylim = ((y0 - pad * dy - ORIGIN[1]) / SCALE, (y1 + pad * dy - ORIGIN[1]) / SCALE)
    return xlim, ylim


def build(rings_list, to_utm):
    polys = []
    for rings in rings_list:
        utm = [to_utm(r) for r in rings]
        polys.append(Polygon(utm[0], utm[1:]))
    return polys


def summarise(g):
    parts = [g] if g.geom_type == 'Polygon' else list(g.geoms)
    return {'area_m2': g.area, 'length_m': g.length, 'parts': len(parts),
            'holes': sum(len(p.interiors) for p in parts), 'bounds': list(g.bounds),
            'valid': bool(g.is_valid), 'validity_reason': shapely.is_valid_reason(g),
            'vertex_count': int(shapely.get_num_coordinates(g))}


def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 20), b''):
            h.update(b)
    return h.hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument('--pdf', type=Path, required=True)
    p.add_argument('--pilot-json', type=Path, required=True, help='reports/stage01_geometry/pilot_selection.json')
    p.add_argument('--comparison-csv', type=Path, required=True, help='reports/stage01_geometry/dataset_comparison.csv')
    p.add_argument('--out', type=Path, required=True, help='New directory for recovered GeoPackage and validation JSON')
    a = p.parse_args()
    if a.out.exists():
        p.error('Output directory exists; choose a new one.')
    pilot_ref = json.loads(a.pilot_json.read_text())
    import csv
    ref_rows = {r['dataset']: r for r in csv.DictReader(a.comparison_csv.open())}
    full_ref, small_ref = ref_rows['marshAreaPolygon'], ref_rows['marshAreaPolygonSmall']

    paths = parse_filled_paths(a.pdf)
    boxes = clip_boxes(paths)
    # Panel c box: the only clip box whose left edge lies right of x=600 pt.
    box_c = [b for b in boxes if b[0] > 600][0]
    box_b = [b for b in boxes if 300 < b[0] < 600][0]
    box_a = [b for b in boxes if b[0] < 300][0]

    # ---- Panel c transform from axis limits (independent of pilot bounds)
    pb = pilot_ref['bounds']
    local = (pb[0] - PILOT_MARGIN, pb[1] - PILOT_MARGIN, pb[2] + PILOT_MARGIN, pb[3] + PILOT_MARGIN)
    xlim_c, ylim_c = style_limits(local)
    to_utm_c = axis_map(box_c, xlim_c, ylim_c)

    pilot_rings = polygons_for_colour(paths, COLOURS['pilot_panel_c'], op_set=('B',))
    if len(pilot_rings) != 1:
        raise RuntimeError(f'Expected one pilot patch, found {len(pilot_rings)}')
    pilot = build(pilot_rings, to_utm_c)[0]

    # Independent check: affine fitted only from the recorded pilot bounds.
    raw = pilot_rings[0][0]
    pxmin, pymin = raw.min(axis=0); pxmax, pymax = raw.max(axis=0)
    sx = (pb[2] - pb[0]) / (pxmax - pxmin); sy = (pb[3] - pb[1]) / (pymax - pymin)
    bounds_fit = {'scale_x_m_per_pt': sx, 'scale_y_m_per_pt': sy,
                  'axis_scale_x_m_per_pt': SCALE * (xlim_c[1] - xlim_c[0]) / box_c[2],
                  'axis_scale_y_m_per_pt': SCALE * (ylim_c[1] - ylim_c[0]) / box_c[3]}
    bounds_fit['relative_scale_difference_x'] = sx / bounds_fit['axis_scale_x_m_per_pt'] - 1
    bounds_fit['relative_scale_difference_y'] = sy / bounds_fit['axis_scale_y_m_per_pt'] - 1

    full_c = build(polygons_for_colour(paths, COLOURS['full_panel_c'], op_set=('B',)), to_utm_c)

    # ---- Panel b transform: limits from frame/full-union bounds shared with panel a.
    # The frame bounds were recorded in Stage 01 linework_diagnostics.json; the
    # union of full footprint and frame equals the frame bounds.
    frame = json.loads((a.pilot_json.parent / 'linework_diagnostics.json').read_text())['frame_candidates'][0]['bounds']
    xlim_ab, ylim_ab = style_limits(frame)
    to_utm_b = axis_map(box_b, xlim_ab, ylim_ab)
    small_b = build(polygons_for_colour(paths, COLOURS['small_panel_b'], op_set=('B',)), to_utm_b)
    full_b = build(polygons_for_colour(paths, COLOURS['full_panel_b'], op_set=('f',)), to_utm_b)

    report = {'pdf': a.pdf.name, 'pdf_sha256': sha256(a.pdf),
              'clip_boxes_pt': {'a': box_a, 'b': box_b, 'c': box_c},
              'panel_c_limits_km': {'x': xlim_c, 'y': ylim_c},
              'panel_b_limits_km': {'x': xlim_ab, 'y': ylim_ab},
              'panel_c_metres_per_pt': bounds_fit['axis_scale_x_m_per_pt'],
              'panel_b_metres_per_pt': SCALE * (xlim_ab[1] - xlim_ab[0]) / box_b[2],
              'pdf_coordinate_decimals': 6,
              'pilot_bounds_affine_check': bounds_fit,
              'layers': {}}

    def check(name, polys, ref_area, ref_parts, ref_holes, ref_bounds=None, extra=None):
        individually_valid = all(pg.is_valid for pg in polys)
        # Parts were disjoint components of a valid union; assemble without noding.
        g = MultiPolygon(polys) if len(polys) > 1 else polys[0]
        repaired = False
        if not g.is_valid:
            g = shapely.make_valid(g, method='structure'); repaired = True
        s = summarise(g)
        s.update({'patches': len(polys), 'patches_individually_valid': individually_valid,
                  'make_valid_applied_after_recovery': repaired,
                  'reference_area_m2': ref_area, 'area_difference_m2': s['area_m2'] - ref_area,
                  'reference_parts': ref_parts, 'reference_holes': ref_holes})
        if ref_bounds is not None:
            s['reference_bounds'] = ref_bounds
            s['max_abs_bounds_difference_m'] = float(np.max(np.abs(np.subtract(s['bounds'], ref_bounds))))
        if extra: s.update(extra)
        report['layers'][name] = s
        return g

    pilot_g = check('pilot_fid69', [pilot], pilot_ref['vector_area_m2'], 1, pilot_ref['holes'], pb,
                    {'reference_perimeter_m': pilot_ref['perimeter_m'],
                     'perimeter_difference_m': pilot.length - pilot_ref['perimeter_m'],
                     'centroid_xy': list(pilot.centroid.coords[0]),
                     'reference_centroid_xy': pilot_ref['centroid_xy']})
    full_g = check('full_union_panel_c', full_c, float(full_ref['repaired_union_area_m2']),
                   int(full_ref['union_polygon_parts']), int(full_ref['union_holes']))
    full_bg = check('full_union_panel_b', full_b, float(full_ref['repaired_union_area_m2']),
                    int(full_ref['union_polygon_parts']), int(full_ref['union_holes']))
    small_g = check('small_union_panel_b', small_b, float(small_ref['repaired_union_area_m2']),
                    int(small_ref['union_polygon_parts']), int(small_ref['union_holes']))
    report['panel_b_vs_c_full_symdiff_m2'] = full_g.symmetric_difference(full_bg).area
    report['pilot_matches_full_component_symdiff_m2'] = min(
        pilot_g.symmetric_difference(p).area for p in full_g.geoms if p.intersects(pilot_g))

    a.out.mkdir(parents=True)
    gpkg = a.out / 'recovered_geometry.gpkg'
    schema = {'geometry': 'Unknown', 'properties': {'name': 'str', 'provenance': 'str'}}
    note = 'Recovered from Stage 01 geometry_versions.pdf vector paths; validated against Stage 01 tables'
    for layer, g in [('pilot_fid69', pilot_g), ('full_union', full_g), ('small_union', small_g)]:
        with fiona.open(gpkg, 'w', driver='GPKG', layer=layer, crs='EPSG:32617', schema=schema) as dst:
            dst.write({'geometry': mapping(g), 'properties': {'name': layer, 'provenance': note}})
    report['output_gpkg_sha256'] = sha256(gpkg)
    (a.out / 'recovery_validation.json').write_text(json.dumps(report, indent=2) + '\n')
    print(json.dumps({k: {kk: v[kk] for kk in ('area_m2', 'area_difference_m2', 'parts', 'holes', 'valid')}
                      for k, v in report['layers'].items()}, indent=2))
    print('pilot perimeter difference m:', report['layers']['pilot_fid69']['perimeter_difference_m'])
    print('pilot max bounds difference m:', report['layers']['pilot_fid69']['max_abs_bounds_difference_m'])
    print('affine check:', json.dumps(bounds_fit, indent=1))


if __name__ == '__main__':
    main()
