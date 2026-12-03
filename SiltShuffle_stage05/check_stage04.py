"""Stage 05, step 1: reproduce Stage 04 with the Stage 05 bookkeeping.

bookkeeping.py restates the setup of closure_per_island.main (Stage 04). Before Stage 05
calculates anything new, this script recalculates the whole Stage 04 record with that
setup and requires:

1. Tables. All 18 rows of metrics.csv (per island, unbridged, five s*, pooled, wide water
   bodies as sources, at 3 m and 5 m) and the two per-island tables (71 + 59 rows) equal
   the committed reports/stage04_closure/ tables under the rules of
   SiltShuffle_stage04/compare_runs.py (relative tolerance 1e-5): 148 rows.
2. Grids (with --reference-run). The 1 m distance and island grids written here equal
   grid_w*_distance_m.tif and grid_w*_island.tif of the Stage 04 run, cell by cell.
3. Pooled mask. The Stage 04 pooled low-supply mask equals the threshold mask d >= d*,
   cell by cell: a single distance threshold over the domain is the pooled variant.

Writes to the run folder --out: stage04_check/ (the recalculated tables), the 1 m grids
and stage04_check.json, which records the result and the SHA-256 of the inputs and of the
code that builds the grid, islands and banks. deposition_length.py runs only with a
passing stage04_check.json whose hashes match its own inputs and code.

Usage (repo root):
  python SiltShuffle_stage05/check_stage04.py \
      --geometry results/01_geometry_review/derived_geometry.gpkg \
      --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
      --reference-run results/04_closure_20261201_local_v2 \
      --out results/05_deposition_20261202_local
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from datetime import datetime, timezone
from pathlib import Path

import bookkeeping as bk
from bookkeeping import s4, log

import numpy as np
from scipy.spatial import cKDTree

import compare_runs as cr  # Stage 04 comparison rules

CHECK_NAME = 'stage04_check.json'
TABLE_DIR = 'stage04_check'
EXPECTED_ROWS = 148


def stage04_rows(c, s, d):
    """The per-width calculations of closure_per_island.main, in the same order.
    Returns the metrics rows, the per-island rows and the pooled-mask check.
    The last variant changes d in place."""
    w, unit, orig, filled, boxes = s.w, s.unit, s.orig, s.filled, s.boxes
    metrics = []

    # main: per island, bridged, q* = Q_STAR
    (low,), _, irows, tot = s4.island_closure(d, unit, orig, filled, boxes, keep_sub=False)
    _, ps, _, ex = s4.patch_stats(low, orig, unit=unit, boxes=boxes)
    metrics.append(s4.summarize('per_island', w, tot, s.n_orig, ps, s.banks, island_rows=irows))
    for r in irows:
        npi, share = ex['per_island'].get(r['island'], (0, np.nan))
        r['patches_in_island'] = npi
        r['largest_patch_share_in_island'] = share

    # unbridged: removed creeks do not connect patches
    low &= orig
    _, ps_u, _, _ = s4.patch_stats(low, orig)
    metrics.append(s4.summarize('unbridged', w, tot, s.n_orig, ps_u, s.banks, island_rows=irows))
    del low

    # sensitivity: low supply = the far s* of each island
    for s_star in s4.S_STARS:
        qs = s_star ** s4.LAM
        (low_s,), _, _, _ = s4.island_closure(d, unit, orig, filled, boxes, q_stars=(qs,), keep_sub=False)
        _, ps_s, _, _ = s4.patch_stats(low_s, orig)
        tot_s = dict(tot, low_fraction=s4.low_fraction(low_s, orig) / s.n_orig)
        metrics.append(s4.summarize('per_island', w, tot_s, s.n_orig, ps_s, s.banks, q_star=qs))
        del low_s

    # pooled S over the whole domain
    lowp, totp = s4.pooled_closure(d, orig, filled)
    totp['mean_d_m'] = tot['mean_d_m']
    totp.update({k: v for k, v in tot.items() if k.startswith('area_d_gt_')})
    _, ps_p, _, _ = s4.patch_stats(lowp, orig)
    metrics.append(s4.summarize('pooled', w, totp, s.n_orig, ps_p, s.banks, pooled_dstar=totp['d_star']))
    # the pooled mask is a single distance threshold: low supply <=> d >= d*
    differing = int(np.count_nonzero((d >= np.float32(totp['d_star'])) != lowp))
    pooled = {'d_star_m': totp['d_star'], 'cells_differing_from_threshold_mask': differing}
    del lowp

    # wide water bodies (kept by the 3w rule) counted as sources
    if s.extra.any():
        s4.cell_distances(cKDTree(c.mid[s.extra]), orig, filled, c.T, out=d)
        (low2,), _, irows2, tot2 = s4.island_closure(d, unit, orig, filled, boxes, keep_sub=False)
        _, ps2, _, _ = s4.patch_stats(low2, orig)
        metrics.append(s4.summarize('wide_bodies_as_sources', w, tot2, s.n_orig, ps2, s.banks_wide,
                                    island_rows=irows2))
        del low2
    return metrics, irows, pooled


def compare_tables(reference, local):
    """compare_runs.py rules with the committed Stage 04 tables as the reference."""
    n, problems = cr.compare_tables('metrics', cr.rows(reference / 'metrics.csv'),
                                    cr.rows(local / 'metrics.csv'), ('w_m', 'variant', 'q_star'))
    for f in sorted(reference.glob('islands_w*.csv')):
        if not (local / f.name).exists():
            problems.append(f'{f.name}: not recalculated')
            continue
        m, bad = cr.compare_tables(f.name, cr.rows(f), cr.rows(local / f.name), ('island',))
        n, problems = n + m, problems + bad
    return n, problems


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--geometry', required=True)
    ap.add_argument('--layer', default=bk.LAYER)
    ap.add_argument('--boundaries', required=True)
    ap.add_argument('--reference', default=str(bk.REPO / 'reports' / 'stage04_closure'),
                    help='committed Stage 04 tables (default: reports/stage04_closure)')
    ap.add_argument('--reference-run', default=None,
                    help='Stage 04 closure run on the same inputs; its 1 m distance and island grids '
                         'must equal the grids written here')
    ap.add_argument('--out', required=True, help='run folder shared with deposition_length.py')
    a = ap.parse_args()
    t0 = time.time()
    out, reference = Path(a.out), Path(a.reference)
    tables = out / TABLE_DIR
    tables.mkdir(parents=True, exist_ok=True)
    guard = bk.guard_records(a.geometry, a.boundaries, a.layer)      # hashed before the run

    c = bk.load_common(a.geometry, a.boundaries, a.layer)
    metrics, pooled, banks = [], {}, {}
    for w in s4.WIDTHS:
        log(f'--- w = {w:g} m')
        s = bk.prepare_width(c, w)
        d = bk.supply_distance(c, s)
        bk.write_base_grids(out, c, s, d)                  # before the last variant changes d
        rows, irows, pooled[f'w{w:g}'] = stage04_rows(c, s, d)
        metrics += rows
        s4.write_csv(tables / f'islands_w{w:g}.csv', irows)
        banks[f'w{w:g}'] = {'pieces_x_step_km': s.banks[0], 'polyline_km': s.bank_polyline_km}
        log(f'Stage 04 rows recalculated for w = {w:g} m')
        del d, s
    s4.write_csv(tables / 'metrics.csv', metrics)

    n, problems = compare_tables(reference, tables)
    grids = {'compared': False, 'note': 'no --reference-run given'}
    if a.reference_run:
        files = [bk.compare_grid(out / f'grid_w{w:g}_{kind}.tif', Path(a.reference_run) / f'grid_w{w:g}_{kind}.tif')
                 for w in s4.WIDTHS for kind in ('distance_m', 'island')]
        grids = {'compared': True, 'reference_run': bk.rel(a.reference_run), 'files': files}
    grids_ok = not grids['compared'] or all(f['same_frame'] and f['differing_cells'] == 0 for f in grids['files'])
    pooled_ok = all(p['cells_differing_from_threshold_mask'] == 0 for p in pooled.values())
    tables_ok = not problems and n == EXPECTED_ROWS
    status = 'PASS' if tables_ok and grids_ok and pooled_ok else 'FAIL'

    record = {
        'status': status,
        'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
        'tables': {'reference': bk.rel(reference), 'rows_compared': n, 'rows_expected': EXPECTED_ROWS,
                   'relative_tolerance': cr.REL, 'differences': len(problems), 'first_differences': problems[:20],
                   'reference_files': [bk.file_record(p) for p in
                                       [reference / 'metrics.csv'] + sorted(reference.glob('islands_w*.csv'))]},
        'grids': grids,
        'pooled_threshold_mask': pooled,
        'supply_bank_km': banks,
        'guard': guard,
        'check_code': [bk.file_record(p) for p in (Path(__file__).resolve(), bk.STAGE04 / 'compare_runs.py')],
        'environment': bk.environment(),
        'runtime_s': round(time.time() - t0, 1),
    }
    (out / CHECK_NAME).write_text(json.dumps(record, indent=2) + '\n')

    print(f'tables: {n} rows compared with {bk.rel(reference)}: '
          + ('ALL MATCH' if tables_ok else f'{len(problems)} differences'))
    for p in problems[:60]:
        print('  ' + p)
    if n != EXPECTED_ROWS:
        print(f'  expected {EXPECTED_ROWS} rows')
    if grids['compared']:
        for f in grids['files']:
            verdict = ('identical' if f['same_frame'] and f['differing_cells'] == 0 else
                       'different grid frame' if not f['same_frame'] else
                       f"{f['differing_cells']} cells differ (max {f['max_abs_difference']})")
            print(f"grid {f['file']}: {f['cells']:,} cells, {verdict}")
    else:
        print('grids: not compared (no --reference-run)')
    for k, p in pooled.items():
        print(f"pooled mask {k}: d* = {p['d_star_m']:.4f} m, "
              f"{p['cells_differing_from_threshold_mask']} cells differ from the threshold mask")
    print(f'{status}: wrote {bk.rel(out / CHECK_NAME)}')
    if status != 'PASS':
        sys.exit(1)


if __name__ == '__main__':
    main()
