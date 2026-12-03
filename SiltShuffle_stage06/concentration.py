"""Stage 06: sediment concentration on the platform, with one deposition length for the marsh.

Lester et al. (preprint, eq. 7 and Table S1) give the suspended-sediment concentration along a
transect from a channel (x = 0) to the basin divide (x = L):

    Phi / Phi_0 = exp(-x / L_D),   L_D = beta L (delta / T) / w_s

Here x is the straight-line distance d from each 0.5 m platform cell to the nearest supply bank
of the mapped network (the Stage 04 distances), and L is taken from the network as platform
area per unit length of supply bank, L = A / P_w. Under (b), the main option, L follows the
network; under (a) the 5 m network keeps the L of the 3 m network (Stage 05). delta = 0.7 m,
T = 12.42 h and beta = 3 as in Stage 05. The main settling velocity is the default of the
preprint, w_s = 1e-4 m/s; 1.4e-4 and 2.0e-4 m/s are sensitivity cases.

C = Phi / Phi_0 is a relative concentration: the concentration at the supply banks, Phi_0, is
taken as the same everywhere and is not specified. For each width, option and settling velocity:
  - the distribution of C over the platform: share of the platform with C < x, exact from
    the sorted distances, beside x^(L_D / L_w), its value for exponentially distributed
    distances of scale L_w (x^(1 / Lambda) under (b), for every network);
  - mean and percentiles of C;
  - predicted deposition by distance: the deposition rate of the preprint is w_s Phi, so the
    cells within distance x of a supply bank hold sum(C, d <= x) / sum(C) of the deposition;
    also the distances within which half and 90 % of it falls, and the share of the platform
    that this is (1 - (1 - share)^(1 / (1 + L_w / L_D)) for exponentially distributed distances);
  - mean and median C of every island and of three island size classes;
  - a 1 m grid of C at the main settling velocity.

Runs only on the state that Stage 05 checked: --check-run is a Stage 05 run folder whose
stage04_check.json passed with the same inputs and code, and the distances and islands rebuilt
here must equal its 1 m grids. Before anything is written, mean C and the shares of the platform
with C < 0.05, 0.1 and 0.2 are compared with the committed Stage 05 tables (they are the mean q
and the low-supply shares of Stage 05).

Usage (repo root):
  python SiltShuffle_stage06/concentration.py \
      --geometry results/01_geometry_review/derived_geometry.gpkg \
      --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
      --check-run results/05_deposition_20261202_local \
      --out results/06_concentration_20261203_local
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGE05 = HERE.parent / 'SiltShuffle_stage05'
if str(STAGE05) not in sys.path:
    sys.path.insert(0, str(STAGE05))

import bookkeeping as bk  # noqa: E402  Stage 05 restatement of the Stage 04 setup
import deposition_length as dl  # noqa: E402  Stage 05 parameters, exact counts and run guards
from bookkeeping import s4, log, H, STEP  # noqa: E402

import numpy as np  # noqa: E402

import compare_runs as cr  # noqa: E402  Stage 04 comparison rules

W_S = dl.W_S                                   # 1.0, 1.4 and 2.0e-4 m/s
W_S_MAIN = W_S[0]                              # default of the preprint (Table S1)
C_GRID = 10.0 ** (np.arange(-120, 1) / 40.0)   # 0.001 ... 1, 40 values per decade
C_LEVELS = (0.01, 0.05, 0.1, 0.2, 0.5)
PERCENTILES = (5, 10, 25, 50, 75, 90, 95)
D_NAMED = (10.0, 20.0, 50.0, 100.0)            # m from the nearest supply bank
D_GRID = np.arange(0.0, 301.0, 5.0)
DEPOSITION_SHARES = (0.5, 0.9)
STAGE05_REPORT = bk.REPO / 'reports' / 'stage05_deposition_length'
RUN_CODE = [Path(__file__).resolve(), STAGE05 / 'deposition_length.py', *bk.GUARDED_CODE]


# ----------------------------------------------------------------------------- distribution
def share_below(ds, L_D, x):
    """Share of the sorted distances `ds` with C = exp(-d / L_D) < x, i.e. d > L_D ln(1/x)."""
    x = np.asarray(x, dtype=np.float64)
    return dl.count_far(ds, L_D * np.log(1.0 / x)) / ds.size


def percentile_distance(ds, p):
    """Distance that p % of the cells reach or exceed (integer p; an order statistic, no interpolation).
    exp(-that / L_D) is the p-th percentile of C over the platform."""
    m = -(-int(p) * ds.size // 100)            # ceil(p n / 100)
    return float(ds[ds.size - m])


# ----------------------------------------------------------------------------- deposition
def cumulative_C(ds, L_D, chunk=1 << 20):
    """Running sum of C = exp(-d / L_D) over the cells in order of distance (double precision)."""
    cum = np.empty(ds.size, dtype=np.float64)
    for i in range(0, ds.size, chunk):
        np.exp(-ds[i:i + chunk].astype(np.float64) / L_D, out=cum[i:i + chunk])
    np.cumsum(cum, out=cum)
    return cum


def within(ds, cum, x):
    """Share of the cells, and of the summed C, within distance x of a supply bank (d <= x)."""
    x = np.atleast_1d(np.asarray(x, dtype=np.float64))
    k = ds.size - dl.count_far(ds, x)
    held = np.where(k > 0, cum[np.maximum(k, 1) - 1], 0.0) / cum[-1]
    return k / ds.size, held


def distance_holding(ds, cum, share):
    """Smallest distance within which the cells hold at least `share` of the summed C."""
    k = int(np.searchsorted(cum, share * cum[-1], side='left'))
    return float(ds[min(k, ds.size - 1)])


# ----------------------------------------------------------------------------- islands
def island_distances(d, s):
    """Distances of the original cells of every island: [(island id, float32 array)]."""
    out = []
    for uid, (r0, r1, c0, c1) in s.boxes.items():
        o = (s.unit[r0:r1, c0:c1] == uid) & s.orig[r0:r1, c0:c1]
        if o.any():
            out.append((uid, d[r0:r1, c0:c1][o]))
    return out


def island_rows(isl, L_D, key):
    """Mean C and C at the median distance of every island."""
    rows = []
    for uid, do in isl:
        do = do.astype(np.float64)
        rows.append({**key, 'island': uid, 'area_ha': do.size * H * H / 1e4, 'cells': int(do.size),
                     'mean_C': float(np.exp(-do / L_D).mean()), 'median_C': float(np.exp(-np.median(do) / L_D)),
                     'mean_d_m': float(do.mean()), 'max_d_m': float(do.max())})
    return rows


def size_rows(rows, n_orig, key):
    """Area-weighted mean C of the islands in each size class (limits of Stage 05)."""
    area = np.array([r['area_ha'] for r in rows])
    n = np.array([r['cells'] for r in rows])
    mean = np.array([r['mean_C'] for r in rows])
    edges = (0.0, *dl.SIZE_LIMITS_HA, np.inf)
    names = [f'< {edges[1]:g} ha'] + [f'{a:g} to {b:g} ha' for a, b in zip(edges[1:-2], edges[2:-1])] + [f'>= {edges[-2]:g} ha']
    out = []
    for name, lo, hi in zip(names, edges[:-1], edges[1:]):
        m = (area >= lo) & (area < hi)
        cells = int(n[m].sum())
        out.append({**key, 'size_class': name, 'islands': int(m.sum()), 'platform_share': cells / n_orig,
                    'mean_C': float((n[m] * mean[m]).sum() / cells) if cells else float('nan'),
                    'island_mean_C_min': float(mean[m].min()) if cells else float('nan'),
                    'island_mean_C_max': float(mean[m].max()) if cells else float('nan')})
    return out


# ----------------------------------------------------------------------------- one case
def case_tables(ds, isl, w, opt, ws, L, L_w):
    """All tables of one width, option and settling velocity. L sets L_D; L_w is A / P_w of this width."""
    L_D = L / dl.lam(ws)
    key = {'w_m': w, 'option': opt, 'w_s_m_per_s': ws}
    cum = cumulative_C(ds, L_D)
    row = {**key, 'main': int(ws == W_S_MAIN), 'Lambda': dl.lam(ws), 'L_m': L, 'L_w_m': L_w, 'L_D_m': L_D,
           'mean_C': float(dl.mean_q(ds, L_D)[0]), 'mean_C_exponential_d': 1 / (1 + L_w / L_D)}
    row.update({f'C_p{p:02d}': float(np.exp(-percentile_distance(ds, p) / L_D)) for p in PERCENTILES})
    for x, f in zip(C_LEVELS, share_below(ds, L_D, C_LEVELS)):
        row[f'share_C_lt_{x:g}'] = float(f)
        row[f'share_C_lt_{x:g}_exponential_d'] = float(x ** (L_D / L_w))
    area, held = within(ds, cum, D_NAMED)
    for x, a, h in zip(D_NAMED, area, held):
        row[f'area_share_within_{x:g}m'] = float(a)
        row[f'deposition_share_within_{x:g}m'] = float(h)
    for share in DEPOSITION_SHARES:
        dist = distance_holding(ds, cum, share)
        row[f'd_holding_{100 * share:g}pct_of_deposition_m'] = dist
        row[f'area_share_holding_{100 * share:g}pct_of_deposition'] = float(within(ds, cum, dist)[0][0])
        row[f'area_share_holding_{100 * share:g}pct_of_deposition_exponential_d'] = float(
            1 - (1 - share) ** (1 / (1 + L_w / L_D)))

    distribution = [{**key, 'C': float(x), 'share_below': float(f), 'share_below_exponential_d': float(x ** (L_D / L_w))}
                    for x, f in zip(C_GRID, share_below(ds, L_D, C_GRID))]
    area, held = within(ds, cum, D_GRID)
    deposition = [{**key, 'd_m': float(x), 'area_share_within': float(a), 'deposition_share_within': float(h),
                   'deposition_share_within_exponential_d': float(1 - np.exp(-x * (1 / L_w + 1 / L_D)))}
                  for x, a, h in zip(D_GRID, area, held)]
    islands = island_rows(isl, L_D, key)
    return row, distribution, deposition, islands, size_rows(islands, ds.size, key)


# ----------------------------------------------------------------------------- Stage 05 regression
def stage05_differences(metrics, sweep_rows):
    """Mean C and the shares below the Stage 05 thresholds against sweep_ws.csv of the Stage 05 report.
    Returns the number of values compared and the differences (rules of compare_runs.py)."""
    def ident(w, opt, ws, q):
        return (round(float(w), 6), opt, round(float(ws) * 1e6), round(float(q), 6))
    ref = {ident(r['w_m'], r['option'], r['w_s_m_per_s'], r['q_star']): r for r in sweep_rows}
    n, bad = 0, []
    for row in metrics:
        for q in dl.Q_STARS:
            r = ref.get(ident(row['w_m'], row['option'], row['w_s_m_per_s'], q))
            label = f"w = {row['w_m']:g} m, ({row['option']}), w_s = {row['w_s_m_per_s']:.6g}, q* = {q:g}"
            if r is None:
                bad.append(f'{label}: not in the Stage 05 table')
                continue
            for mine, col in ((row[f'share_C_lt_{q:g}'], 'low_share'), (row['mean_C'], 'mean_q')):
                n += 1
                if not cr.same(r[col], f'{mine:.6g}'):
                    bad.append(f'{label}: {col} {mine:.6g} here, {r[col]} in Stage 05')
    return n, bad


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--geometry', required=True)
    ap.add_argument('--layer', default=bk.LAYER)
    ap.add_argument('--boundaries', required=True)
    ap.add_argument('--check-run', required=True, help='Stage 05 run folder with stage04_check.json and its 1 m grids')
    ap.add_argument('--stage05-report', default=str(STAGE05_REPORT))
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    t0 = time.time()
    out, check_run, report = Path(a.out), Path(a.check_run), Path(a.stage05_report)
    if not (check_run / dl.CHECK_NAME).exists():
        sys.exit(f'{check_run / dl.CHECK_NAME} not found: --check-run must be a Stage 05 run folder in which '
                 'check_stage04.py passed.')
    if not (report / 'sweep_ws.csv').exists():
        sys.exit(f'{report / "sweep_ws.csv"} not found: the committed Stage 05 tables are needed for the regression.')
    if not set(dl.Q_STARS) <= set(C_LEVELS):
        sys.exit('the Stage 05 thresholds must be among C_LEVELS')
    check = dl.require_check(check_run, a.geometry, a.boundaries, a.layer)
    log(f'Stage 04 check of {check["created_utc"]} in {bk.rel(check_run)} covers this run')

    c = bk.load_common(a.geometry, a.boundaries, a.layer)
    metrics, distribution, deposition, islands, by_size, widths, grids = [], [], [], [], [], {}, []
    L_main = None
    for w in s4.WIDTHS:
        log(f'--- w = {w:g} m')
        s = bk.prepare_width(c, w)
        d = bk.supply_distance(c, s)
        dl.require_same_state(check_run, c, s, d)
        ds = d[s.orig]
        ds.sort()
        dl.require_stage04_values(check_run, s, ds)
        A = s.n_orig * H * H
        L_w = A / ({'pieces': s.banks[0], 'polyline': s.bank_polyline_km}[dl.BANK_LENGTH] * 1e3)
        if w == dl.MAIN_W:
            L_main = L_w
        log(f'A = {A / 1e4:.2f} ha; P = {s.bank_polyline_km:.2f} km (polyline); L = A/P = {L_w:.2f} m ({dl.BANK_LENGTH})')
        isl = island_distances(d, s)
        valid = (s.orig | s.filled)[::STEP, ::STEP]
        for opt, L in [('b', L_w)] + ([('a', L_main)] if w != dl.MAIN_W else []):
            for ws in W_S:
                row, dist, depo, irows, srows = case_tables(ds, isl, w, opt, ws, L, L_w)
                metrics.append(row); distribution += dist; deposition += depo; islands += irows; by_size += srows
                log(f'({opt}) w_s {ws * 1e4:.1f}e-4: L_D {row["L_D_m"]:.1f} m, mean C {row["mean_C"]:.3f}, '
                    f'median {row["C_p50"]:.3f}, C < 0.1 on {100 * row["share_C_lt_0.1"]:.2f} % of the platform, '
                    f'half of the deposition within {row["d_holding_50pct_of_deposition_m"]:.1f} m')
                if ws == W_S_MAIN:
                    with np.errstate(invalid='ignore'):
                        grid = np.exp(-d[::STEP, ::STEP] / np.float32(row['L_D_m'])).astype(np.float32)
                    grid[~valid] = np.nan
                    grids.append((f'grid_w{w:g}_{opt}_C.tif', grid))
        widths[f'w{w:g}'] = {
            'islands': s.n_islands, 'cells': s.n_orig, 'platform_ha': A / 1e4,
            'supply_bank_km_polyline': s.bank_polyline_km, 'L_m': L_w,
            'mean_distance_m': float(ds.mean(dtype=np.float64)), 'max_distance_m': float(ds[-1]),
            'distance_reached_by_percent_of_platform_m': {str(p): percentile_distance(ds, p) for p in PERCENTILES}}
        del d, ds, s, isl

    n, bad = stage05_differences(metrics, cr.rows(report / 'sweep_ws.csv'))
    if bad:
        sys.exit('Stage 05 values are not reproduced; nothing written:\n  ' + '\n  '.join(bad))
    log(f'Stage 05: {n} values (mean and shares below {", ".join(f"{q:g}" for q in dl.Q_STARS)}) reproduced')

    out.mkdir(parents=True, exist_ok=True)
    for name, grid in grids:
        s4.write_tif(out / name, grid, c.T, np.nan)
    s4.write_csv(out / 'metrics.csv', metrics)
    s4.write_csv(out / 'distribution.csv', distribution)
    s4.write_csv(out / 'deposition_by_distance.csv', deposition)
    s4.write_csv(out / 'islands.csv', islands)
    s4.write_csv(out / 'islands_by_size.csv', by_size)
    summary = {
        'settings': {'delta_m': dl.DELTA_M, 'tide_s': dl.TIDE_S, 'beta': dl.BETA,
                     'w_s_named_m_per_s': [float(f'{ws:.6g}') for ws in W_S],
                     'w_s_main_m_per_s': float(f'{W_S_MAIN:.6g}'),
                     'main_width_m': dl.MAIN_W, 'widths_m': list(s4.WIDTHS), 'bank_length': dl.BANK_LENGTH,
                     'cell_m': H, 'C_levels': list(C_LEVELS), 'percentiles': list(PERCENTILES),
                     'distances_m': list(D_NAMED), 'deposition_shares': list(DEPOSITION_SHARES),
                     'island_size_limits_ha': list(dl.SIZE_LIMITS_HA),
                     'geometry': str(a.geometry), 'boundaries': str(a.boundaries), 'check_run': bk.rel(check_run)},
        'Lambda': {f'{ws:.6g}': dl.lam(ws) for ws in W_S},
        'widths': widths,
        'stage04_check': {'created_utc': check['created_utc'], 'rows_compared': check['tables']['rows_compared'],
                          'grids_compared': check['grids']['compared']},
        'stage05_regression': {'table': bk.file_record(report / 'sweep_ws.csv'), 'values_compared': n,
                               'relative_tolerance': cr.REL, 'differences': 0},
        'code': [bk.file_record(p) for p in RUN_CODE],
        'runtime_s': round(time.time() - t0, 1)}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    log('done')


if __name__ == '__main__':
    main()
