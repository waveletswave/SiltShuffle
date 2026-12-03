"""Stage 05, step 2: supply under one deposition length for the whole marsh.

Stage 04 normalizes distance within each island (q = S^Lambda), which fixes the low-supply
share of every island. Here supply decays with absolute distance d from the nearest supply
bank, with one deposition length L_D for the whole marsh (Lester et al., preprint, eq. 7 and
Table S1):

    q = exp(-d / L_D),   L_D = beta L (delta / T) / w_s = L / Lambda,   L = A / P_w

with Lambda = w_s T / (beta delta). A is the platform of the domain (original cells only: no
removed creeks, no open water), P_w the length of the supply banks on the domain islands at
width w, delta = 0.7 m the tidal amplitude, T = 12.42 h, beta = 3 and w_s the settling velocity.
The paper takes L as the distance from a channel to the basin divide; here one L stands for the
whole marsh. Low supply is q < q*, i.e. d > d_q = L_D ln(1/q*): one distance threshold.

Two ways to set L_D when narrow channels are removed:
  (b) L_D follows the network: L = A / P_w at each width (main);
  (a) L_D keeps its value for the 3 m network at every width (bracket).
At 3 m the two are the same.

Calculated for each width, on the Stage 04 cells and distances:
  - low-supply share LS(d_q) = share of cells with d > d_q, exact from the sorted distances
    (this is the pooled S(d) of Stage 04), and mean q(L_D), which does not depend on q*;
    both along a sweep of w_s, each beside its value for exponentially distributed distances
    of scale L (exp(-d_q / L) and 1 / (1 + L / L_D); under (b) these are q*^(1/Lambda) and
    1 / (1 + Lambda) for every network);
  - low-supply patches at the named cases: 8-connected over original and filled cells,
    filled cells judged by their own d and the same d_q, areas over original cells only;
  - at the central cases, a cell-by-cell comparison with the per-island power law of
    Stage 04 (q = S^3): shares of the platform with the same low-supply label and class,
    and the low-supply share of small, medium and large islands under both.
  --points central: w_s = 1.4e-4 m/s, q* = 0.1 (3 m; 5 m (b); 5 m (a)).
  --points full: also w_s = 1.0e-4 and 2.0e-4, q* = 0.05 and 0.2 at 1.4e-4, an unbridged
    comparison at the central cases, and d_q = 20, 30, ..., 150 m for the patch trend.

Runs only if --out holds a passing stage04_check.json (check_stage04.py) whose SHA-256
records match the inputs and code used here, and only if the distances and islands rebuilt
here equal the 1 m grids written by that check.

Usage (repo root, after check_stage04.py with the same --geometry, --boundaries and --out):
  python SiltShuffle_stage05/deposition_length.py \
      --geometry results/01_geometry_review/derived_geometry.gpkg \
      --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
      --out results/05_deposition_20261202_local --points central
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from dataclasses import dataclass
from pathlib import Path

import bookkeeping as bk
from bookkeeping import s4, log, H, STEP

import numpy as np

import compare_runs as cr  # Stage 04 comparison rules

DELTA_M = 0.7                                 # tidal amplitude delta (tidal range 1.4 m)
TIDE_S = 12.42 * 3600.0                       # tidal period T
BETA = 3.0                                    # L_D = beta L (delta / T) / w_s (Lester et al., preprint)
W_S = tuple(k * 1e-6 for k in (100, 140, 200))            # named settling velocities, m/s
W_S_MAIN = 140 * 1e-6
W_S_SWEEP = tuple(k * 1e-6 for k in range(100, 201, 2))   # 51 values
Q_STAR = 0.1
Q_STARS = (0.05, 0.1, 0.2)
MAIN_W = 3.0                                  # option (a) keeps L_D of this width
DQ_GRID = tuple(float(x) for x in range(20, 151, 10))
CURVE_DQ = np.arange(0.0, 501.0, 1.0)
BANK_LENGTH = 'polyline'                      # 'polyline': summed piece lengths; 'pieces': pieces x 0.25 m
CLASS_LIMITS = (0.01, 0.1, 0.5)               # q limits of the four supply classes of Stage 04
CLASS_NAMES = ('strong', 'moderate', 'low', 'very_low')
SIZE_LIMITS_HA = (10.0, 100.0)                # island size classes of the comparison with Stage 04
CHECK_NAME = 'stage04_check.json'
# Quick look of 2 Dec (docs/handoff_20261202.md): 1 m grids, L from pieces x 0.25 m. Percent, and mean q.
QUICK_LOOK = {'low_share_b': {3.0: (35.9, 48.5, 60.4), 5.0: (35.7, 48.8, 60.8)},
              'mean_q_b_main': {3.0: 0.240, 5.0: 0.238},
              'low_share_5m_LD_of_3m_main': 57.3}


def lam(w_s):
    """Lambda = L / L_D = w_s T / (beta delta)."""
    return w_s * TIDE_S / (BETA * DELTA_M)


# ----------------------------------------------------------------------------- distances
def _float32_threshold(x):
    """t and `inclusive` such that, for float32 d, d > x (x in double precision) is d >= t or d > t."""
    x = np.asarray(x, dtype=np.float64)
    t = x.astype(np.float32)
    return t, t.astype(np.float64) > x


def count_far(ds, x):
    """Number of sorted float32 distances `ds` strictly greater than x (scalar or array)."""
    t, inclusive = _float32_threshold(np.atleast_1d(x))
    n = ds.size - np.where(inclusive, np.searchsorted(ds, t, side='left'), np.searchsorted(ds, t, side='right'))
    return n if np.ndim(x) else int(n[0])


def low_mask(d, d_q):
    """Cells with d > d_q on the grid; NaN (neither platform nor filled) is never low."""
    t, inclusive = _float32_threshold(d_q)
    return (d >= t) if inclusive else (d > t)


def mean_q(ds, L_D, chunk=1 << 17):
    """Mean of exp(-d / L_D) over the distances, for each L_D (double precision)."""
    L_D = np.atleast_1d(np.asarray(L_D, dtype=np.float64))
    tot = np.zeros(L_D.size)
    for i in range(0, ds.size, chunk):
        tot += np.exp(-ds[i:i + chunk].astype(np.float64)[:, None] / L_D[None, :]).sum(axis=0)
    return tot / ds.size


# ----------------------------------------------------------------------------- cases
@dataclass
class Case:
    name: str
    option: str            # 'b', 'a' or '' (d_q grid)
    w_s: float | None
    q_star: float | None
    L: float | None
    L_D: float | None
    d_q: float
    bridged: bool = True
    named: bool = True     # per-island table and patch list (the nine named cases)
    grid: bool = False     # 1 m patch grid (central cases)
    L_w: float | None = None   # A / P_w of the width the case is run on (differs from L under (a))


def make_cases(w, L, L_main, points):
    opts = [('b', L)] + ([('a', L_main)] if w != MAIN_W else [])
    cases = []
    for opt, Lo in opts:
        for ws in (W_S if points == 'full' else (W_S_MAIN,)):
            LD = Lo / lam(ws)
            cases.append(Case(f'{opt}_ws{ws * 1e4:.1f}_q{Q_STAR:g}', opt, ws, Q_STAR, Lo, LD,
                              LD * np.log(1 / Q_STAR), grid=(ws == W_S_MAIN), L_w=L))
        if points == 'full':
            LD = Lo / lam(W_S_MAIN)
            for q in Q_STARS:
                if q != Q_STAR:
                    cases.append(Case(f'{opt}_ws{W_S_MAIN * 1e4:.1f}_q{q:g}', opt, W_S_MAIN, q, Lo, LD,
                                      LD * np.log(1 / q), named=False, L_w=L))
            cases.append(Case(f'{opt}_ws{W_S_MAIN * 1e4:.1f}_q{Q_STAR:g}_unbridged', opt, W_S_MAIN, Q_STAR, Lo, LD,
                              LD * np.log(1 / Q_STAR), bridged=False, named=False, L_w=L))
    if points == 'full':
        cases += [Case(f'dq{x:03.0f}', '', None, None, None, None, x, named=False, L_w=L) for x in DQ_GRID]
    return cases


def island_table(d, s, low, case, per_island):
    rows = []
    for uid, (r0, r1, c0, c1) in s.boxes.items():
        o = (s.unit[r0:r1, c0:c1] == uid) & s.orig[r0:r1, c0:c1]
        n = int(np.count_nonzero(o))
        if n == 0:
            continue
        do = d[r0:r1, c0:c1][o].astype(np.float64)
        n_low = int(np.count_nonzero(low[r0:r1, c0:c1][o]))
        npi, share = per_island.get(uid, (0, np.nan))
        rows.append({'w_m': s.w, 'case': case.name, 'island': uid, 'area_ha': n * H * H / 1e4, 'cells': n,
                     'low_ha': n_low * H * H / 1e4, 'low_share': n_low / n,
                     'mean_q': float(np.exp(-do / case.L_D).mean()),
                     'mean_d_m': float(do.mean()), 'max_d_m': float(do.max()),
                     'patches_in_island': npi, 'largest_patch_share_in_island': share})
    return rows


def run_case(c, d, ds, s, case, out):
    """Low-supply mask, patches and tables of one case."""
    A = s.n_orig * H * H
    n_low = count_far(ds, case.d_q)
    low = low_mask(d, case.d_q)
    if not case.bridged:
        low &= s.orig
    per_island = case.named and case.bridged
    areas, ps, _, ex = s4.patch_stats(low, s.orig, unit=s.unit if per_island else None,
                                      boxes=s.boxes if per_island else None, keep_labels=case.grid)
    low_m2 = float(areas.sum())
    if round(low_m2 / (H * H)) != n_low:
        raise RuntimeError(f'{case.name}: the mask holds {low_m2 / (H * H):.0f} low cells, the sorted distances {n_low}')
    top10 = float(areas[:10].sum())
    row = {'w_m': s.w, 'case': case.name, 'option': case.option,
           'w_s_m_per_s': '' if case.w_s is None else case.w_s, 'q_star': '' if case.q_star is None else case.q_star,
           'bridged': int(case.bridged),
           'Lambda': '' if case.w_s is None else lam(case.w_s),
           'L_m': '' if case.L is None else case.L, 'L_D_m': '' if case.L_D is None else case.L_D,
           'd_q_m': float(case.d_q),
           'platform_ha': A / 1e4, 'low_ha': low_m2 / 1e4, 'low_share': n_low / s.n_orig,
           'mean_q': '' if case.L_D is None else float(mean_q(ds, case.L_D)[0]),
           'low_share_exponential_d': '' if case.L_w is None else float(np.exp(-case.d_q / case.L_w)),
           'mean_q_exponential_d': '' if None in (case.L_w, case.L_D) else 1 / (1 + case.L_w / case.L_D),
           'n_patches': ps.get('n_patches', 0),
           f'n_patches_ge_{s4.PATCH_MIN_M2:g}m2': ps.get(f'n_patches_ge_{s4.PATCH_MIN_M2:g}m2', 0),
           'largest_patch_ha': ps.get('largest_patch_m2', 0.0) / 1e4,
           'largest_patch_share_of_low': ps.get('largest_patch_share', float('nan')),
           'largest_patch_share_of_platform': ps.get('largest_patch_m2', 0.0) / A,
           'top10_ha': top10 / 1e4,
           'top10_share_of_low': ps.get('top10_share', float('nan')),
           'top10_share_of_platform': top10 / A,
           'effective_mesh_ha': ps.get('effective_mesh_m2', 0.0) / 1e4}
    islands, patches = [], []
    if per_island:
        islands = island_table(d, s, low, case, ex.get('per_island', {}))
        row['islands_with_low_supply'] = sum(1 for r in islands if r['low_ha'] > 0)
        patches = [{'w_m': s.w, 'case': case.name, 'rank': i + 1, 'area_m2': float(a)} for i, a in enumerate(areas)]
    if case.grid and 'rank_sub' in ex:
        s4.write_tif(out / f'grid_w{s.w:g}_{case.option}_patch_rank.tif', ex['rank_sub'], c.T, 0)
    return row, islands, patches


def stage04_classes(d, s):
    """Supply class of every cell under the per-island power law of Stage 04 (q = S^LAM):
    the number of CLASS_LIMITS above q, from 0 (strong) to 3 (very low)."""
    lows, _, _, _ = s4.island_closure(d, s.unit, s.orig, s.filled, s.boxes, q_stars=CLASS_LIMITS, keep_sub=False)
    cls = np.zeros(d.shape, dtype=np.uint8)
    for m in lows:
        cls += m
    return cls


def compare_with_stage04(c, d, s, case, cls4, out):
    """This case against the per-island power law of Stage 04 (`cls4` from stage04_classes), cell by
    cell over the original platform cells. Low supply is q < Q_STAR in both. Returns the shares of
    the platform and one row per island size class.
    Writes a 1 m grid: 1 supplied in both, 2 low in both, 3 low only per island, 4 low only here."""
    cls5 = np.zeros(d.shape, dtype=np.uint8)
    for q in CLASS_LIMITS:
        cls5 += low_mask(d, case.L_D * np.log(1 / q))
    tab = np.bincount(cls4[s.orig].astype(np.int64) * 4 + cls5[s.orig], minlength=16).reshape(4, 4) / s.n_orig
    k = sum(lim >= Q_STAR for lim in CLASS_LIMITS)    # classes k and above are low supply (q < Q_STAR)
    row = {'w_m': s.w, 'case': case.name,
           'low_in_both': float(tab[k:, k:].sum()), 'low_only_per_island': float(tab[k:, :k].sum()),
           'low_only_one_L_D': float(tab[:k, k:].sum()), 'supplied_in_both': float(tab[:k, :k].sum()),
           'same_label': float(tab[k:, k:].sum() + tab[:k, :k].sum()), 'same_class': float(np.trace(tab))}
    row.update({f'per_island_{n}': float(v) for n, v in zip(CLASS_NAMES, tab.sum(axis=1))})
    row.update({f'one_L_D_{n}': float(v) for n, v in zip(CLASS_NAMES, tab.sum(axis=0))})
    low4, low5 = cls4 >= k, cls5 >= k
    del cls5
    per = []                                          # area (ha), cells, low cells per island, low cells here
    for uid, (r0, r1, c0, c1) in s.boxes.items():
        o = (s.unit[r0:r1, c0:c1] == uid) & s.orig[r0:r1, c0:c1]
        n = int(np.count_nonzero(o))
        if n:
            per.append((n * H * H / 1e4, n, int(np.count_nonzero(low4[r0:r1, c0:c1][o])),
                        int(np.count_nonzero(low5[r0:r1, c0:c1][o]))))
    area, n, n4, n5 = (np.array(x) for x in zip(*per))
    edges = (0.0, *SIZE_LIMITS_HA, np.inf)
    names = [f'< {edges[1]:g} ha'] + [f'{a:g} to {b:g} ha' for a, b in zip(edges[1:-2], edges[2:-1])] + [f'>= {edges[-2]:g} ha']
    sizes = []
    for name, lo, hi in zip(names, edges[:-1], edges[1:]):
        m = (area >= lo) & (area < hi)
        cells = int(n[m].sum())
        share5 = n5[m] / n[m]
        sizes.append({'w_m': s.w, 'case': case.name, 'size_class': name, 'islands': int(m.sum()),
                      'platform_share': cells / s.n_orig,
                      'low_share_per_island': float(n4[m].sum() / cells) if cells else float('nan'),
                      'low_share_one_L_D': float(n5[m].sum() / cells) if cells else float('nan'),
                      'islands_with_low_supply_one_L_D': int(np.count_nonzero(n5[m])),
                      'island_low_share_one_L_D_min': float(share5.min()) if cells else float('nan'),
                      'island_low_share_one_L_D_max': float(share5.max()) if cells else float('nan')})
    low4, low5 = low4[::STEP, ::STEP], low5[::STEP, ::STEP]
    valid = (s.orig | s.filled)[::STEP, ::STEP]
    code = np.zeros(valid.shape, dtype=np.uint8)
    code[valid] = 1
    code[valid & low4 & low5] = 2
    code[valid & low4 & ~low5] = 3
    code[valid & ~low4 & low5] = 4
    s4.write_tif(out / f'grid_w{s.w:g}_{case.option}_agreement.tif', code, c.T, 0)
    return row, sizes


# ----------------------------------------------------------------------------- guards
def require_check(out, geometry, boundaries, layer):
    """Stop unless check_stage04.py passed in this run folder with the same inputs and code."""
    path = out / CHECK_NAME
    if not path.exists():
        sys.exit(f'{path} not found: run check_stage04.py with the same --geometry, --boundaries and --out first.')
    check = json.loads(path.read_text())
    problems = []
    if check.get('status') != 'PASS':
        problems.append(f"status is {check.get('status')}")
    now, then = bk.guard_records(geometry, boundaries, layer), check.get('guard', {})
    pairs = [(f'input {k}', v, then.get('inputs', {}).get(k)) for k, v in now['inputs'].items()]
    old_code = {r['path']: r for r in then.get('code', [])}
    pairs += [(f"code {r['path']}", r, old_code.get(r['path'])) for r in now['code']]
    for label, new, old in pairs:
        if old is None:
            problems.append(f'{label}: not recorded by the check')
        elif new['sha256'] != old['sha256']:
            problems.append(f"{label}: SHA-256 {new['sha256'][:12]} here, {old['sha256'][:12]} in the check")
    if now['inputs']['geometry'].get('layer') != then.get('inputs', {}).get('geometry', {}).get('layer'):
        problems.append('geometry layer differs from the check')
    if problems:
        sys.exit('The Stage 04 check does not cover this run; nothing calculated:\n  ' + '\n  '.join(problems))
    return check


def require_same_state(out, c, s, d):
    """The distances and islands rebuilt here must equal the 1 m grids written by the check."""
    for kind, arr in (('distance_m', d[::STEP, ::STEP]), ('island', s.unit[::STEP, ::STEP].astype(np.int16))):
        path = out / f'grid_w{s.w:g}_{kind}.tif'
        ref, _, _ = bk.read_grid(path)
        same = ref.shape == arr.shape and (np.array_equal(ref, arr, equal_nan=True) if kind == 'distance_m'
                                           else np.array_equal(ref, arr))
        if not same:
            sys.exit(f'{path} (written by check_stage04.py) differs from the state rebuilt here; nothing calculated.')


def require_stage04_values(out, s, ds):
    """Platform, banks, mean distance and remoteness areas against the recalculated Stage 04 table."""
    rows = [r for r in cr.rows(out / 'stage04_check' / 'metrics.csv')
            if float(r['w_m']) == s.w and r['variant'] == 'per_island' and cr.same(r['q_star'], s4.Q_STAR)]
    ref = rows[0]
    A_ha = s.n_orig * H * H / 1e4
    mine = {'platform_ha': A_ha, 'supply_bank_km': s.banks[0], 'mean_d_m': float(ds.mean(dtype=np.float64))}
    mine.update({f'area_d_gt_{x:g}m_ha': count_far(ds, x) * H * H / 1e4 for x in s4.D_LIMITS})
    bad = [f'{k}: {v:.6g} here, {ref[k]} in Stage 04' for k, v in mine.items() if not cr.same(ref[k], f'{v:.6g}')]
    if bad:
        sys.exit('Stage 04 values are not reproduced; nothing calculated:\n  ' + '\n  '.join(bad))
    return mine


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--geometry', required=True)
    ap.add_argument('--layer', default=bk.LAYER)
    ap.add_argument('--boundaries', required=True)
    ap.add_argument('--out', required=True, help='run folder that holds stage04_check.json')
    ap.add_argument('--points', choices=('central', 'full'), default='full')
    a = ap.parse_args()
    t0 = time.time()
    out = Path(a.out)
    check = require_check(out, a.geometry, a.boundaries, a.layer)
    log(f'Stage 04 check of {check["created_utc"]} covers this run ({check["tables"]["rows_compared"]} rows)')
    if s4.WIDTHS[0] != MAIN_W or Q_STAR not in CLASS_LIMITS:
        sys.exit('the main width must come first and q* must be a class limit')

    c = bk.load_common(a.geometry, a.boundaries, a.layer)
    metrics, islands, patches, curve, sweep, widths, quick, versus04, by_size = [], [], [], [], [], {}, {}, [], []
    L_main = {}
    for w in s4.WIDTHS:
        log(f'--- w = {w:g} m')
        s = bk.prepare_width(c, w)
        d = bk.supply_distance(c, s)
        require_same_state(out, c, s, d)
        ds = d[s.orig]
        ds.sort()
        stage04 = require_stage04_values(out, s, ds)
        A = s.n_orig * H * H
        L_by = {'pieces': A / (s.banks[0] * 1e3), 'polyline': A / (s.bank_polyline_km * 1e3)}
        L = L_by[BANK_LENGTH]
        if w == MAIN_W:
            L_main = dict(L_by)
        log(f'A = {A / 1e4:.2f} ha; P = {s.bank_polyline_km:.2f} km (polyline), {s.banks[0]:.2f} km (pieces x {bk.STEP_M:g} m); '
            f'L = A/P = {L:.2f} m ({BANK_LENGTH})')

        # exact low-supply share against the distance threshold (the pooled S(d) of Stage 04)
        far = count_far(ds, CURVE_DQ)
        curve += [{'w_m': w, 'd_q_m': float(x), 'low_share': int(n) / s.n_orig, 'low_ha': int(n) * H * H / 1e4,
                   'exp_minus_d_over_L': float(np.exp(-x / L))} for x, n in zip(CURVE_DQ, far)]

        # sweep of the settling velocity
        opts = [('b', L)] + ([('a', L_main[BANK_LENGTH])] if w != MAIN_W else [])
        for opt, Lo in opts:
            LD = np.array([Lo / lam(ws) for ws in W_S_SWEEP])
            mq = mean_q(ds, LD)
            for ws, ld, m in zip(W_S_SWEEP, LD, mq):
                for q in Q_STARS:
                    dq = ld * np.log(1 / q)
                    sweep.append({'w_m': w, 'option': opt, 'w_s_m_per_s': ws, 'q_star': q, 'Lambda': lam(ws),
                                  'L_m': Lo, 'L_D_m': float(ld), 'd_q_m': float(dq),
                                  'low_share': count_far(ds, dq) / s.n_orig, 'mean_q': float(m),
                                  'low_share_exponential_d': float(np.exp(-dq / L)),
                                  'mean_q_exponential_d': float(1 / (1 + L / ld))})
        log(f'curve and sweep done ({len(W_S_SWEEP)} settling velocities, options {", ".join(o for o, _ in opts)})')

        # quick look of 2 Dec: same quantities with L from pieces x 0.25 m
        Lp = L_by['pieces']
        ld_main = Lp / lam(W_S_MAIN)
        quick[f'w{w:g}'] = {
            'low_share_b_pct': [100 * count_far(ds, Lp / lam(ws) * np.log(1 / Q_STAR)) / s.n_orig for ws in W_S],
            'low_share_b_pct_quick_look': list(QUICK_LOOK['low_share_b'][w]),
            'mean_q_b_main': float(mean_q(ds, ld_main)[0]), 'mean_q_b_main_quick_look': QUICK_LOOK['mean_q_b_main'][w]}
        if w != MAIN_W:
            ld3 = L_main['pieces'] / lam(W_S_MAIN)
            quick[f'w{w:g}'].update({
                'low_share_LD_of_main_width_pct': 100 * count_far(ds, ld3 * np.log(1 / Q_STAR)) / s.n_orig,
                'low_share_LD_of_main_width_pct_quick_look': QUICK_LOOK['low_share_5m_LD_of_3m_main']})

        # patches at the named cases
        cls4 = None
        for case in make_cases(w, L, L_main[BANK_LENGTH], a.points):
            row, irows, prows = run_case(c, d, ds, s, case, out)
            metrics.append(row); islands += irows; patches += prows
            log(f'{case.name}: d_q {case.d_q:.1f} m, low {100 * row["low_share"]:.2f} %, '
                f'patches >= 100 m2 {row[f"n_patches_ge_{s4.PATCH_MIN_M2:g}m2"]}, largest {row["largest_patch_ha"]:.1f} ha')
            if case.grid:
                if cls4 is None:
                    cls4 = stage04_classes(d, s)
                v, sizes = compare_with_stage04(c, d, s, case, cls4, out)
                versus04.append(v); by_size += sizes
                log(f'{case.name} against the per-island power law: same low-supply label on '
                    f'{100 * v["same_label"]:.1f} % of the platform, same class on {100 * v["same_class"]:.1f} %')

        widths[f'w{w:g}'] = {
            'islands': s.n_islands, 'cells': s.n_orig, 'platform_ha': A / 1e4,
            'supply_bank_km_polyline': s.bank_polyline_km, 'supply_bank_km_pieces_x_step': s.banks[0],
            'L_m': L, 'L_m_polyline': L_by['polyline'], 'L_m_pieces_x_step': L_by['pieces'],
            'platform_share_farther_than_L': count_far(ds, L) / s.n_orig,
            'max_distance_m': float(ds[-1]), 'stage04_values_reproduced': stage04}
        del d, ds, s, cls4

    s4.write_csv(out / 'metrics.csv', metrics)
    s4.write_csv(out / 'sweep_ws.csv', sweep)
    s4.write_csv(out / 'curve_low_share.csv', curve)
    s4.write_csv(out / 'islands.csv', islands)
    s4.write_csv(out / 'patches.csv', patches)
    s4.write_csv(out / 'stage04_comparison.csv', versus04)
    s4.write_csv(out / 'islands_by_size.csv', by_size)
    summary = {
        'points': a.points,
        'settings': {'delta_m': DELTA_M, 'tide_s': TIDE_S, 'beta': BETA,
                     'w_s_named_m_per_s': [float(f'{ws:.6g}') for ws in W_S],
                     'w_s_main_m_per_s': float(f'{W_S_MAIN:.6g}'), 'q_star': Q_STAR, 'q_stars': list(Q_STARS),
                     'main_width_m': MAIN_W, 'widths_m': list(s4.WIDTHS), 'd_q_grid_m': list(DQ_GRID),
                     'bank_length': BANK_LENGTH, 'cell_m': H, 'connectivity': 8, 'stage04_lambda': s4.LAM,
                     'class_limits_q': list(CLASS_LIMITS), 'island_size_limits_ha': list(SIZE_LIMITS_HA),
                     'w_s_sweep_m_per_s': {'from': float(f'{W_S_SWEEP[0]:.6g}'), 'to': float(f'{W_S_SWEEP[-1]:.6g}'),
                                           'values': len(W_S_SWEEP)},
                     'geometry': str(a.geometry), 'boundaries': str(a.boundaries)},
        'Lambda': {f'{ws:.6g}': lam(ws) for ws in W_S},
        'widths': widths,
        'quick_look_check': {'note': 'L from pieces x 0.25 m, as in the quick look of 2 Dec (1 m grids)', **quick},
        'stage04_check': {'created_utc': check['created_utc'], 'rows_compared': check['tables']['rows_compared'],
                          'grids_compared': check['grids']['compared']},
        'code': [bk.file_record(p) for p in (Path(__file__).resolve(), *bk.GUARDED_CODE)],
        'runtime_s': round(time.time() - t0, 1)}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    log('done')


if __name__ == '__main__':
    main()
