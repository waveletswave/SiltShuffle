"""Stage 07: one basin length for the marsh against the basin length of every cell (3 m network).

Lester et al. (preprint, eq. 7 and Table S1) give the suspended-sediment concentration along a
transect from a channel (x = 0) to the basin divide (x = L):

    Phi / Phi_0 = exp(-x / L_D),   L_D = beta L (delta / T) / w_s,   Lambda = L / L_D

Two readings of L on the mapped network are compared, with d the straight-line distance from a
0.5 m platform cell to the nearest supply bank (the Stage 04 field):

  Single L   one L for the marsh, as in Lester et al.: L = A / P_w, platform area per unit length
             of supply bank (Stage 06). C = exp(-Lambda d / L).
  Local L    every cell has the L of its own transect, measured on the network:
             C = exp(-Lambda d / L_cell). L_cell is never below d, so C is never below
             exp(-Lambda): that floor is set by the model, not found.
             ray (main):  from the nearest supply-bank point, through the cell, straight on to
                          the divide or to the edge of the platform (transects.ray_lengths).
             disc (upper): radius of the largest disc that holds the cell and no supply bank
                          (transects.disc_lengths).

L_cell is calculated on the 1 m grid (every second 0.5 m cell in both directions) and given to
each 0.5 m cell from the sampled cell of its 2 x 2 block (from the nearest sampled platform cell
where that one is not platform). All statistics are over the 0.5 m platform cells, as in Stages
04 to 06. delta = 0.7 m, T = 12.42 h, beta = 3; w_s = 1e-4 m/s (main), 0.5e-4 and 1.5e-4 m/s.

For each reading and settling velocity: mean and percentiles of C, the share of the platform
with C below a level, predicted deposition by distance from the supply banks (the deposition
rate of the preprint is w_s Phi), C on the cells farther than the single L from a supply bank
(all islands, and the islands of at least 100 ha), island means, and 1 m grids.

The run records how the rays end (at the edge of the platform; at a divide, with the other bank
facing the ray or beside it), walks every 298th ray again in small steps with exact look-ups, and
repeats the rays with two other tolerances and with the 5 m rule (ray_ends.csv, ray_checks.csv).

Brad's measure of the channel-to-divide distance is read from the 1 m distance grid: the cells
farther from the supply banks than all eight neighbours (edge cells apart), and the whole divide
line, weighted by its length (transects.strict_peaks, transects.divide_pairs).

Runs only on the state that Stage 05 checked (--check-run, as in Stage 06). Before anything is
written, the Single L values are compared with the committed Stage 06 table, and the Local L
routines, given the single L in every cell, must return the Single L values.

Usage (repo root):
  python SiltShuffle_stage07/local_basin_length.py \
      --geometry results/01_geometry_review/derived_geometry.gpkg \
      --boundaries results/04_boundaries_20261201_local/boundaries.gpkg \
      --check-run results/05_deposition_20261202_local \
      --out results/07_local_basin_length_20261203_local
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGE05 = HERE.parent / 'SiltShuffle_stage05'
STAGE06 = HERE.parent / 'SiltShuffle_stage06'
for _p in (STAGE06, STAGE05, HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import bookkeeping as bk  # noqa: E402  Stage 05 restatement of the Stage 04 setup
import deposition_length as dl  # noqa: E402  Stage 05 parameters, exact counts and run guards
import concentration as c6  # noqa: E402  Stage 06 statistics of C from sorted values
from bookkeeping import s4, wp, log, H, STEP, STEP_M, MARGIN_M  # noqa: E402

import numpy as np  # noqa: E402
import shapely  # noqa: E402

import compare_runs as cr  # noqa: E402  Stage 04 comparison rules
import transects as tr  # noqa: E402

W = dl.MAIN_W                                              # 3 m network only (Brad, 3 Dec)
W_S = tuple(k * 1e-6 for k in (50, 100, 150))              # 0.5, 1.0 and 1.5e-4 m/s
W_S_MAIN = W_S[1]                                          # default of the preprint (Table S1)
MODELS = ('single_L', 'local_L_ray', 'local_L_disc')
C_GRID, C_LEVELS, PERCENTILES = c6.C_GRID, c6.C_LEVELS, c6.PERCENTILES
D_NAMED, D_GRID, DEPOSITION_SHARES = c6.D_NAMED, c6.D_GRID, c6.DEPOSITION_SHARES
L_GRID = np.arange(0.0, 401.0, 5.0)                        # m, for the distribution of L_cell
LARGE_HA = dl.SIZE_LIMITS_HA[-1]                           # islands of at least 100 ha
TOL_OTHER = (0.25, 1.0)                                    # ray tolerance, sensitivity (m); main: tr.TOL_M
FACING_DEG = 90.0                                          # from this angle on, the bank at the end of a ray faces it
ANGLES_DEG = (0.0, 30.0, 60.0, 90.0, 120.0, 150.0, 180.0)
SAMPLE = 50_000                                            # about this many cells in the reference walk
CLASSES_M = (0.0, 5.0, 10.0, 20.0, 50.0, 100.0, 200.0, 400.0)
STAGE06_REPORT = bk.REPO / 'reports' / 'stage06_concentration'
RUN_CODE = [Path(__file__).resolve(), HERE / 'transects.py', STAGE06 / 'concentration.py',
            STAGE05 / 'deposition_length.py', *bk.GUARDED_CODE]


# ----------------------------------------------------------------------------- banks and grids
def supply_pieces(c, s):
    """Midpoint, unit tangent and half length of the supply-bank pieces at this width, in the
    order of the pieces of Stage 05 (the tangents are not kept by Stage 04, so the rings are cut again)."""
    rings = [p.exterior for p in wp.polygon_parts(c.fp.platform)]
    mid, tan, half = tr.bank_frames(rings, STEP_M)
    keep = shapely.contains_xy(c.domain.buffer(MARGIN_M), mid[:, 0], mid[:, 1])
    if not (np.array_equal(mid[keep], c.mid) and np.allclose(2 * half[keep], c.piece_m, rtol=0, atol=1e-12)):
        sys.exit('the bank pieces cut here are not the pieces of Stage 05; nothing calculated.')
    return c.mid[s.src], tan[keep][s.src], half[keep][s.src]


def lengths_on_cells(Lf, orig, d_o):
    """L of every original 0.5 m cell (row by row, the order of d_o = d[orig]): the value of the
    1 m grid `Lf` in the block of the cell, and never below the cell's own distance."""
    out, i = np.empty(d_o.size, dtype=np.float32), 0
    for r0 in range(0, orig.shape[0], s4.ROWS):
        o = orig[r0:r0 + s4.ROWS]
        k = int(np.count_nonzero(o))
        if k:
            np.maximum(tr.upsample(Lf, r0, r0 + o.shape[0], 0, o.shape[1], STEP)[o], d_o[i:i + k], out=out[i:i + k])
            i += k
    return out


def by_island(unit_o, *arrays):
    """The cells of every island, in the order of the island ids: (island id, the arrays on its cells)."""
    for uid in np.flatnonzero(np.bincount(unit_o)):
        m = unit_o == uid
        yield int(uid), [x[m] for x in arrays]


# ----------------------------------------------------------------------------- statistics of C
def case_tables(model, ws, xs, x_by_d, scale, ds, k_far, large_far):
    """Tables of one reading and settling velocity. C = exp(-x / scale) with x = d and
    scale = L_D (Single L), or x = d / L_cell and scale = 1 / Lambda (Local L).
    xs: x sorted; x_by_d: x in the order of the sorted distances ds; k_far: number of cells with
    d <= the single L; large_far: which of the cells beyond it lie on a large island."""
    lam = dl.lam(ws)
    key = {'w_m': W, 'model': model, 'w_s_m_per_s': ws}
    cum = c6.cumulative_C(x_by_d, scale)
    row = {**key, 'main': int(ws == W_S_MAIN), 'Lambda': lam,
           'C_floor': float(np.exp(-lam)) if model != 'single_L' else 0.0,
           'mean_C': float(dl.mean_q(xs, scale)[0])}
    row.update({f'C_p{p:02d}': float(np.exp(-c6.percentile_distance(xs, p) / scale)) for p in PERCENTILES})
    for x, f in zip(C_LEVELS, c6.share_below(xs, scale, C_LEVELS)):
        row[f'share_C_lt_{x:g}'] = float(f)
    area, held = c6.within(ds, cum, D_NAMED)
    for x, a, h in zip(D_NAMED, area, held):
        row[f'area_share_within_{x:g}m'] = float(a)
        row[f'deposition_share_within_{x:g}m'] = float(h)
    for share in DEPOSITION_SHARES:
        dist = c6.distance_holding(ds, cum, share)
        row[f'd_holding_{100 * share:g}pct_of_deposition_m'] = dist
        row[f'area_share_holding_{100 * share:g}pct_of_deposition'] = float(c6.within(ds, cum, dist)[0][0])
    # the cells farther than the single L from a supply bank
    n = ds.size
    far = np.exp(-x_by_d[k_far:].astype(np.float64) / scale)
    row.update({'area_share_beyond_L': (n - k_far) / n,
                'deposition_share_beyond_L': float(1.0 - (cum[k_far - 1] if k_far else 0.0) / cum[-1]),
                'mean_C_beyond_L': float(far.mean()), 'median_C_beyond_L': float(np.median(far)),
                'area_share_beyond_L_large_islands': float(large_far.sum() / n),
                'mean_C_beyond_L_large_islands': float(far[large_far].mean()),
                'median_C_beyond_L_large_islands': float(np.median(far[large_far]))})
    distribution = [{**key, 'C': float(x), 'share_below': float(f)}
                    for x, f in zip(C_GRID, c6.share_below(xs, scale, C_GRID))]
    area, held = c6.within(ds, cum, D_GRID)
    deposition = [{**key, 'd_m': float(x), 'area_share_within': float(a), 'deposition_share_within': float(h)}
                  for x, a, h in zip(D_GRID, area, held)]
    return row, distribution, deposition


def island_row(model, ws, uid, x, scale, L=None):
    """Mean and median C of one island (x of its cells; their L for the Local readings)."""
    C = np.exp(-x.astype(np.float64) / scale)
    row = {'w_m': W, 'model': model, 'w_s_m_per_s': ws, 'island': uid, 'area_ha': x.size * H * H / 1e4,
           'cells': int(x.size), 'mean_C': float(C.mean()), 'median_C': float(np.median(C))}
    if L is not None:
        row.update({'mean_L_m': float(L.mean(dtype=np.float64)), 'median_L_m': float(np.median(L))})
    return row


def length_stats(name, Lc, L_single):
    """Distribution of L_cell over the platform (area-weighted: every cell counts once)."""
    Ls = np.sort(Lc)
    row = {'w_m': W, 'model': name, 'mean_L_m': float(Ls.mean(dtype=np.float64)),
           'harmonic_mean_L_m': float(Ls.size / (1.0 / Ls.astype(np.float64)).sum()),
           'share_L_gt_single_L': dl.count_far(Ls, L_single) / Ls.size, 'max_L_m': float(Ls[-1])}
    row.update({f'L_p{p:02d}_m': float(Ls[-(-p * Ls.size // 100) - 1]) for p in PERCENTILES})    # p % of the cells at or below
    dist = [{'w_m': W, 'model': name, 'L_m': float(x), 'share_below': 1.0 - dl.count_far(Ls, x) / Ls.size}
            for x in L_GRID]
    return row, dist


# ----------------------------------------------------------------------------- rays and divide
BESIDE = 3                                                 # code in the ray-end grid, beside tr.DIVIDE and tr.EDGE


def ray_end_rows(L, why, angle):
    """Where the rays of the 1 m platform cells end: at the edge of the platform, or at a divide,
    by the angle at which the other bank is met (transects._facing)."""
    def row(name, m):
        return {'w_m': W, 'end': name, 'share_of_cells': float(m.mean()),
                'mean_L_m': float(L[m].mean(dtype=np.float64)) if m.any() else float('nan'),
                'median_L_m': float(np.median(L[m])) if m.any() else float('nan')}
    at_divide = why == tr.DIVIDE
    rows = [row('edge of the platform', why == tr.EDGE), row('divide', at_divide),
            row(f'divide, other bank beside the ray (below {FACING_DEG:g} deg)', at_divide & (angle < FACING_DEG)),
            row(f'divide, other bank facing the ray ({FACING_DEG:g} deg or more)', at_divide & (angle >= FACING_DEG))]
    for lo, hi in zip(ANGLES_DEG[:-1], ANGLES_DEG[1:]):
        last = hi == ANGLES_DEG[-1]
        rows.append(row(f'divide, {lo:g} to {hi:g} deg', at_divide & (angle >= lo) & ((angle <= hi) if last else (angle < hi))))
    return rows


def summary_row(name, values, weights=None, unit='cells'):
    """Mean, quantiles and maximum of the distances `values` (weighted by `weights` where given)."""
    q = (0.10, 0.25, 0.50, 0.75, 0.90)
    if weights is None:
        v = np.sort(values.astype(np.float64))
        qs = v[np.minimum((np.asarray(q) * v.size).astype(int), v.size - 1)]
        size, mean = float(v.size), float(v.mean())
    else:
        qs = tr.weighted_quantiles(values, weights, q)
        size, mean = float(weights.sum() / 1e3), float((values * weights).sum() / weights.sum())
    row = {'w_m': W, 'measure': name, 'unit': unit, 'size': size, 'mean_m': mean}
    row.update({f'p{int(100 * a):02d}_m': float(b) for a, b in zip(q, qs)})
    row['max_m'] = float(values.max())
    return row


def class_rows(name, values, weights=None):
    w = np.ones(values.size) if weights is None else weights
    tot = np.histogram(values, bins=CLASSES_M, weights=w)[0]
    return [{'w_m': W, 'measure': name, 'from_m': a, 'to_m': b, 'share': float(t / w.sum())}
            for a, b, t in zip(CLASSES_M[:-1], CLASSES_M[1:], tot)]


# ----------------------------------------------------------------------------- Stage 06 regression
def stage06_differences(rows06, committed):
    """The Single L rows built with the Stage 06 routine against the committed Stage 06 table
    (3 m network, option (b)). Returns the number of values compared and the differences."""
    ref = {round(float(r['w_s_m_per_s']) * 1e6): r for r in committed
           if float(r['w_m']) == W and r['option'] == 'b'}
    n, bad = 0, []
    for row in rows06:
        r = ref.get(round(row['w_s_m_per_s'] * 1e6))
        if r is None:
            bad.append(f"w_s = {row['w_s_m_per_s']:.6g}: not in the Stage 06 table")
            continue
        for k, v in row.items():
            if k in ('w_m', 'option', 'w_s_m_per_s'):
                continue
            n += 1
            if not cr.same(r[k], f'{v:.6g}' if isinstance(v, float) else v):
                bad.append(f"w_s = {row['w_s_m_per_s']:.6g}, {k}: {v:.6g} here, {r[k]} in Stage 06")
    return n, bad


# ----------------------------------------------------------------------------- main
def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--geometry', required=True)
    ap.add_argument('--layer', default=bk.LAYER)
    ap.add_argument('--boundaries', required=True)
    ap.add_argument('--check-run', required=True, help='Stage 05 run folder with stage04_check.json and its 1 m grids')
    ap.add_argument('--stage06-report', default=str(STAGE06_REPORT))
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    t0 = time.time()
    out, check_run, report = Path(a.out), Path(a.check_run), Path(a.stage06_report)
    if not (check_run / dl.CHECK_NAME).exists():
        sys.exit(f'{check_run / dl.CHECK_NAME} not found: --check-run must be a Stage 05 run folder in which '
                 'check_stage04.py passed.')
    if not (report / 'metrics.csv').exists():
        sys.exit(f'{report / "metrics.csv"} not found: the committed Stage 06 table is needed for the regression.')
    check = dl.require_check(check_run, a.geometry, a.boundaries, a.layer)
    log(f'Stage 04 check of {check["created_utc"]} in {bk.rel(check_run)} covers this run')

    # ---- the state of Stages 04 to 06 at 3 m
    c = bk.load_common(a.geometry, a.boundaries, a.layer)
    s = bk.prepare_width(c, W)
    c.orig_all = c.dmask = None                  # not needed again; the run holds 0.5 m grids only while it must
    d = bk.supply_distance(c, s)
    dl.require_same_state(check_run, c, s, d)
    d_o = d[s.orig]
    order = np.argsort(d_o, kind='stable').astype(np.int32)
    ds = d_o[order]
    dl.require_stage04_values(check_run, s, ds)
    n = ds.size
    A = s.n_orig * H * H
    L_single = A / ({'pieces': s.banks[0], 'polyline': s.bank_polyline_km}[dl.BANK_LENGTH] * 1e3)
    log(f'A = {A / 1e4:.2f} ha; P = {s.bank_polyline_km:.2f} km (polyline); single L = A/P = {L_single:.2f} m')

    rows06 = [c6.case_tables(ds, [], W, 'b', ws, L_single, L_single)[0] for ws in dl.W_S]
    n06, bad = stage06_differences(rows06, cr.rows(report / 'metrics.csv'))
    if bad:
        sys.exit('Stage 06 values are not reproduced; nothing written:\n  ' + '\n  '.join(bad))
    log(f'Stage 06: {n06} values of the 3 m network at w_s = '
        f'{", ".join(f"{ws * 1e4:g}e-4" for ws in dl.W_S)} m/s reproduced')

    unit_o = s.unit[s.orig]
    k_far = n - dl.count_far(ds, L_single)
    large_far = (np.bincount(unit_o)[unit_o] * H * H / 1e4 >= LARGE_HA)[order][k_far:]
    log(f'{100 * (n - k_far) / n:.2f} % of the platform is farther than the single L from a supply bank; '
        f'{100 * large_far.sum() / n:.2f} % on islands of at least {LARGE_HA:g} ha')

    # ---- 1 m grid: supply-bank pieces, rays, discs, divide
    g = STEP * H
    frame = tr.Frame(c.T.c + 0.5 * H, c.T.f - 0.5 * H, g)
    valid = np.ascontiguousarray((s.orig | s.filled)[::STEP, ::STEP])
    orig1 = np.ascontiguousarray(s.orig[::STEP, ::STEP])
    d1 = np.ascontiguousarray(d[::STEP, ::STEP])
    unit1 = np.ascontiguousarray(s.unit[::STEP, ::STEP])
    boxes1 = {uid: (r0 // STEP, -(-r1 // STEP), c0 // STEP, -(-c1 // STEP)) for uid, (r0, r1, c0, c1) in s.boxes.items()}
    n_islands, n_orig, bank_km, orig = s.n_islands, s.n_orig, s.bank_polyline_km, s.orig
    mid, tan, half = supply_pieces(c, s)
    del d, s
    idx, dist = tr.nearest_piece(valid, frame, mid)
    if not np.array_equal(dist, d1, equal_nan=True):
        sys.exit('the distances to the supply-bank pieces on the 1 m grid are not those of Stage 04; nothing calculated.')
    del dist
    n1 = int(orig1.sum())
    log(f'1 m grid: {int(valid.sum()):,} platform cells ({n1:,} original); {len(mid):,} supply-bank pieces')

    L_ray, why, angle = tr.ray_lengths(valid, frame, idx, mid, tan, half)
    ended = {name: int(np.count_nonzero(why[orig1] == code))
             for name, code in (('divide', tr.DIVIDE), ('edge', tr.EDGE), ('unfinished', tr.UNFINISHED))}
    if ended['unfinished'] or ended['divide'] + ended['edge'] != n1:
        sys.exit(f'rays without an end: {ended}; nothing written.')
    np.fmax(L_ray, d1, out=L_ray)
    ray_ends = ray_end_rows(L_ray[orig1], why[orig1], angle[orig1])
    beside = (why == tr.DIVIDE) & (angle < FACING_DEG)
    why[beside] = BESIDE                         # in the grid: 1 divide with the other bank facing the ray, 2 edge, 3 beside
    share_beside = float(np.count_nonzero(beside[orig1]) / n1)
    del angle, beside
    log(f'rays: {100 * ended["divide"] / n1:.2f} % end at a divide ({100 * share_beside:.2f} % where the other bank lies '
        f'beside the ray), {100 * ended["edge"] / n1:.2f} % at the edge of the platform')

    L_disc = tr.disc_lengths(d1, unit1, boxes1, g)
    del unit1
    below = float(np.count_nonzero(L_disc[orig1] < L_ray[orig1] - tr.TOL_M) / n1)
    log(f'discs: radius below the ray length less {tr.TOL_M:g} m on {100 * below:.3f} % of the 1 m cells')

    # ray checks: the reference walk on every k-th original cell, the 5 m rule, other tolerances
    lam_main = dl.lam(W_S_MAIN)
    rr, cc = np.nonzero(orig1)
    pick = np.arange(0, rr.size, max(rr.size // SAMPLE, 1))
    r, cs_ = rr[pick], cc[pick]
    del rr, cc
    d_s = d1[r, cs_].astype(np.float64)

    def conc(L, dd):
        C = np.exp(-lam_main * dd / np.maximum(L, dd))
        return float(C.mean()), float(np.median(C))

    L_fast = L_ray[r, cs_].astype(np.float64)
    checks = []
    for rule in ('nearer', 'jump'):
        Lp = tr.ray_lengths_plain(valid, frame, mid, tan, half, r, cs_, rule=rule)[0]
        Lp = np.maximum(Lp, d_s)
        gap = np.abs(Lp - L_fast)
        checks.append({'check': 'reference walk, same rule' if rule == 'nearer' else f'reference walk, {tr.JUMP_M:g} m rule',
                       'cells': int(pick.size), 'mean_C': conc(Lp, d_s)[0], 'median_C': conc(Lp, d_s)[1],
                       'mean_C_main_same_cells': conc(L_fast, d_s)[0], 'median_C_main_same_cells': conc(L_fast, d_s)[1],
                       'mean_L_m': float(Lp.mean()), 'mean_L_main_same_cells_m': float(L_fast.mean()),
                       'share_within_0.5m_of_main': float((gap <= 0.5).mean()),
                       'p99_abs_difference_m': float(np.percentile(gap, 99))})
        log(f'{checks[-1]["check"]} on {pick.size:,} cells: mean C {checks[-1]["mean_C"]:.4f} '
            f'(main rule on the same cells {checks[-1]["mean_C_main_same_cells"]:.4f}); '
            f'L within 0.5 m on {100 * checks[-1]["share_within_0.5m_of_main"]:.2f} %')
    d1o = d1[orig1].astype(np.float64)
    main1 = conc(L_ray[orig1].astype(np.float64), d1o)
    for tol in TOL_OTHER:
        Lt = tr.ray_lengths(valid, frame, idx, mid, tan, half, tol=tol)[0]
        Lt = np.maximum(Lt[orig1].astype(np.float64), d1o)
        m_, med_ = conc(Lt, d1o)
        checks.append({'check': f'tolerance {tol:g} m', 'cells': n1, 'mean_C': m_, 'median_C': med_,
                       'mean_C_main_same_cells': main1[0], 'median_C_main_same_cells': main1[1],
                       'mean_L_m': float(Lt.mean()), 'mean_L_main_same_cells_m': float(L_ray[orig1].mean(dtype=np.float64))})
        log(f'tolerance {tol:g} m: mean C {m_:.4f}, median {med_:.4f} (main, {tr.TOL_M:g} m: {main1[0]:.4f}, {main1[1]:.4f})')
        del Lt
    checks.append({'check': f'disc radius below ray length less {tr.TOL_M:g} m', 'cells': n1, 'share_of_cells': below})
    del d1o

    # divide: Brad's cells and the whole line
    peak, inner = tr.strict_peaks(d1)
    v_div, w_div, a_div, on_div = tr.divide_pairs(d1, idx, mid, frame)
    face = a_div >= FACING_DEG
    divide = [summary_row('peaks, all', d1[peak]), summary_row('peaks, interior', d1[inner]),
              summary_row('peaks, at the edge', d1[peak & ~inner]),
              summary_row('divide line', v_div, w_div, unit='km'),
              summary_row('divide line, banks facing each other', v_div[face], w_div[face], unit='km')]
    divide_classes = (class_rows('peaks, all', d1[peak]) + class_rows('peaks, interior', d1[inner])
                      + class_rows('divide line', v_div, w_div)
                      + class_rows('divide line, banks facing each other', v_div[face], w_div[face]))
    for row in divide:
        row['ratio_to_single_L'] = row['mean_m'] / L_single
    log(f'peaks: {int(peak.sum()):,} ({int(inner.sum()):,} interior), mean {divide[0]["mean_m"]:.1f} m '
        f'(interior {divide[1]["mean_m"]:.1f} m); divide line {divide[3]["size"]:.1f} km, '
        f'length-weighted mean {divide[3]["mean_m"]:.1f} m, median {divide[3]["p50_m"]:.1f} m; between banks that face '
        f'each other {divide[4]["size"]:.1f} km, mean {divide[4]["mean_m"]:.1f} m; single L {L_single:.1f} m')
    marks = np.zeros(d1.shape, dtype=np.uint8)
    marks[on_div] = 1
    marks[peak & ~inner] = 2
    marks[inner] = 3
    del idx, on_div, peak, inner, v_div, w_div, a_div, face

    # ---- to the 0.5 m cells: x = d (Single L) or d / L_cell (Local L), sorted and in the order of the distances
    fields, lengths, length_dist, island = {'single_L': (ds, ds)}, [], [], {}
    for ws in W_S:
        island['single_L', ws] = [island_row('single_L', ws, uid, x, L_single / dl.lam(ws)) for uid, (x,) in by_island(unit_o, d_o)]
    for name, L1 in (('local_L_ray', L_ray), ('local_L_disc', L_disc)):
        Lc = lengths_on_cells(tr.fill_nearest(L1, valid), orig, d_o)
        row, dist = length_stats(name, Lc, L_single)
        lengths.append(row)
        length_dist += dist
        x = d_o / Lc
        fields[name] = (np.sort(x), x[order])
        for ws in W_S:
            island[name, ws] = [island_row(name, ws, uid, xi, 1.0 / dl.lam(ws), Li) for uid, (xi, Li) in by_island(unit_o, x, Lc)]
        log(f'{name}: L mean {row["mean_L_m"]:.1f} m, median {row["L_p50_m"]:.1f} m, harmonic mean '
            f'{row["harmonic_mean_L_m"]:.1f} m; above the single L on {100 * row["share_L_gt_single_L"]:.1f} % of the platform')
        del Lc, x
    # the Local L routines with the single L in every cell must give the Single L values
    x = d_o / np.float32(L_single)
    same_as_single = (np.sort(x), x[order])
    del x, d_o, order, unit_o, orig

    metrics, distribution, deposition, islands, by_size, n_twin = [], [], [], [], [], 0
    for ws in W_S:
        lam = dl.lam(ws)
        for model in MODELS:
            xs, x_by_d = fields[model]
            scale = L_single / lam if model == 'single_L' else 1.0 / lam
            row, dist, depo = case_tables(model, ws, xs, x_by_d, scale, ds, k_far, large_far)
            metrics.append(row); distribution += dist; deposition += depo; islands += island[model, ws]
            by_size += c6.size_rows(island[model, ws], n, {'w_m': W, 'model': model, 'w_s_m_per_s': ws})
            log(f'{model}, w_s {ws * 1e4:.1f}e-4: mean C {row["mean_C"]:.3f}, median {row["C_p50"]:.3f}, '
                f'C < 0.2 on {100 * row["share_C_lt_0.2"]:.1f} %, beyond the single L: mean {row["mean_C_beyond_L"]:.3f} '
                f'(large islands {row["mean_C_beyond_L_large_islands"]:.3f})')
        single = next(r_ for r_ in metrics if r_['model'] == 'single_L' and r_['w_s_m_per_s'] == ws)
        twin = case_tables('single_L', ws, *same_as_single, 1.0 / lam, ds, k_far, large_far)[0]
        pairs = [(k, twin[k], v) for k, v in single.items() if isinstance(v, float)]
        if ws == dl.W_S[0]:                      # and the Single L row is the row of the Stage 06 routine
            pairs += [(k, v, single[k]) for k, v in rows06[0].items() if k in single and isinstance(v, float)]
        n_twin += len(pairs)
        bad = [f'{k}: {u:.6g} against {v:.6g}' for k, u, v in pairs if not cr.same(f'{u:.6g}', f'{v:.6g}')]
        if bad:
            sys.exit('the Local L routines with a uniform L, or the Stage 06 routine, do not return the Single L '
                     f'values at w_s = {ws:.6g}; nothing written:\n  ' + '\n  '.join(bad))
    log(f'Local L routines with a uniform L: {n_twin} Single L values returned')
    del same_as_single, fields

    # ---- write
    out.mkdir(parents=True, exist_ok=True)
    L_D = L_single / lam_main
    with np.errstate(invalid='ignore'):
        grids = (('C_single', np.exp(-d1 / np.float32(L_D))),
                 ('C_local_ray', np.exp(-np.float32(lam_main) * d1 / L_ray)),
                 ('C_local_disc', np.exp(-np.float32(lam_main) * d1 / L_disc)),
                 ('L_ray_m', L_ray), ('L_disc_m', L_disc))
    for name, grid in grids:
        grid = grid.astype(np.float32)
        grid[~valid] = np.nan
        s4.write_tif(out / f'grid_w{W:g}_{name}.tif', grid, c.T, np.nan)
    s4.write_tif(out / f'grid_w{W:g}_ray_end.tif', why, c.T, 0)
    s4.write_tif(out / f'grid_w{W:g}_divide.tif', marks, c.T, 0)
    s4.write_csv(out / 'metrics.csv', metrics)
    s4.write_csv(out / 'distribution.csv', distribution)
    s4.write_csv(out / 'deposition_by_distance.csv', deposition)
    s4.write_csv(out / 'islands.csv', islands)
    s4.write_csv(out / 'islands_by_size.csv', by_size)
    s4.write_csv(out / 'basin_length.csv', lengths)
    s4.write_csv(out / 'basin_length_distribution.csv', length_dist)
    s4.write_csv(out / 'divide.csv', divide)
    s4.write_csv(out / 'divide_classes.csv', divide_classes)
    s4.write_csv(out / 'ray_ends.csv', ray_ends)
    s4.write_csv(out / 'ray_checks.csv', checks)
    summary = {
        'settings': {'delta_m': dl.DELTA_M, 'tide_s': dl.TIDE_S, 'beta': dl.BETA, 'width_m': W,
                     'w_s_m_per_s': [float(f'{ws:.6g}') for ws in W_S], 'w_s_main_m_per_s': float(f'{W_S_MAIN:.6g}'),
                     'bank_length': dl.BANK_LENGTH, 'cell_m': H, 'length_grid_m': g,
                     'ray_tolerance_m': tr.TOL_M, 'ray_resolution_m': tr.RESOLUTION_M, 'divide_jump_m': tr.JUMP_M,
                     'disc_class_ratio': tr.DISC_RATIO, 'disc_class_steps_m': [list(x) for x in tr.DISC_STEPS],
                     'disc_reach_allowance_cells': tr.DISC_ALLOW, 'large_island_ha': LARGE_HA,
                     'C_levels': list(C_LEVELS), 'percentiles': list(PERCENTILES), 'distances_m': list(D_NAMED),
                     'deposition_shares': list(DEPOSITION_SHARES), 'island_size_limits_ha': list(dl.SIZE_LIMITS_HA),
                     'geometry': str(a.geometry), 'boundaries': str(a.boundaries), 'check_run': bk.rel(check_run)},
        'Lambda': {f'{ws:.6g}': dl.lam(ws) for ws in W_S},
        'C_floor': {f'{ws:.6g}': float(np.exp(-dl.lam(ws))) for ws in W_S},
        'platform': {'islands': n_islands, 'cells': n_orig, 'platform_ha': A / 1e4,
                     'supply_bank_km_polyline': bank_km, 'single_L_m': L_single,
                     'L_D_single_main_m': L_D, 'cells_1m': n1, 'supply_bank_pieces': int(len(mid)),
                     'share_beyond_single_L': (n - k_far) / n, 'share_beyond_single_L_large_islands': float(large_far.sum() / n)},
        'rays': {'end_at_divide': ended['divide'] / n1, 'end_at_edge': ended['edge'] / n1,
                 'end_at_divide_other_bank_beside': share_beside, 'facing_from_deg': FACING_DEG},
        'stage04_check': {'created_utc': check['created_utc'], 'rows_compared': check['tables']['rows_compared'],
                          'grids_compared': check['grids']['compared']},
        'stage06_regression': {'table': bk.file_record(report / 'metrics.csv'), 'values_compared': n06,
                               'relative_tolerance': cr.REL, 'differences': 0},
        'uniform_L_check': {'values_compared': n_twin, 'relative_tolerance': cr.REL, 'differences': 0},
        'code': [bk.file_record(p) for p in RUN_CODE],
        'runtime_s': round(time.time() - t0, 1)}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2) + '\n')
    log('done')


if __name__ == '__main__':
    main()
