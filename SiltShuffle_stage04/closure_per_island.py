"""Stage 04, step 2: per-island sediment-supply closure, northern North Inlet.

For each width w (3 m main, 5 m sensitivity), on 0.5 m cells of the mapped
platform inside the analysis domain (complete islands, Stage 04 step 1):

1. Supply banks: original exterior-ring pieces (<= 0.25 m) whose midpoints lie
   within 0.5 m of the exterior rings of the platform pruned at w, minus pieces
   inside `non_source`. Interior rings (mapped ponds, wide water bodies kept by
   the 3w rule) are not sources.
2. d = straight-line distance from each cell centre to the nearest supply bank.
3. Islands = connected parts of the pruned platform; removed creeks and filled
   remnants are part of their island ("filled" cells).
4. Per island: S = share of the island's original platform cells farther than
   d (strict exceedance); q = S ** Lambda. Filled cells take q from the same S
   (for connectivity only; they never enter areas or means).
5. Low supply: q < q*. Patches: 8-connected over original + filled cells.
   Areas count original platform cells only.

Comparisons: pooled S over the whole domain; unbridged (filled cells do not
connect patches); wide water bodies counted as sources.

Invariants checked (they hold for any geometry): mean q = 1/(Lambda+1) and
low-supply fraction = q* ** (1/Lambda), per island and domain-wide.

Lambda and q* enter the low-supply mask only through s* = q* ** (1/Lambda):
low supply = the s* of each island farthest from its supply banks. The
sensitivity rows vary s* (S_STARS). Absolute remoteness (area farther than
50/100/200 m from any supply bank) does not depend on the closure.

--grids writes 1 m GeoTIFFs per width (distance, q, patch id, island id) for
the figures (plot_closure.py) and for QGIS.

Usage (repo root, after make_boundaries.py):
  python SiltShuffle_stage04/closure_per_island.py \
      --geometry results/01_geometry_review/derived_geometry.gpkg \
      --boundaries results/04_boundaries_20261201/boundaries.gpkg \
      --out results/04_closure_20261201_local
"""
from __future__ import annotations

import os
for _k in ('PROJ_LIB', 'PROJ_DATA'):        # a Homebrew PROJ breaks the rasterio/fiona wheels
    if 'homebrew' in os.environ.get(_k, ''):
        os.environ.pop(_k)

import argparse
import csv
import json
import sys
import time
from pathlib import Path

import numpy as np
import shapely
from scipy import ndimage
from scipy.spatial import cKDTree

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'SiltShuffle_stage03'))
sys.path.insert(0, str(HERE))
import width_pruning as wp  # noqa: E402
from make_boundaries import ring_midpoints, STEP_M, MARGIN_M  # noqa: E402

LAM = 3.0
Q_STAR = 0.1
H = 0.5
WIDTHS = (3.0, 5.0)
FILL_FACTOR = 3.0
PATCH_MIN_M2 = 100.0
S_STARS = (0.2, 0.3, 0.4, 0.5, 0.6)      # sensitivity: low-supply fraction of each island
D_LIMITS = (50.0, 100.0, 200.0)          # absolute remoteness, m
EIGHT = np.ones((3, 3), dtype=bool)
T0 = time.time()


def log(msg):
    print(f'[{time.time() - T0:6.0f} s] {msg}', flush=True)


# ----------------------------------------------------------------------------- inputs
def read_layer(gpkg, layer):
    import fiona
    with fiona.open(gpkg, layer=layer) as src:
        return [(shapely.geometry.shape(f['geometry']), dict(f['properties'])) for f in src]


def make_grid(domain, h=H):
    from rasterio.transform import from_origin
    x0, y0, x1, y1 = domain.bounds
    x0, y1 = np.floor(x0 / h) * h - h, np.ceil(y1 / h) * h + h
    W = int(np.ceil((x1 - x0) / h)) + 2
    N = int(np.ceil((y1 - y0) / h)) + 2
    return from_origin(x0, y1, h, h), (N, W)


def burn(shapes, T, shape, dtype='uint8'):
    from rasterio.features import rasterize
    return rasterize(shapes, out_shape=shape, transform=T, fill=0, dtype=dtype)


def segments(rings):
    out = []
    for r in rings:
        xy = np.asarray(r.coords)[:, :2]
        s = np.stack([xy[:-1], xy[1:]], axis=1)
        out.append(s[np.any(s[:, 0] != s[:, 1], axis=1)])
    return shapely.linestrings(np.concatenate(out))


def near(points, rings, dist=0.5):
    tree = shapely.STRtree(segments(rings))
    idx = tree.query(shapely.points(points), predicate='dwithin', distance=dist)
    ok = np.zeros(len(points), bool)
    ok[np.unique(idx[0])] = True
    return ok


# ----------------------------------------------------------------------------- core
# Memory: one float32 distance grid, one int16 island grid and a few boolean
# grids at 0.5 m (about 3 GB for the full domain); q is kept per island window
# and as a 2 m subsample for the maps only.
STEP = 2                                     # 0.5 m x 2 = 1 m subsample for maps and grids
ROWS = 1500                                  # row block for streamed passes


def cell_distances(tree, orig, filled, T, out=None):
    """Nearest-bank distance for every original/filled cell (float32, NaN elsewhere).
    With `out`, take the minimum with the distances already in `out` (in place)."""
    d = np.full(orig.shape, np.nan, dtype=np.float32) if out is None else out
    h = T.a
    for r0 in range(0, orig.shape[0], ROWS):
        v = orig[r0:r0 + ROWS] | filled[r0:r0 + ROWS]
        rr, cc = np.nonzero(v)
        if rr.size == 0:
            continue
        x = T.c + (cc + 0.5) * h
        y = T.f - (r0 + rr + 0.5) * h
        dist, _ = tree.query(np.column_stack([x, y]), workers=-1)
        blk = d[r0:r0 + ROWS]
        blk[rr, cc] = dist if out is None else np.fmin(blk[rr, cc], dist)
    return d


def _subsample_into(qsub, qwin, r0, c0):
    i0, j0 = (-r0) % STEP, (-c0) % STEP
    sub = qwin[i0::STEP, j0::STEP]
    R0, C0 = (r0 + i0) // STEP, (c0 + j0) // STEP
    tgt = qsub[R0:R0 + sub.shape[0], C0:C0 + sub.shape[1]]
    m = np.isfinite(sub[:tgt.shape[0], :tgt.shape[1]])
    tgt[m] = sub[:tgt.shape[0], :tgt.shape[1]][m]


def island_closure(d, unit, orig, filled, boxes, lam=LAM, q_stars=(Q_STAR,), keep_sub=True):
    """Whole-island S and q. Returns one low-supply grid per q* (first = main),
    a 1 m q subsample, per-island rows and domain totals (original cells only)."""
    lows = [np.zeros(d.shape, dtype=bool) for _ in q_stars]
    qsub = np.full((-(-d.shape[0] // STEP), -(-d.shape[1] // STEP)), np.nan, dtype=np.float32) if keep_sub else None
    rows, qsum, dsum, n_all, n_low = [], 0.0, 0.0, 0, 0
    far = np.zeros(len(D_LIMITS), dtype=np.int64)
    q_star = q_stars[0]
    for uid, (r0, r1, c0, c1) in boxes.items():
        u = unit[r0:r1, c0:c1] == uid
        o = u & orig[r0:r1, c0:c1]
        f = u & filled[r0:r1, c0:c1]
        dw = d[r0:r1, c0:c1]
        do = dw[o].astype(np.float64)
        n = do.size
        if n == 0:
            continue
        srt = np.sort(do)
        qo = ((n - np.searchsorted(srt, do, side='right')) / n) ** lam
        qwin = np.full(dw.shape, np.nan, dtype=np.float32)
        qwin[o] = qo
        if f.any():
            qwin[f] = ((n - np.searchsorted(srt, dw[f].astype(np.float64), side='right')) / n) ** lam
        for lw_all, qs in zip(lows, q_stars):
            lw = lw_all[r0:r1, c0:c1]
            lw |= qwin < qs
        if keep_sub:
            _subsample_into(qsub, qwin, r0, c0)
        lo = qo < q_star
        far += np.array([np.count_nonzero(do > x) for x in D_LIMITS])
        rows.append({'island': uid, 'area_ha': n * H * H / 1e4, 'cells': n,
                     'mean_q': float(qo.mean()), 'low_fraction': float(lo.mean()),
                     'd_star_m': float(do[lo].min()) if lo.any() else np.nan,
                     'mean_d_m': float(do.mean()), 'max_d_m': float(do.max())})
        qsum += float(qo.sum()); dsum += float(do.sum()); n_all += n; n_low += int(lo.sum())
    tot = {'mean_q': qsum / n_all, 'low_fraction': n_low / n_all, 'mean_d_m': dsum / n_all}
    tot.update({f'area_d_gt_{x:g}m_ha': float(k * H * H / 1e4) for x, k in zip(D_LIMITS, far)})
    return lows, qsub, rows, tot


def pooled_closure(d, orig, filled, lam=LAM, q_star=Q_STAR):
    """One S for all original cells of the domain."""
    srt = np.sort(d[orig])
    n = srt.size
    low = np.zeros(d.shape, dtype=bool)
    qsum, n_low, dstar = 0.0, 0, np.inf
    for r0 in range(0, d.shape[0], ROWS):
        o, f = orig[r0:r0 + ROWS], filled[r0:r0 + ROWS]
        v = o | f
        if not v.any():
            continue
        dv = d[r0:r0 + ROWS][v]
        qv = ((n - np.searchsorted(srt, dv, side='right')) / n) ** lam
        lb = low[r0:r0 + ROWS]
        lb[v] = qv < q_star
        ov = o[v]
        qo, do = qv[ov], dv[ov]
        qsum += float(qo.sum())
        lo = qo < q_star
        n_low += int(lo.sum())
        if lo.any():
            dstar = min(dstar, float(do[lo].min()))
    return low, {'mean_q': qsum / n, 'low_fraction': n_low / n, 'd_star': dstar}


def patch_stats(low, orig, unit=None, boxes=None, keep_labels=False):
    """8-connected patches; areas count original cells only. Returns areas (desc),
    summary, a 1 m mask of the largest patch, and optionally per-island structure
    and a 1 m label grid."""
    labels, count = ndimage.label(low, structure=EIGHT)
    if count == 0:
        return np.empty(0), {}, None, {}
    counts = np.zeros(count + 1, dtype=np.int64)
    for r0 in range(0, low.shape[0], ROWS):
        counts += np.bincount(labels[r0:r0 + ROWS][orig[r0:r0 + ROWS]], minlength=count + 1)
    areas = counts[1:] * H * H
    order = np.argsort(areas, kind='stable')[::-1]
    a = areas[order]
    a = a[a > 0]
    tot = float(a.sum())
    big = labels[::STEP, ::STEP] == int(order[0] + 1)
    extra = {}
    if unit is not None:
        per = {}
        for uid, (r0, r1, c0, c1) in boxes.items():
            m = (unit[r0:r1, c0:c1] == uid) & orig[r0:r1, c0:c1]
            lb = labels[r0:r1, c0:c1][m]
            lb = lb[lb > 0]
            if lb.size == 0:
                per[uid] = (0, np.nan)
                continue
            c = np.bincount(lb)
            c = c[c > 0]
            per[uid] = (int(c.size), float(c.max() / c.sum()))
        extra['per_island'] = per
    if keep_labels:
        rank = np.zeros(count + 1, dtype=np.int32)
        rank[order + 1] = np.arange(1, count + 1, dtype=np.int32)   # 1 = largest patch
        extra['rank_sub'] = rank[labels[::STEP, ::STEP]]
    del labels
    return a, {
        'n_patches': int(a.size),
        f'n_patches_ge_{PATCH_MIN_M2:g}m2': int(np.count_nonzero(a >= PATCH_MIN_M2)),
        'largest_patch_m2': float(a[0]),
        'largest_patch_share': float(a[0] / tot),
        'top10_share': float(a[:10].sum() / tot),
        'effective_mesh_m2': float((a ** 2).sum() / tot),
    }, big, extra


def summarize(name, w, totals, orig_cells, pstats, banks, island_rows=None, pooled_dstar=None, q_star=Q_STAR):
    row = {'w_m': w, 'variant': name, 'q_star': q_star, 's_star': q_star ** (1 / LAM),
           'platform_ha': orig_cells * H * H / 1e4,
           'supply_bank_km': banks[0], 'supply_bank_km_within_margin': banks[1],
           'mean_q': totals['mean_q'], 'mean_q_expected': 1 / (LAM + 1),
           'low_fraction': totals['low_fraction'], 'low_fraction_expected': q_star ** (1 / LAM),
           'mean_d_m': totals['mean_d_m']}
    row.update({k: v for k, v in totals.items() if k.startswith('area_d_gt_')})
    if island_rows:
        ds = np.array([r['d_star_m'] for r in island_rows])
        wts = np.array([r['cells'] for r in island_rows], dtype=float)
        ok = np.isfinite(ds)
        o = np.argsort(ds[ok], kind='stable')
        cw = np.cumsum(wts[ok][o]) / wts[ok].sum()
        pick = lambda p: float(ds[ok][o][np.searchsorted(cw, p)])
        row.update({'d_star_median_m': pick(0.5), 'd_star_p25_m': pick(0.25), 'd_star_p75_m': pick(0.75)})
    if pooled_dstar is not None:
        row.update({'d_star_median_m': pooled_dstar, 'd_star_p25_m': pooled_dstar, 'd_star_p75_m': pooled_dstar})
    row.update(pstats)
    return row


# ----------------------------------------------------------------------------- main
def write_csv(path, rows):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with open(path, 'w', newline='') as fh:
        wr = csv.DictWriter(fh, fieldnames=keys)
        wr.writeheader()
        for r in rows:
            wr.writerow({k: (f'{v:.6g}' if isinstance(v, float) else v) for k, v in r.items()})


def write_tif(path, arr, T, nodata):
    import rasterio
    from rasterio.transform import from_origin
    h = T.a
    T1 = from_origin(T.c - 0.5 * h, T.f + 0.5 * h, STEP * h, STEP * h)   # 1 m pixels centred on sampled cells
    with rasterio.open(path, 'w', driver='GTiff', width=arr.shape[1], height=arr.shape[0], count=1,
                       dtype=arr.dtype, crs='EPSG:32617', transform=T1, nodata=nodata,
                       compress='deflate', predictor=3 if arr.dtype.kind == 'f' else 2, tiled=True) as dst:
        dst.write(arr, 1)


def low_fraction(low, orig):
    n = 0
    for r0 in range(0, low.shape[0], ROWS):
        n += int(np.count_nonzero(low[r0:r0 + ROWS] & orig[r0:r0 + ROWS]))
    return n


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--geometry', required=True)
    ap.add_argument('--layer', default='full_union')
    ap.add_argument('--boundaries', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--widths', type=float, nargs='+', default=list(WIDTHS))
    ap.add_argument('--no-grids', action='store_true', help='skip the 1 m GeoTIFFs used by plot_closure.py')
    a = ap.parse_args()
    out = Path(a.out)
    out.mkdir(parents=True, exist_ok=True)

    union, _ = wp.load_recovered_footprint(a.geometry, a.layer)
    fp = wp.clean_footprint(union)
    domain = shapely.union_all([g for g, _ in read_layer(a.boundaries, 'analysis_domain')])
    non_source = shapely.union_all([g for g, _ in read_layer(a.boundaries, 'non_source')])
    T, shape = make_grid(domain)
    log(f'grid {shape[0]} x {shape[1]} cells at {H} m')
    orig_all = burn([(fp.platform, 1)], T, shape).astype(bool)
    dmask = burn([(domain, 1)], T, shape).astype(bool)          # same cells for every width
    mid = ring_midpoints([p.exterior for p in wp.polygon_parts(fp.platform)])
    mid = mid[shapely.contains_xy(domain.buffer(MARGIN_M), mid[:, 0], mid[:, 1])]
    ns = shapely.contains_xy(non_source, mid[:, 0], mid[:, 1])
    in_dom = shapely.contains_xy(domain.buffer(1.0), mid[:, 0], mid[:, 1])
    log(f'bank pieces within {MARGIN_M:g} m of the domain: {len(mid):,}; non-source {ns.sum() * STEP_M / 1e3:.1f} km')

    metrics, checks = [], {}
    for w in a.widths:
        log(f'--- w = {w:g} m')
        pn = wp.width_prune(fp, w, fill_factor=FILL_FACTOR)
        islands = [p for p in wp.polygon_parts(pn.platform)
                   if shapely.contains_xy(domain, *p.representative_point().coords[0])]
        # bank roles first (geometry-heavy), before the large grids
        src = near(mid, [p.exterior for p in wp.polygon_parts(pn.platform)]) & ~ns
        kept_rings = [g.exterior for g in pn.trapped_kept]
        extra = (near(mid, kept_rings) & ~ns & ~src) if kept_rings else np.zeros(len(mid), bool)
        banks = (float((src & in_dom).sum() * STEP_M / 1e3), float(src.sum() * STEP_M / 1e3))
        banks_wide = (float(((src | extra) & in_dom).sum() * STEP_M / 1e3), float((src | extra).sum() * STEP_M / 1e3))

        unit = burn([(p, i) for i, p in enumerate(islands, 1)], T, shape,
                    dtype='int16' if len(islands) < 32000 else 'int32')
        lost_rc = np.argwhere(orig_all & dmask & (unit == 0))
        for r, c in lost_rc:                       # cell centres in sub-cm slivers the pruned outline misses
            win = unit[max(r - 3, 0):r + 4, max(c - 3, 0):c + 4]
            nz = np.argwhere(win > 0)
            if nz.size:
                k = np.argmin(((nz - [min(r, 3), min(c, 3)]) ** 2).sum(axis=1))
                unit[r, c] = win[tuple(nz[k])]
        inu = (unit > 0) & dmask
        orig = orig_all & inu
        filled = inu & ~orig_all
        del inu
        lost = int(np.count_nonzero(orig_all & dmask & (unit == 0)))
        n_orig = int(orig.sum())
        boxes = {}
        for i, p in enumerate(islands, 1):
            c0, r1 = ~T * (p.bounds[0], p.bounds[1]); c1, r0 = ~T * (p.bounds[2], p.bounds[3])
            boxes[i] = (max(int(r0) - 1, 0), min(int(r1) + 2, shape[0]), max(int(c0) - 1, 0), min(int(c1) + 2, shape[1]))
        log(f'{len(islands)} islands; original cells {n_orig:,} ({n_orig * H * H / 1e4:.1f} ha); '
            f'filled cells {int(filled.sum()):,}; sliver cells reassigned {len(lost_rc) - lost}, left out {lost}')

        d = cell_distances(cKDTree(mid[src]), orig, filled, T)
        dmax = float(np.nanmax(d))
        log(f'supply banks {banks[0]:.1f} km on domain islands ({banks[1]:.1f} km within {MARGIN_M:g} m); max distance {dmax:.1f} m')
        if dmax > MARGIN_M:
            log('WARNING: max distance exceeds the bank margin; widen MARGIN_M in make_boundaries.py')

        # main: per island, bridged, q* = Q_STAR
        (low,), qsub, irows, tot = island_closure(d, unit, orig, filled, boxes)
        areas, ps, big, ex = patch_stats(low, orig, unit=unit, boxes=boxes, keep_labels=not a.no_grids)
        row = summarize('per_island', w, tot, n_orig, ps, banks, island_rows=irows)
        metrics.append(row)
        for r in irows:
            npi, share = ex['per_island'].get(r['island'], (0, np.nan))
            r['patches_in_island'] = npi
            r['largest_patch_share_in_island'] = share
        lf = np.array([r['low_fraction'] for r in irows]); mq = np.array([r['mean_q'] for r in irows])
        ge = np.array([r['cells'] for r in irows]) >= 400
        checks[f'w{w:g}'] = {'islands': len(irows), 'max_distance_m': dmax,
                             'mean_q_range_islands_ge_100m2': [float(mq[ge].min()), float(mq[ge].max())],
                             'low_fraction_range_islands_ge_100m2': [float(lf[ge].min()), float(lf[ge].max())]}
        write_csv(out / f'islands_w{w:g}.csv', irows)
        write_csv(out / f'patches_w{w:g}.csv', [{'rank': i + 1, 'area_m2': float(x)} for i, x in enumerate(areas)])
        log(f'per island: mean q {row["mean_q"]:.4f}, low {row["low_fraction"]:.4f}, '
            f'patches >= 100 m2 {row[f"n_patches_ge_{PATCH_MIN_M2:g}m2"]}, largest {row["largest_patch_m2"]/1e4:.2f} ha '
            f'({row["largest_patch_share"]*100:.1f} % of low area)')
        if not a.no_grids:
            write_tif(out / f'grid_w{w:g}_distance_m.tif', d[::STEP, ::STEP].copy(), T, np.nan)
            write_tif(out / f'grid_w{w:g}_q.tif', qsub, T, np.nan)
            write_tif(out / f'grid_w{w:g}_patch_rank.tif', ex['rank_sub'], T, 0)
            write_tif(out / f'grid_w{w:g}_island.tif', unit[::STEP, ::STEP].astype(np.int16), T, 0)
        del qsub, big, ex

        # unbridged: removed creeks do not connect patches
        low &= orig
        _, ps_u, _, _ = patch_stats(low, orig)
        metrics.append(summarize('unbridged', w, tot, n_orig, ps_u, banks, island_rows=irows))
        del low

        # sensitivity: low supply = the far s* of each island
        for s_star in S_STARS:
            qs = s_star ** LAM
            (low_s,), _, _, _ = island_closure(d, unit, orig, filled, boxes, q_stars=(qs,), keep_sub=False)
            _, ps_s, _, _ = patch_stats(low_s, orig)
            tot_s = dict(tot, low_fraction=low_fraction(low_s, orig) / n_orig)
            metrics.append(summarize('per_island', w, tot_s, n_orig, ps_s, banks, q_star=qs))
            del low_s
        log(f'sensitivity done (s* = {", ".join(f"{x:g}" for x in S_STARS)})')

        # pooled S over the whole domain
        lowp, totp = pooled_closure(d, orig, filled)
        totp['mean_d_m'] = tot['mean_d_m']
        totp.update({k: v for k, v in tot.items() if k.startswith('area_d_gt_')})
        _, ps_p, _, _ = patch_stats(lowp, orig)
        metrics.append(summarize('pooled', w, totp, n_orig, ps_p, banks, pooled_dstar=totp['d_star']))
        del lowp

        # wide water bodies (kept by the 3w rule) counted as sources
        if extra.any():
            cell_distances(cKDTree(mid[extra]), orig, filled, T, out=d)
            (low2,), _, irows2, tot2 = island_closure(d, unit, orig, filled, boxes, keep_sub=False)
            _, ps2, _, _ = patch_stats(low2, orig)
            metrics.append(summarize('wide_bodies_as_sources', w, tot2, n_orig, ps2, banks_wide, island_rows=irows2))
            del low2
        log(f'comparisons done for w = {w:g} m')
        del d, unit, orig, filled

    write_csv(out / 'metrics.csv', metrics)
    summary = {'settings': {'lambda': LAM, 'q_star': Q_STAR, 'cell_m': H, 'connectivity': 8,
                            'widths_m': a.widths, 'fill_factor': FILL_FACTOR, 'bank_margin_m': MARGIN_M,
                            's_star_sensitivity': list(S_STARS), 'distance_limits_m': list(D_LIMITS),
                            'geometry': str(a.geometry), 'boundaries': str(a.boundaries)},
               'invariant_checks': checks,
               'metrics': metrics, 'runtime_s': round(time.time() - T0, 1)}
    (out / 'summary.json').write_text(json.dumps(summary, indent=2))
    log('done')


if __name__ == '__main__':
    main()
