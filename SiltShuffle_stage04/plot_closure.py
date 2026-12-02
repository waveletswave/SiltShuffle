"""Figures for the Stage 04 per-island closure (reads the 1 m grids of closure_per_island.py).

  python SiltShuffle_stage04/plot_closure.py --run results/04_closure_20261201_local

fig1_supply_classes.png   q in four classes (log spaced): where supply is strong, moderate,
                          low, very low. Class areas are the same for every network.
fig2_zoom_south.png       the same classes in the southern island, 3 m vs 5 m.
fig3_distance.png         distance to the nearest supply bank (m) at 3 m and 5 m, and the
                          increase from 3 m to 5 m (where 3-5 m creeks supply sediment).
fig4_patches.png          low-supply patches (q < 0.1) coloured by patch area.
fig5_metrics.png          patch metrics against s* (low-supply share of each island) and
                          absolute remoteness.
"""
from __future__ import annotations

import os
for _k in ('PROJ_LIB', 'PROJ_DATA'):
    if 'homebrew' in os.environ.get(_k, ''):
        os.environ.pop(_k)

import argparse
import csv
from pathlib import Path

import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch

LAM = 3.0
SURFACE = '#fcfcfb'
INK = '#2b2a28'
INK2 = '#52514e'
Q_EDGES = [0.0, 0.01, 0.1, 0.5, 1.0001]
Q_COLORS = ['#8e350e', '#f3906c', '#a9cbf0', '#1c5cab']
Q_LABELS = ['very low, q < 0.01 (core)', 'low, 0.01–0.1', 'moderate, 0.1–0.5', 'strong, q ≥ 0.5']
D_EDGES = [0, 25, 50, 100, 200, 1e4]
D_COLORS = ['#dbe9f9', '#a9cbf0', '#5f9de0', '#2a6fc0', '#0d366b']
D_LABELS = ['< 25 m', '25–50 m', '50–100 m', '100–200 m', '> 200 m']
DD_EDGES = [-1e-3, 1e-3, 10, 50, 100, 1e4]
DD_COLORS = ['#ecebe6', '#f9c6ad', '#f3906c', '#e56635', '#8e350e']
DD_LABELS = ['no change', '+0–10 m', '+10–50 m', '+50–100 m', '> +100 m']
A_EDGES = [0, 1, 10, 50, 100, 1e9]
A_COLORS = ['#f6d3c2', '#f3906c', '#e56635', '#be4b19', '#5a1f07']
A_LABELS = ['< 1 ha', '1–10 ha', '10–50 ha', '50–100 ha', '≥ 100 ha']
W_COLORS = {3.0: '#1c5cab', 5.0: '#e56635'}


def read(path, decimate=1, bounds=None):
    """Read a grid, optionally decimated (nearest) or cropped to bounds (x0, x1, y0, y1)."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.windows import from_bounds
    with rasterio.open(path) as s:
        if bounds is not None:
            win = from_bounds(bounds[0], bounds[2], bounds[1], bounds[3], s.transform)
            a = s.read(1, window=win, boundless=True, fill_value=s.nodata if s.nodata is not None else 0)
            return a, s.window_transform(win)
        if decimate > 1:
            shape = (s.height // decimate, s.width // decimate)
            a = s.read(1, out_shape=shape, resampling=Resampling.nearest)
            return a, s.transform * s.transform.scale(s.width / shape[1], s.height / shape[0])
        return s.read(1), s.transform


def extent(T, shape):
    return (T.c, T.c + shape[1] * T.a, T.f + shape[0] * T.e, T.f)


def class_share(edges_s):
    """Area share of a q class = difference of S thresholds (S uniform per island)."""
    return np.diff(edges_s)


def style_map(ax, ext, step=1000, label=True):
    ax.set_facecolor(SURFACE)
    xt = np.arange(np.ceil(ext[0] / step) * step, ext[1], step)
    yt = np.arange(np.ceil(ext[2] / step) * step, ext[3], step)
    f = (lambda v: f'{v/1000:.0f}') if step >= 1000 else (lambda v: f'{v/1000:.1f}')
    ax.set_xticks(xt); ax.set_xticklabels([f(v) for v in xt])
    ax.set_yticks(yt); ax.set_yticklabels([f(v) for v in yt])
    ax.tick_params(labelsize=7, colors=INK2)
    for s in ax.spines.values():
        s.set_color('#c3c2b7')
    if label:
        ax.set_xlabel('Easting (km, UTM 17N)', fontsize=8, color=INK2)
        ax.set_ylabel('Northing (km)', fontsize=8, color=INK2)


def scalebar(ax, ext, length=1000):
    x0 = ext[0] + 0.05 * (ext[1] - ext[0]); y0 = ext[2] + 0.04 * (ext[3] - ext[2])
    ax.plot([x0, x0 + length], [y0, y0], color=INK, lw=2.5, solid_capstyle='butt')
    ax.text(x0 + length / 2, y0 + 0.012 * (ext[3] - ext[2]), f'{length/1000:g} km' if length >= 1000 else f'{length:g} m',
            ha='center', va='bottom', fontsize=7, color=INK)


def classed(ax, arr, edges, colors, ext):
    """Draw a classed grid; NaN is transparent. Classes are coded as small integers first,
    so matplotlib never builds a full-resolution float RGBA copy."""
    code = np.full(arr.shape, -1, dtype=np.int8)
    ok = np.isfinite(arr)
    code[ok] = np.clip(np.searchsorted(edges, arr[ok], side='right') - 1, 0, len(colors) - 1)
    cmap = ListedColormap(colors)
    cmap.set_under((0, 0, 0, 0))
    ax.imshow(code, extent=ext, cmap=cmap, vmin=-0.5, vmax=len(colors) - 0.5, interpolation='nearest')


def load_metrics(run):
    with open(run / 'metrics.csv', newline='') as fh:
        return list(csv.DictReader(fh))


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--run', required=True)
    ap.add_argument('--widths', type=float, nargs='+', default=[3.0, 5.0])
    a = ap.parse_args()
    run = Path(a.run)
    W = a.widths
    grids = {w: {k: read(run / f'grid_w{w:g}_{k}.tif', decimate=2) for k in ('q', 'distance_m', 'patch_rank')} for w in W}
    T = grids[W[0]]['q'][1]
    shape = grids[W[0]]['q'][0].shape
    ext = extent(T, shape)
    s_edges = [0, 0.01 ** (1 / LAM), 0.1 ** (1 / LAM), 0.5 ** (1 / LAM), 1.0]
    shares = class_share(s_edges) * 100
    aspect = (ext[3] - ext[2]) / (ext[1] - ext[0])

    # ---- fig 1: supply classes
    fig, axs = plt.subplots(1, len(W), figsize=(5.2 * len(W), 5.2 * aspect + 0.9), constrained_layout=True)
    for ax, w in zip(np.atleast_1d(axs), W):
        classed(ax, grids[w]['q'][0], Q_EDGES, Q_COLORS, ext)
        style_map(ax, ext)
        scalebar(ax, ext)
        ax.set_title(f'Channels ≥ {w:g} m are supply banks', fontsize=10, color=INK)
    handles = [Patch(color=c, label=f'{l}  ({s:.1f} % of every island)') for c, l, s in zip(Q_COLORS, Q_LABELS, shares)]
    fig.legend(handles=handles[::-1], loc='outside lower center', ncol=2, fontsize=8, frameon=False)
    fig.suptitle('Sediment supply q = C/C₀ on the marsh platform, per island (Λ = 3)', fontsize=11, color=INK)
    fig.savefig(run / 'fig1_supply_classes.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

    # ---- fig 2: zoom on the southern island (3 m vs 5 m)
    zx0, zx1, zy0, zy1 = max(667750, ext[0]), min(669650, ext[1]), ext[2], min(3686700, ext[3])
    zext = (zx0, zx1, zy0, zy1)
    zq = {w: read(run / f'grid_w{w:g}_q.tif', bounds=zext)[0] for w in W} if (zx1 - zx0 > 200 and zy1 - zy0 > 200) else {}
    if not zq or not np.isfinite(zq[W[0]]).any():
        print('southern island not in this run; fig2 skipped')
    else:
      fig, axs = plt.subplots(1, len(W), figsize=(4.3 * len(W), 4.3 * (zext[3] - zext[2]) / (zx1 - zx0) + 1.1),
                              constrained_layout=True)
      for ax, w in zip(np.atleast_1d(axs), W):
          classed(ax, zq[w], Q_EDGES, Q_COLORS, zext)
          style_map(ax, zext, step=500)
          scalebar(ax, zext, 500)
          ax.set_title(f'Channels ≥ {w:g} m', fontsize=10, color=INK)
      fig.legend(handles=handles[::-1], loc='outside lower center', ncol=2, fontsize=8, frameon=False)
      fig.suptitle('Southern island: removing 3–5 m creeks as supply banks merges the low-supply cores', fontsize=10, color=INK)
      fig.savefig(run / 'fig2_zoom_south.png', dpi=200, bbox_inches='tight')
      plt.close(fig)

    # ---- fig 3: distance and its increase
    n = len(W) + (1 if len(W) == 2 else 0)
    fig, axs = plt.subplots(1, n, figsize=(4.6 * n, 4.6 * aspect + 1.0), constrained_layout=True)
    axs = np.atleast_1d(axs)
    for ax, w in zip(axs, W):
        classed(ax, grids[w]['distance_m'][0], D_EDGES, D_COLORS, ext)
        style_map(ax, ext)
        scalebar(ax, ext)
        ax.set_title(f'Distance to nearest supply bank, {w:g} m', fontsize=9.5, color=INK)
    if len(W) == 2:
        dd = grids[W[1]]['distance_m'][0] - grids[W[0]]['distance_m'][0]
        classed(axs[2], dd, DD_EDGES, DD_COLORS, ext)
        style_map(axs[2], ext)
        scalebar(axs[2], ext)
        axs[2].set_title(f'Increase from {W[0]:g} m to {W[1]:g} m', fontsize=9.5, color=INK)
    h1 = [Patch(color=c, label=l) for c, l in zip(D_COLORS, D_LABELS)]
    h2 = [Patch(color=c, label=l) for c, l in zip(DD_COLORS, DD_LABELS)]
    handles3 = h1 + ([Patch(color='none', label='')] + h2 if len(W) == 2 else [])
    fig.legend(handles=handles3, loc='outside lower center', ncol=len(handles3), fontsize=7.5, frameon=False,
               handlelength=1.2, columnspacing=1.0)
    fig.savefig(run / 'fig3_distance.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

    # ---- fig 4: patches by area
    fig, axs = plt.subplots(1, len(W), figsize=(5.2 * len(W), 5.2 * aspect + 0.9), constrained_layout=True)
    for ax, w in zip(np.atleast_1d(axs), W):
        with open(run / f'patches_w{w:g}.csv', newline='') as fh:
            area_ha = np.array([0.0] + [float(r['area_m2']) / 1e4 for r in csv.DictReader(fh)])
        rank = grids[w]['patch_rank'][0]
        q = grids[w]['q'][0]
        ah = np.where(rank > 0, area_ha[np.clip(rank, 0, area_ha.size - 1)], np.nan)
        base = np.where(np.isfinite(q), 1.0, np.nan)
        classed(ax, base, [0, 2], ['#e1e0d9'], ext)
        classed(ax, ah, A_EDGES, A_COLORS, ext)
        style_map(ax, ext)
        scalebar(ax, ext)
        m = {r['variant'] + r['q_star'][:6]: r for r in load_metrics(run) if float(r['w_m']) == w}
        r = m['per_island0.1']
        ax.set_title(f'{w:g} m: {int(float(r["n_patches_ge_100m2"]))} patches ≥ 100 m², '
                     f'largest {float(r["largest_patch_m2"])/1e4:.0f} ha', fontsize=9.5, color=INK)
    handles = [Patch(color='#e1e0d9', label='supplied, q ≥ 0.1')] + [Patch(color=c, label=l) for c, l in zip(A_COLORS, A_LABELS)]
    fig.legend(handles=handles, loc='outside lower center', ncol=6, fontsize=8, frameon=False)
    fig.suptitle('Connected low-supply patches (q < 0.1, 8-connected, removed creeks bridged) by area', fontsize=11, color=INK)
    fig.savefig(run / 'fig4_patches.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

    # ---- fig 5: metrics
    rows = load_metrics(run)
    fig, axs = plt.subplots(1, 3, figsize=(12, 3.6), constrained_layout=True)
    for w in W:
        rr = sorted([r for r in rows if r['variant'] == 'per_island' and float(r['w_m']) == w], key=lambda r: float(r['s_star']))
        s = np.array([float(r['s_star']) for r in rr])
        axs[0].plot(s, [float(r['n_patches_ge_100m2']) for r in rr], 'o-', color=W_COLORS.get(w, INK), lw=1.6, ms=4, label=f'{w:g} m')
        axs[1].plot(s, [float(r['top10_share']) * 100 for r in rr], 'o-', color=W_COLORS.get(w, INK), lw=1.6, ms=4)
    for ax in axs[:2]:
        ax.axvline(0.1 ** (1 / LAM), color='#c3c2b7', lw=1, ls='--')
        ax.set_xlabel('s* = low-supply share of each island', fontsize=8.5)
    axs[0].set_ylabel('Low-supply patches ≥ 100 m²', fontsize=8.5)
    axs[1].set_ylabel('Share in the 10 largest patches (%)', fontsize=8.5)
    axs[0].legend(fontsize=8, frameon=False)
    axs[0].text(0.1 ** (1 / LAM), axs[0].get_ylim()[1], ' q* = 0.1', fontsize=7, color=INK2, va='top')
    lim = [50, 100, 200]
    x = np.arange(len(lim))
    for i, w in enumerate(W):
        r = [r for r in rows if r['variant'] == 'per_island' and float(r['w_m']) == w and abs(float(r['q_star']) - 0.1) < 1e-9][0]
        axs[2].bar(x + (i - 0.5) * 0.38, [float(r[f'area_d_gt_{v}m_ha']) for v in lim], 0.36, color=W_COLORS.get(w, INK), label=f'{w:g} m')
    axs[2].set_xticks(x); axs[2].set_xticklabels([f'> {v} m' for v in lim])
    axs[2].set_ylabel('Platform area farther from any\nsupply bank (ha)', fontsize=8.5)
    axs[2].legend(fontsize=8, frameon=False)
    for ax, t in zip(axs, ['a  Number of patches', 'b  Concentration in large patches', 'c  Absolute remoteness']):
        ax.set_title(t, fontsize=10, loc='left', color=INK)
        ax.tick_params(labelsize=8)
        ax.grid(alpha=0.3, lw=0.5)
        for sp in ('top', 'right'):
            ax.spines[sp].set_visible(False)
    fig.savefig(run / 'fig5_metrics.png', dpi=200, bbox_inches='tight')
    plt.close(fig)
    print('figures written to', run)


if __name__ == '__main__':
    main()
