"""Figures for Stage 07 (reads the tables and 1 m grids of a run folder).

  python SiltShuffle_stage07/plot_local_basin_length.py --run results/07_local_basin_length_20261203_local

fig1_concentration_maps.png  relative concentration at the main settling velocity: Single L, Local L
                             (ray) and Local L (largest disc, upper value), one colour scale.
fig2_distribution.png        share of the platform with C below a level for the three readings, and
                             mean C of the platform and of the cells beyond the single L at the
                             three settling velocities.
fig3_deposition.png          predicted deposition by distance from the supply banks, and against the
                             share of the platform that holds it.
fig4_basin_length.png        map of the ray length, its distribution over the platform beside the
                             disc radius, and the distance to the supply banks on the peaks and
                             along the divide line.
fig5_islands.png             mean C of every island against island area, Single L and Local L.
"""
from __future__ import annotations

import os
for _k in ('PROJ_LIB', 'PROJ_DATA'):
    if 'homebrew' in os.environ.get(_k, ''):
        os.environ.pop(_k)

import argparse
import csv
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'SiltShuffle_stage04'))

import numpy as np
import plot_closure as pc  # Stage 04 map helpers and colours; imports matplotlib before rasterio
import matplotlib.pyplot as plt
from matplotlib.colors import LogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter

INK, INK2, RULE = pc.INK, pc.INK2, '#c3c2b7'
MODELS = ('single_L', 'local_L_ray', 'local_L_disc')
COLOR = {'single_L': pc.W_COLORS[3.0], 'local_L_ray': pc.W_COLORS[5.0], 'local_L_disc': '#8a8880'}
STYLE = {'single_L': '-', 'local_L_ray': '-', 'local_L_disc': '--'}
LABEL = {'single_L': 'Single L (as in Lester et al.)',
         'local_L_ray': 'Local L (from the channel network)',
         'local_L_disc': 'Local L, largest disc (upper value)'}
GRID = {'single_L': 'C_single', 'local_L_ray': 'C_local_ray', 'local_L_disc': 'C_local_disc'}
C_NAME = '$\\Phi/\\Phi_0$'


def rows(path):
    with open(path, newline='') as fh:
        return list(csv.DictReader(fh))


def num(r, k):
    return float(r[k]) if r.get(k, '') != '' else np.nan


def tidy(ax, title):
    ax.set_title(title, fontsize=10, loc='left', color=INK)
    ax.tick_params(labelsize=8)
    ax.grid(alpha=0.3, lw=0.5)
    for sp in ('top', 'right'):
        ax.spines[sp].set_visible(False)


def at(table, model, ws=None):
    """Rows of one reading (and settling velocity)."""
    return [r for r in table if r['model'] == model and (ws is None or abs(num(r, 'w_s_m_per_s') - ws) < 1e-12)]


def ws_text(ws):
    return f'$w_s$ = {ws * 1e4:g} × 10$^{{-4}}$ m/s'


def plain(v, _):
    return f'{v:g}'


def figure_maps(run, metrics, summary, models=MODELS, decimate=2):
    settings = summary['settings']
    ws, w = settings['w_s_main_m_per_s'], settings['width_m']
    grids = {m: pc.read(run / f'grid_w{w:g}_{GRID[m]}.tif', decimate=decimate) for m in models}
    g0, T = grids[models[0]]
    ext = pc.extent(T, g0.shape)
    aspect = (ext[3] - ext[2]) / (ext[1] - ext[0])
    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad((0, 0, 0, 0))
    norm = LogNorm(vmin=0.01, vmax=1.0)
    fig, axs = plt.subplots(1, len(models), figsize=(4.6 * len(models), 4.6 * aspect + 1.0), constrained_layout=True)
    axs = np.atleast_1d(axs)
    floor = summary['C_floor'][f'{ws:.6g}']
    for ax, m in zip(axs, models):
        r = at(metrics, m, ws)[0]
        im = ax.imshow(np.ma.masked_invalid(grids[m][0]), extent=ext, cmap=cmap, norm=norm, interpolation='nearest')
        pc.style_map(ax, ext)
        pc.scalebar(ax, ext)
        law = ('$L$ = %.0f m for the marsh' % summary['platform']['single_L_m'] if m == 'single_L'
               else f'$L$ of each cell; {C_NAME} ≥ exp($-\\Lambda$) = {floor:.2f}')
        ax.set_title(f'{LABEL[m]}\n{law}\nmean {num(r, "mean_C"):.3f}, median {num(r, "C_p50"):.3f}', fontsize=9, color=INK)
    cb = fig.colorbar(im, ax=axs, orientation='horizontal', extend='min', shrink=0.45, aspect=40, pad=0.02)
    cb.set_ticks([0.01, 0.03, 0.1, 0.3, 1.0])
    cb.ax.xaxis.set_major_formatter(FuncFormatter(plain))
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=8)
    cb.set_label(f'Predicted suspended-sediment concentration relative to the supply banks, {C_NAME} = exp($-\\Lambda d/L$), '
                 f'at {ws_text(ws)} ($\\Lambda$ = {summary["Lambda"][f"{ws:.6g}"]:.2f})', fontsize=9, color=INK)
    return fig


def figure_distribution(run, metrics, distribution, summary):
    settings = summary['settings']
    ws_main = settings['w_s_main_m_per_s']
    fig, axs = plt.subplots(1, 2, figsize=(11.6, 4.1), constrained_layout=True)

    # a: the three readings at the main settling velocity
    ax = axs[0]
    for m in MODELS:
        rr, r = at(distribution, m, ws_main), at(metrics, m, ws_main)[0]
        ax.semilogx([num(x, 'C') for x in rr], [100 * num(x, 'share_below') for x in rr], STYLE[m], color=COLOR[m], lw=2.0,
                    label=f'{LABEL[m]}\nmean {num(r, "mean_C"):.3f}, median {num(r, "C_p50"):.3f}')
    floor = summary['C_floor'][f'{ws_main:.6g}']
    ax.plot([floor, floor], [0, 62], color=INK2, lw=1, ls=':')
    ax.text(floor * 0.93, 56, f'exp($-\\Lambda$) = {floor:.2f}: lowest value\nwith a local $L$ (set by the model)', fontsize=7.5,
            color=INK2, ha='right', va='center')
    ax.set_xlim(1e-3, 1); ax.set_ylim(0, 100)
    ax.xaxis.set_major_formatter(FuncFormatter(plain))
    ax.set_xlabel(f'Relative concentration $x$ = {C_NAME}', fontsize=8.5)
    ax.set_ylabel(f'Platform with {C_NAME} below $x$ (%)', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='upper left', labelspacing=0.9)
    tidy(ax, f'a  Distribution over the platform at {ws_text(ws_main)}')

    # b: means at the three settling velocities, whole platform and the cells beyond the single L
    ax = axs[1]
    ws_all = settings['w_s_m_per_s']
    x = np.arange(len(ws_all))
    for m in MODELS:
        whole = [num(at(metrics, m, ws)[0], 'mean_C') for ws in ws_all]
        far = [num(at(metrics, m, ws)[0], 'mean_C_beyond_L') for ws in ws_all]
        ax.plot(x, whole, STYLE[m], color=COLOR[m], lw=2.0, marker='o', ms=5)
        ax.plot(x, far, STYLE[m], color=COLOR[m], lw=1.2, marker='s', ms=4, mfc='white')
    share = 100 * num(at(metrics, 'single_L', ws_main)[0], 'area_share_beyond_L')
    handles = [Line2D([], [], color=COLOR[m], ls=STYLE[m], lw=2.0, label=LABEL[m]) for m in MODELS]
    handles += [Line2D([], [], color=INK2, lw=0, marker='o', ms=5, label='whole platform'),
                Line2D([], [], color=INK2, lw=0, marker='s', ms=4, mfc='white',
                       label=f'cells farther than the single $L$ from a supply bank ({share:.0f} % of the platform)')]
    ax.legend(handles=handles, fontsize=7.5, frameon=False, loc='upper right')
    ax.set_xticks(x)
    ax.set_xticklabels([f'{ws * 1e4:g} × 10$^{{-4}}$\n$\\Lambda$ = {summary["Lambda"][f"{ws:.6g}"]:.2f}' for ws in ws_all])
    ax.set_xlim(-0.4, len(ws_all) - 0.6); ax.set_ylim(0, 1.0)
    ax.set_xlabel('Settling velocity $w_s$ (m/s)', fontsize=8.5)
    ax.set_ylabel(f'Mean {C_NAME}', fontsize=8.5)
    tidy(ax, 'b  Mean concentration at three settling velocities')
    return fig


def figure_deposition(run, metrics, deposition, summary):
    ws_main = summary['settings']['w_s_main_m_per_s']
    fig, axs = plt.subplots(1, 2, figsize=(11.6, 4.1), constrained_layout=True)

    ax = axs[0]
    rr = at(deposition, 'single_L', ws_main)
    ax.plot([num(r, 'd_m') for r in rr], [100 * num(r, 'area_share_within') for r in rr], color='#3a3936', lw=1.4, ls=':',
            label='platform area')
    for m in MODELS:
        rr, r = at(deposition, m, ws_main), at(metrics, m, ws_main)[0]
        ax.plot([num(x, 'd_m') for x in rr], [100 * num(x, 'deposition_share_within') for x in rr], STYLE[m], color=COLOR[m],
                lw=2.0, label=f'{LABEL[m]}: half within {num(r, "d_holding_50pct_of_deposition_m"):.0f} m, '
                              f'{100 * num(r, "deposition_share_beyond_L"):.0f} % beyond the single $L$')
    L = summary['platform']['single_L_m']
    ax.axvline(L, color=RULE, lw=1, ls=':')
    ax.text(L + 4, 38, f'single $L$ = {L:.0f} m', fontsize=7.5, color=INK2, va='center')
    ax.set_xlim(0, 300); ax.set_ylim(0, 100)
    ax.set_xlabel('Distance $d$ from the nearest supply bank (m)', fontsize=8.5)
    ax.set_ylabel('Share within $d$ (%)', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='lower right')
    tidy(ax, f'a  Predicted deposition by distance from the supply banks, {ws_text(ws_main)}')

    ax = axs[1]
    for m in MODELS:
        rr = at(deposition, m, ws_main)
        ax.plot([100 * num(r, 'area_share_within') for r in rr], [100 * num(r, 'deposition_share_within') for r in rr],
                STYLE[m], color=COLOR[m], lw=2.0, label=LABEL[m])
    ax.plot([0, 100], [0, 100], color=RULE, lw=1)
    ax.text(80, 71, 'even deposition', fontsize=7.5, color=INK2, rotation=38, ha='center', va='center')
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    ax.set_xlabel('Share of the platform, nearest to the supply banks first (%)', fontsize=8.5)
    ax.set_ylabel('Share of the predicted deposition it holds (%)', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='lower right')
    tidy(ax, 'b  Deposition against the share of the platform that holds it')
    return fig


def figure_basin_length(run, lengths, length_dist, divide, divide_classes, summary, decimate=2):
    w = summary['settings']['width_m']
    L_single = summary['platform']['single_L_m']
    grid, T = pc.read(run / f'grid_w{w:g}_L_ray_m.tif', decimate=decimate)
    ext = pc.extent(T, grid.shape)
    aspect = (ext[3] - ext[2]) / (ext[1] - ext[0])
    fig = plt.figure(figsize=(12.4, 4.6 * aspect + 0.6), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[1.0, 1.25])

    ax = fig.add_subplot(gs[:, 0])
    cmap = plt.get_cmap('magma').copy()
    cmap.set_bad((0, 0, 0, 0))
    im = ax.imshow(np.ma.masked_invalid(grid), extent=ext, cmap=cmap, norm=LogNorm(vmin=5, vmax=400), interpolation='nearest')
    pc.style_map(ax, ext)
    pc.scalebar(ax, ext)
    cb = fig.colorbar(im, ax=ax, orientation='horizontal', extend='both', shrink=0.8, aspect=30, pad=0.02)
    cb.set_ticks([5, 10, 20, 50, 100, 200, 400])
    cb.ax.xaxis.set_major_formatter(FuncFormatter(plain))
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=8)
    cb.set_label('Local $L$ (m): bank to divide along the ray through each cell', fontsize=8.5, color=INK)
    ax.set_title('a  Basin length of every cell', fontsize=10, loc='left', color=INK)

    ax = fig.add_subplot(gs[0, 1])
    for m, name in (('local_L_ray', 'ray (main)'), ('local_L_disc', 'largest disc (upper value)')):
        rr = [r for r in length_dist if r['model'] == m]
        r = next(x for x in lengths if x['model'] == m)
        ax.plot([num(x, 'L_m') for x in rr], [100 * num(x, 'share_below') for x in rr], STYLE[m], color=COLOR[m], lw=2.0,
                label=f'{name}: mean {num(r, "mean_L_m"):.0f} m, median {num(r, "L_p50_m"):.0f} m, '
                      f'harmonic mean {num(r, "harmonic_mean_L_m"):.0f} m')
    ax.axvline(L_single, color=COLOR['single_L'], lw=1.5)
    ax.text(L_single + 5, 93, f'single $L$ = $A/P_w$ = {L_single:.0f} m', fontsize=7.5, color=COLOR['single_L'], va='center')
    ax.set_xlim(0, 400); ax.set_ylim(0, 100)
    ax.set_xlabel('Local $L$ (m)', fontsize=8.5)
    ax.set_ylabel('Platform with a local $L$ below (%)', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='lower right')
    tidy(ax, 'b  Distribution of the local $L$ over the platform')

    ax = fig.add_subplot(gs[1, 1])
    names = (('peaks, interior', 'cells farther from the banks than all 8 neighbours', pc.W_COLORS[5.0]),
             ('divide line', 'whole divide line, by length', '#3a3936'),
             ('divide line, banks facing each other', 'divide line between banks that face each other', '#a9a79d'))
    classes = sorted({(num(r, 'from_m'), num(r, 'to_m')) for r in divide_classes})
    x = np.arange(len(classes))
    for i, (key, text, color) in enumerate(names):
        rr = {(num(r, 'from_m'), num(r, 'to_m')): 100 * num(r, 'share') for r in divide_classes if r['measure'] == key}
        r = next(q for q in divide if q['measure'] == key)
        size = f'{num(r, "size"):,.0f} cells' if r['unit'] == 'cells' else f'{num(r, "size"):,.0f} km'
        ax.bar(x + (i - 1) * 0.27, [rr.get(k, 0.0) for k in classes], width=0.25, color=color,
               label=f'{text} ({size}): mean {num(r, "mean_m"):.0f} m, median {num(r, "p50_m"):.0f} m')
    ax.set_xticks(x)
    ax.set_xticklabels([f'{a:g}–{b:g}' for a, b in classes])
    ax.set_ylim(0, 50)
    ax.set_xlabel('Distance to the nearest supply bank (m)', fontsize=8.5)
    ax.set_ylabel('Share (%)', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='upper left')
    tidy(ax, f'c  Distance from the supply banks to the divide (single $L$ = {L_single:.0f} m)')
    ax.grid(axis='x', visible=False)
    return fig


def figure_islands(run, metrics, islands, summary):
    ws = summary['settings']['w_s_main_m_per_s']
    fig, ax = plt.subplots(figsize=(7.4, 4.3), constrained_layout=True)
    for m, marker in (('single_L', 'o'), ('local_L_ray', 's')):
        rr, r = at(islands, m, ws), at(metrics, m, ws)[0]
        ax.axhline(num(r, 'mean_C'), color=COLOR[m], lw=1.2, ls='--')
        ax.scatter([num(x, 'area_ha') for x in rr], [num(x, 'mean_C') for x in rr], s=26, marker=marker, facecolor=COLOR[m],
                   edgecolor='white', lw=0.5, zorder=3,
                   label=f'{LABEL[m]}: mean of an island ({len(rr)} islands); platform mean {num(r, "mean_C"):.3f} (dashed)')
    for x in summary['settings']['island_size_limits_ha']:
        ax.axvline(x, ymin=0.16, color=RULE, lw=1, ls=':')            # stops above the legend
    ax.set_xscale('log'); ax.set_xlim(0.004, 800.0); ax.set_ylim(0, 1.0)
    ax.xaxis.set_major_formatter(FuncFormatter(plain))
    ax.set_xlabel('Island area (ha)', fontsize=8.5)
    ax.set_ylabel(f'Mean {C_NAME} over the island', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='lower left')
    tidy(ax, f'Mean relative concentration by island, {ws_text(ws)}')
    return fig


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--run', required=True)
    a = ap.parse_args()
    run = Path(a.run)
    summary = json.loads((run / 'summary.json').read_text())
    metrics, distribution, deposition, islands = (rows(run / f) for f in (
        'metrics.csv', 'distribution.csv', 'deposition_by_distance.csv', 'islands.csv'))
    lengths, length_dist, divide, divide_classes = (rows(run / f) for f in (
        'basin_length.csv', 'basin_length_distribution.csv', 'divide.csv', 'divide_classes.csv'))
    figures = (('fig1_concentration_maps.png', figure_maps(run, metrics, summary)),
               ('fig2_distribution.png', figure_distribution(run, metrics, distribution, summary)),
               ('fig3_deposition.png', figure_deposition(run, metrics, deposition, summary)),
               ('fig4_basin_length.png', figure_basin_length(run, lengths, length_dist, divide, divide_classes, summary)),
               ('fig5_islands.png', figure_islands(run, metrics, islands, summary)))
    for name, fig in figures:
        fig.savefig(run / name, dpi=200, bbox_inches='tight')
        plt.close(fig)
    print('figures written to', run)


if __name__ == '__main__':
    main()
