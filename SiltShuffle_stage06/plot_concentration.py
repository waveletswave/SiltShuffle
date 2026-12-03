"""Figures for Stage 06 (reads the tables and 1 m grids of a run folder).

  python SiltShuffle_stage06/plot_concentration.py --run results/06_concentration_20261203_local

fig1_concentration_maps.png  relative concentration C = Phi/Phi_0 at the main settling velocity:
                             3 m, 5 m (b) and 5 m (a), one colour scale.
fig2_distribution.png        share of the platform with C below a level, for the three cases at
                             the main settling velocity and for the 3 m network at the three
                             settling velocities, against the curve for exponential distances.
fig3_deposition.png          predicted deposition by distance from the supply banks, and against
                             the share of the platform that holds it.
fig4_islands.png             mean C of every island against island area.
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
COLOR = {3.0: pc.W_COLORS[3.0], 5.0: pc.W_COLORS[5.0]}
KEYS = ((3.0, 'b'), (5.0, 'b'), (5.0, 'a'))
LABEL = {(3.0, 'b'): '3 m network', (5.0, 'b'): '5 m network, $L_D$ follows the network (b)',
         (5.0, 'a'): '5 m network, $L_D$ of the 3 m network (a)'}
SHORT = {(3.0, 'b'): '3 m', (5.0, 'b'): '5 m (b)', (5.0, 'a'): '5 m (a)'}
STYLE = {(3.0, 'b'): '-', (5.0, 'b'): '-', (5.0, 'a'): '--'}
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


def case(r):
    return (float(r['w_m']), r['option'])


def at(table, key, ws):
    """Rows of one width, option and settling velocity."""
    return [r for r in table if case(r) == key and abs(num(r, 'w_s_m_per_s') - ws) < 1e-12]


def ws_text(ws):
    return f'$w_s$ = {ws * 1e4:g} × 10$^{{-4}}$ m/s'


def plain(v, _):
    return f'{v:g}'


def fig_maps(run, metrics, settings):
    ws = settings['w_s_main_m_per_s']
    keys = [k for k in KEYS if at(metrics, k, ws) and (run / f'grid_w{k[0]:g}_{k[1]}_C.tif').exists()]
    if not keys:
        print('no concentration grids in this run; fig1 skipped')
        return
    grids = {k: pc.read(run / f'grid_w{k[0]:g}_{k[1]}_C.tif', decimate=2) for k in keys}
    g0, T = grids[keys[0]]
    ext = pc.extent(T, g0.shape)
    aspect = (ext[3] - ext[2]) / (ext[1] - ext[0])
    cmap = plt.get_cmap('viridis').copy()
    cmap.set_bad((0, 0, 0, 0))
    norm = LogNorm(vmin=0.01, vmax=1.0)
    fig, axs = plt.subplots(1, len(keys), figsize=(4.6 * len(keys), 4.6 * aspect + 1.0), constrained_layout=True)
    axs = np.atleast_1d(axs)
    for ax, key in zip(axs, keys):
        r = at(metrics, key, ws)[0]
        im = ax.imshow(np.ma.masked_invalid(grids[key][0]), extent=ext, cmap=cmap, norm=norm, interpolation='nearest')
        pc.style_map(ax, ext)
        pc.scalebar(ax, ext)
        ax.set_title(f'{SHORT[key]}: $L_D$ = {num(r, "L_D_m"):.1f} m\n'
                     f'mean {num(r, "mean_C"):.3f}, median {num(r, "C_p50"):.3f}; '
                     f'below 0.1 on {100 * num(r, "share_C_lt_0.1"):.1f} % of the platform', fontsize=9, color=INK)
    cb = fig.colorbar(im, ax=axs, orientation='horizontal', extend='min', shrink=0.45, aspect=40, pad=0.02)
    cb.set_ticks([0.01, 0.03, 0.1, 0.3, 1.0])
    cb.ax.xaxis.set_major_formatter(FuncFormatter(plain))
    cb.ax.minorticks_off()
    cb.ax.tick_params(labelsize=8)
    cb.set_label(f'Predicted suspended-sediment concentration relative to the supply banks, {C_NAME} = exp($-d/L_D$), '
                 f'at {ws_text(ws)}', fontsize=9, color=INK)
    fig.savefig(run / 'fig1_concentration_maps.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def fig_distribution(run, metrics, distribution, settings):
    ws_main = settings['w_s_main_m_per_s']
    fig, axs = plt.subplots(1, 2, figsize=(11.6, 4.1), constrained_layout=True)

    # a: the three cases at the main settling velocity
    ax = axs[0]
    for key in KEYS:
        rr = at(distribution, key, ws_main)
        if rr:
            ax.semilogx([num(r, 'C') for r in rr], [100 * num(r, 'share_below') for r in rr], STYLE[key],
                        color=COLOR[key[0]], lw=2.0, label=LABEL[key])
    rr = at(distribution, KEYS[0], ws_main)
    ax.semilogx([num(r, 'C') for r in rr], [100 * num(r, 'share_below_exponential_d') for r in rr], ':', color=INK, lw=1.3,
                label='(b) if $d$ were exponentially distributed: $x^{1/\\Lambda}$')
    ax.legend(fontsize=7.5, frameon=False, loc='upper left')
    tidy(ax, f'a  Three cases at {ws_text(ws_main)}')

    # b: the main width at the named settling velocities
    ax = axs[1]
    key = (float(settings['main_width_m']), 'b')
    styles = ['-', '--', '-.']
    for ws, ls in zip(settings['w_s_named_m_per_s'], styles):
        rr = at(distribution, key, ws)
        m = at(metrics, key, ws)
        if rr and m:
            ax.semilogx([num(r, 'C') for r in rr], [100 * num(r, 'share_below') for r in rr], ls, color=COLOR[key[0]],
                        lw=2.0 if abs(ws - ws_main) < 1e-12 else 1.4,
                        label=f'{ws_text(ws)}: $L_D$ = {num(m[0], "L_D_m"):.1f} m, mean {num(m[0], "mean_C"):.3f}')
            ax.semilogx([num(r, 'C') for r in rr], [100 * num(r, 'share_below_exponential_d') for r in rr], ':', color=INK, lw=1.0)
    handles, _ = ax.get_legend_handles_labels()
    handles.append(Line2D([], [], color=INK, lw=1.0, ls=':', label='exponentially distributed $d$: $x^{1/\\Lambda}$'))
    ax.legend(handles=handles, fontsize=7.5, frameon=False, loc='upper left')
    tidy(ax, f'b  {key[0]:g} m network at three settling velocities')

    for ax in axs:
        ax.axhline(50, color=RULE, lw=1, ls=':')
        ax.set_xlim(1e-3, 1); ax.set_ylim(0, 100)
        ax.xaxis.set_major_formatter(FuncFormatter(plain))
        ax.set_xlabel(f'Relative concentration $x$ = {C_NAME}', fontsize=8.5)
        ax.set_ylabel(f'Platform with {C_NAME} below $x$ (%)', fontsize=8.5)
    fig.savefig(run / 'fig2_distribution.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def fig_deposition(run, metrics, deposition, settings):
    ws_main = settings['w_s_main_m_per_s']
    key = (float(settings['main_width_m']), 'b')
    fig, axs = plt.subplots(1, 2, figsize=(11.6, 4.1), constrained_layout=True)

    # a: cumulative shares against distance, main width
    ax = axs[0]
    rr = at(deposition, key, ws_main)
    d = [num(r, 'd_m') for r in rr]
    ax.plot(d, [100 * num(r, 'area_share_within') for r in rr], color='#8a8880', lw=2.0, label='platform area')
    for ws, ls in zip(settings['w_s_named_m_per_s'], ['-', '--', '-.']):
        rr = at(deposition, key, ws)
        if rr:
            ax.plot([num(r, 'd_m') for r in rr], [100 * num(r, 'deposition_share_within') for r in rr], ls, color=COLOR[key[0]],
                    lw=2.0 if abs(ws - ws_main) < 1e-12 else 1.4, label=f'predicted deposition, {ws_text(ws)}')
    m = at(metrics, key, ws_main)[0]
    half = num(m, 'd_holding_50pct_of_deposition_m')
    ax.plot([half, half], [0, 50], color=COLOR[key[0]], lw=1, ls=':')
    ax.plot([0, half], [50, 50], color=COLOR[key[0]], lw=1, ls=':')
    ax.text(62, 30, f'Half of the deposition within {half:.0f} m of a supply bank,\n'
            f'on {100 * num(m, "area_share_holding_50pct_of_deposition"):.0f} % of the platform ({ws_text(ws_main)})',
            fontsize=7.5, color=INK2, va='center')
    ax.set_xlim(0, 300); ax.set_ylim(0, 100)
    ax.set_xlabel('Distance $d$ from the nearest supply bank (m)', fontsize=8.5)
    ax.set_ylabel('Share within $d$ (%)', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='lower right')
    tidy(ax, f'a  {key[0]:g} m network: deposition falls closer to the banks than the area lies')

    # b: deposition against the share of the platform that holds it, nearest cells first
    ax = axs[1]
    for k in KEYS:
        rr = at(deposition, k, ws_main)
        if rr:
            ax.plot([100 * num(r, 'area_share_within') for r in rr], [100 * num(r, 'deposition_share_within') for r in rr],
                    STYLE[k], color=COLOR[k[0]], lw=2.0, label=LABEL[k])
    lam = settings_lambda(metrics, key, ws_main)
    a = np.linspace(0, 1, 201)
    ax.plot(100 * a, 100 * (1 - (1 - a) ** (1 + lam)), ':', color=INK, lw=1.3,
            label='(b) if $d$ were exponentially distributed: $1-(1-a)^{1+\\Lambda}$')
    ax.plot([0, 100], [0, 100], color=RULE, lw=1)
    ax.text(72, 67, 'even deposition', fontsize=7.5, color=INK2, rotation=38, ha='center', va='center')
    ax.set_xlim(0, 100); ax.set_ylim(0, 100)
    ax.set_xlabel('Share $a$ of the platform, nearest to the supply banks first (%)', fontsize=8.5)
    ax.set_ylabel('Share of the predicted deposition it holds (%)', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='lower right')
    tidy(ax, f'b  Three cases at {ws_text(ws_main)}')
    fig.savefig(run / 'fig3_deposition.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def settings_lambda(metrics, key, ws):
    return num(at(metrics, key, ws)[0], 'Lambda')


def fig_islands(run, metrics, islands, by_size, settings):
    ws = settings['w_s_main_m_per_s']
    key = (float(settings['main_width_m']), 'b')
    rr = at(islands, key, ws)
    if not rr:
        print('no island table in this run; fig4 skipped')
        return
    m = at(metrics, key, ws)[0]
    fig, ax = plt.subplots(figsize=(7.4, 4.3), constrained_layout=True)
    area = np.array([num(r, 'area_ha') for r in rr])
    ax.axhline(num(m, 'mean_C'), color=COLOR[key[0]], lw=1.2, ls='--', label=f'platform mean {num(m, "mean_C"):.3f}')
    ax.scatter(area, [num(r, 'mean_C') for r in rr], s=26, facecolor=COLOR[key[0]], edgecolor='white', lw=0.5, zorder=3,
               label=f'mean {C_NAME} of an island ({len(rr)} islands)')
    limits = [float(x) for x in settings['island_size_limits_ha']]
    for x in limits:
        ax.axvline(x, ymax=0.78, color=RULE, lw=1, ls=':')          # stops below the class summaries
    lo, hi = 0.004, 800.0
    note = [f"{x['size_class'].replace('>=', '≥')}: {int(x['islands'])} islands, {100 * num(x, 'platform_share'):.1f} % of the platform, "
            f"mean {num(x, 'mean_C'):.3f}" for x in at(by_size, key, ws) if int(x['islands'])]
    ax.text(0.985, 0.97, '\n'.join(note), transform=ax.transAxes, fontsize=7.5, color=INK2, ha='right', va='top',
            linespacing=1.5)
    ax.set_xscale('log'); ax.set_xlim(lo, hi); ax.set_ylim(0, 1.0)
    ax.xaxis.set_major_formatter(FuncFormatter(plain))
    ax.set_xlabel('Island area (ha)', fontsize=8.5)
    ax.set_ylabel(f'Mean {C_NAME} over the island', fontsize=8.5)
    ax.legend(fontsize=7.5, frameon=False, loc='lower left')
    tidy(ax, f'Mean relative concentration by island, {key[0]:g} m network, {ws_text(ws)}')
    fig.savefig(run / 'fig4_islands.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--run', required=True)
    a = ap.parse_args()
    run = Path(a.run)
    settings = json.loads((run / 'summary.json').read_text())['settings']
    metrics, distribution = rows(run / 'metrics.csv'), rows(run / 'distribution.csv')
    deposition, islands, by_size = (rows(run / f) for f in ('deposition_by_distance.csv', 'islands.csv', 'islands_by_size.csv'))
    fig_maps(run, metrics, settings)
    fig_distribution(run, metrics, distribution, settings)
    fig_deposition(run, metrics, deposition, settings)
    fig_islands(run, metrics, islands, by_size, settings)
    print('figures written to', run)


if __name__ == '__main__':
    main()
