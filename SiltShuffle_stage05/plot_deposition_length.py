"""Figures for Stage 05 (reads the tables and 1 m grids of a run folder).

  python SiltShuffle_stage05/plot_deposition_length.py --run results/05_deposition_20261202_local

fig1_low_share.png      low-supply share against the distance threshold d_q (exact curves for
                        3 m and 5 m, named cases marked), against settling velocity under
                        options (a) and (b), and mean q against settling velocity.
fig2_supply_maps.png    q = exp(-d / L_D) in the four classes of Stage 04 at the central
                        parameters: 3 m, 5 m (b) and 5 m (a).
fig3_patches.png        low-supply patches (q < q*) coloured by area, same three cases.
fig4_patch_metrics.png  patch metrics against d_q (only for a --points full run).
fig5_stage04_comparison.png  why the maps resemble Stage 04 and where they differ (3 m, central
                        case): distance distribution against exp(-d/L), low-supply share of each
                        island, and the cells whose low-supply label differs from the per-island
                        power law.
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
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FuncFormatter

INK, INK2 = pc.INK, pc.INK2
COLOR = {3.0: pc.W_COLORS[3.0], 5.0: pc.W_COLORS[5.0]}
LABEL = {(3.0, 'b'): '3 m', (5.0, 'b'): '5 m, $L_D$ follows the network (b)',
         (5.0, 'a'): '5 m, $L_D$ kept at its 3 m value (a)'}
SHORT = {(3.0, 'b'): '3 m', (5.0, 'b'): '5 m (b)', (5.0, 'a'): '5 m (a)'}
STYLE = {(3.0, 'b'): '-', (5.0, 'b'): '-', (5.0, 'a'): '--'}
MARKER = {(3.0, 'b'): 'o', (5.0, 'b'): 'o', (5.0, 'a'): 's'}
# fig5: agreement of the low-supply label with the per-island power law of Stage 04
BOTH_SUPPLIED, BOTH_LOW, ONLY_04, ONLY_05 = '#e1e0d9', '#8a8880', '#762a83', '#1b7837'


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


def central(metrics, main_ws, q_star):
    """Bridged named cases at the central parameters, keyed by (width, option)."""
    out = {}
    for r in metrics:
        if (r['option'] and int(r['bridged']) and abs(num(r, 'w_s_m_per_s') - main_ws) < 1e-12
                and abs(num(r, 'q_star') - q_star) < 1e-12):
            out[(float(r['w_m']), r['option'])] = r
    return out


def fig_low_share(run, metrics, sweep, curve, settings):
    main_ws, q_star = settings['w_s_main_m_per_s'], settings['q_star']
    cen = central(metrics, main_ws, q_star)
    fig, axs = plt.subplots(1, 3, figsize=(13.2, 3.9), constrained_layout=True)

    # a: exact low-supply share against the distance threshold
    ax = axs[0]
    for w in (3.0, 5.0):
        rr = [r for r in curve if float(r['w_m']) == w]
        ax.plot([float(r['d_q_m']) for r in rr], [100 * float(r['low_share']) for r in rr],
                color=COLOR[w], lw=1.8, label=f'{w:g} m network')
    named = [r for r in sweep if abs(float(r['q_star']) - q_star) < 1e-12
             and any(abs(float(r['w_s_m_per_s']) - ws) < 1e-12 for ws in settings['w_s_named_m_per_s'])]
    for r in named:
        key = (float(r['w_m']), r['option'])
        is_main = abs(float(r['w_s_m_per_s']) - main_ws) < 1e-12
        ax.plot(float(r['d_q_m']), 100 * float(r['low_share']), MARKER[key], ms=7 if is_main else 4.5,
                mfc=COLOR[key[0]] if key[1] == 'b' else 'white', mec=COLOR[key[0]], mew=1.4, zorder=5)
    if (3.0, 'b') in cen:
        x3, y3 = num(cen[(3.0, 'b')], 'd_q_m'), 100 * num(cen[(3.0, 'b')], 'low_share')
        for key, dy in (((5.0, 'a'), 3.0), ((5.0, 'b'), 3.0)):
            if key in cen:
                x, y = num(cen[key], 'd_q_m'), 100 * num(cen[key], 'low_share')
                ax.annotate('', xy=(x, y), xytext=(x3, y3), arrowprops=dict(arrowstyle='->', color=INK2, lw=0.9,
                                                                             shrinkA=5, shrinkB=5))
                ax.text(x + 3, y + dy, f'({key[1]})', fontsize=8.5, color=INK, va='bottom')
    ax.set_xlim(0, 200); ax.set_ylim(0, 100)
    ax.set_xlabel('Distance threshold $d_q = L_D\\,\\ln(1/q^*)$ (m)', fontsize=8.5)
    ax.set_ylabel('Low-supply share of the platform (%)', fontsize=8.5)
    handles = [Line2D([], [], color=COLOR[w], lw=1.8, label=f'{w:g} m network') for w in (3.0, 5.0)]
    handles += [Line2D([], [], ls='', marker='o', mfc=INK2, mec=INK2, ms=6, label='$L_D = (A/P_w)/\\Lambda$'),
                Line2D([], [], ls='', marker='s', mfc='white', mec=INK2, mew=1.4, ms=6, label='$L_D$ of the 3 m network')]
    ax.legend(handles=handles, fontsize=7.5, frameon=False, loc='upper right')
    ws_txt = ', '.join(f'{ws * 1e4:g}' for ws in settings['w_s_named_m_per_s'])
    ax.text(0.03, 0.04, f'markers: $w_s$ = {ws_txt} × 10$^{{-4}}$ m/s (large: {main_ws * 1e4:g}), $q^*$ = {q_star:g}',
            transform=ax.transAxes, fontsize=7, color=INK2)
    tidy(ax, 'a  Low supply against the distance threshold')

    # b, c: sweep of the settling velocity
    for key in ((3.0, 'b'), (5.0, 'b'), (5.0, 'a')):
        for q in settings['q_stars']:
            rr = sorted((r for r in sweep if (float(r['w_m']), r['option']) == key and abs(float(r['q_star']) - q) < 1e-12),
                        key=lambda r: float(r['w_s_m_per_s']))
            if not rr:
                continue
            x = [1e4 * float(r['w_s_m_per_s']) for r in rr]
            is_main = abs(q - q_star) < 1e-12
            axs[1].plot(x, [100 * float(r['low_share']) for r in rr], STYLE[key], color=COLOR[key[0]],
                        lw=1.8 if is_main else 0.8, alpha=1.0 if is_main else 0.55,
                        label=LABEL[key] if is_main else None)
            if key == (3.0, 'b'):
                axs[1].text(x[-1] + 0.012, 100 * float(rr[-1]['low_share']), f'$q^*$ = {q:g}', fontsize=7,
                            color=INK2, va='center')
            if is_main:
                axs[2].plot(x, [float(r['mean_q']) for r in rr], STYLE[key], color=COLOR[key[0]], lw=1.8, label=LABEL[key])
    ref = sorted((r for r in sweep if (float(r['w_m']), r['option']) == (settings['main_width_m'], 'b')
                  and abs(float(r['q_star']) - q_star) < 1e-12 and r.get('low_share_exponential_d')),
                 key=lambda r: float(r['w_s_m_per_s']))
    if ref:                                       # under (b) the same for every network
        x = [1e4 * float(r['w_s_m_per_s']) for r in ref]
        axs[1].plot(x, [100 * float(r['low_share_exponential_d']) for r in ref], ':', color=INK, lw=1.2,
                    label='(b) if $d$ were exponential: $q^{*\\,1/\\Lambda}$')
        axs[2].plot(x, [float(r['mean_q_exponential_d']) for r in ref], ':', color=INK, lw=1.2,
                    label='(b) if $d$ were exponential: $1/(1+\\Lambda)$')
    for ax in axs[1:]:
        ax.axvline(1e4 * main_ws, color='#c3c2b7', lw=1, ls=':')
        ax.set_xlabel('Settling velocity $w_s$ (10$^{-4}$ m/s)', fontsize=8.5)
    axs[1].set_xlim(1.0, 2.14)
    axs[1].set_ylabel('Low-supply share of the platform (%)', fontsize=8.5)
    axs[1].legend(fontsize=7.5, frameon=False, loc='lower right')
    axs[2].set_ylabel('Mean $q$ over the platform', fontsize=8.5)
    axs[2].legend(fontsize=7.5, frameon=False, loc='upper right')
    tidy(axs[1], 'b  Low supply against settling velocity')
    tidy(axs[2], 'c  Mean supply')
    fig.savefig(run / 'fig1_low_share.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def fig_maps(run, metrics, patches, settings):
    cen = central(metrics, settings['w_s_main_m_per_s'], settings['q_star'])
    keys = [k for k in ((3.0, 'b'), (5.0, 'b'), (5.0, 'a')) if k in cen]
    if not keys:
        print('no central cases in metrics.csv; maps skipped')
        return
    dist = {w: pc.read(run / f'grid_w{w:g}_distance_m.tif', decimate=2) for w in sorted({k[0] for k in keys})}
    d0, T = dist[keys[0][0]]
    ext = pc.extent(T, d0.shape)
    aspect = (ext[3] - ext[2]) / (ext[1] - ext[0])
    q_star = settings['q_star']

    # fig 2: supply classes
    fig, axs = plt.subplots(1, len(keys), figsize=(4.6 * len(keys), 4.6 * aspect + 1.0), constrained_layout=True)
    for ax, key in zip(np.atleast_1d(axs), keys):
        r = cen[key]
        with np.errstate(invalid='ignore'):
            q = np.exp(-dist[key[0]][0] / num(r, 'L_D_m'))
        pc.classed(ax, q, pc.Q_EDGES, pc.Q_COLORS, ext)
        pc.style_map(ax, ext)
        pc.scalebar(ax, ext)
        ax.set_title(f'{SHORT[key]}: $L_D$ = {num(r, "L_D_m"):.1f} m, $q$ < {q_star:g} beyond {num(r, "d_q_m"):.0f} m\n'
                     f'low supply on {100 * num(r, "low_share"):.1f} % of the platform, mean $q$ = {num(r, "mean_q"):.3f}',
                     fontsize=9, color=INK)
    handles = [Patch(color=c, label=l) for c, l in zip(pc.Q_COLORS, pc.Q_LABELS)]
    fig.legend(handles=handles[::-1], loc='outside lower center', ncol=4, fontsize=8, frameon=False)
    fig.suptitle(f'Sediment supply $q = \\exp(-d/L_D)$ with one deposition length for the marsh '
                 f'($w_s$ = {settings["w_s_main_m_per_s"] * 1e4:g} × 10$^{{-4}}$ m/s)', fontsize=11, color=INK)
    fig.savefig(run / 'fig2_supply_maps.png', dpi=200, bbox_inches='tight')
    plt.close(fig)

    # fig 3: patches by area
    fig, axs = plt.subplots(1, len(keys), figsize=(4.6 * len(keys), 4.6 * aspect + 1.0), constrained_layout=True)
    for ax, key in zip(np.atleast_1d(axs), keys):
        r = cen[key]
        area_ha = np.array([0.0] + [float(p['area_m2']) / 1e4 for p in patches
                                    if float(p['w_m']) == key[0] and p['case'] == r['case']])
        rank, _ = pc.read(run / f'grid_w{key[0]:g}_{key[1]}_patch_rank.tif', decimate=2)
        ah = np.where(rank > 0, area_ha[np.clip(rank, 0, area_ha.size - 1)], np.nan)
        base = np.where(np.isfinite(dist[key[0]][0]), 1.0, np.nan)
        pc.classed(ax, base, [0, 2], ['#e1e0d9'], ext)
        pc.classed(ax, ah, pc.A_EDGES, pc.A_COLORS, ext)
        pc.style_map(ax, ext)
        pc.scalebar(ax, ext)
        ax.set_title(f'{SHORT[key]}: {int(num(r, "n_patches_ge_100m2"))} patches ≥ 100 m², '
                     f'largest {num(r, "largest_patch_ha"):.0f} ha\n'
                     f'ten largest hold {100 * num(r, "top10_share_of_low"):.1f} % of {num(r, "low_ha"):.0f} ha',
                     fontsize=9, color=INK)
    handles = [Patch(color='#e1e0d9', label=f'supplied, q ≥ {q_star:g}')] + [Patch(color=c, label=l)
                                                                             for c, l in zip(pc.A_COLORS, pc.A_LABELS)]
    fig.legend(handles=handles, loc='outside lower center', ncol=6, fontsize=8, frameon=False)
    fig.suptitle(f'Connected low-supply patches ($q$ < {q_star:g}, 8-connected, removed creeks bridged) by area',
                 fontsize=11, color=INK)
    fig.savefig(run / 'fig3_patches.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def fig_patch_metrics(run, metrics, settings):
    grid = [r for r in metrics if r['case'].startswith('dq')]
    if not grid:
        print('no d_q grid in metrics.csv (central run); fig4 skipped')
        return
    cen = central(metrics, settings['w_s_main_m_per_s'], settings['q_star'])
    panels = [('n_patches_ge_100m2', 1.0, 'Low-supply patches ≥ 100 m²', 'a  Number of patches'),
              ('largest_patch_ha', 1.0, 'Largest patch (ha)', 'b  Largest patch'),
              ('top10_share_of_low', 100.0, 'Share of low supply in the 10 largest (%)', 'c  Concentration'),
              ('effective_mesh_ha', 1.0, 'Effective mesh Σa²/Σa (ha)', 'd  Effective mesh')]
    fig, axs = plt.subplots(1, 4, figsize=(15.5, 3.6), constrained_layout=True)
    for ax, (col, f, ylabel, title) in zip(axs, panels):
        for w in (3.0, 5.0):
            rr = sorted((r for r in grid if float(r['w_m']) == w), key=lambda r: float(r['d_q_m']))
            ax.plot([float(r['d_q_m']) for r in rr], [f * num(r, col) for r in rr], 'o-', color=COLOR[w], lw=1.4, ms=3,
                    label=f'{w:g} m network')
        for key, r in cen.items():
            ax.plot(num(r, 'd_q_m'), f * num(r, col), MARKER[key], ms=8, mfc=COLOR[key[0]] if key[1] == 'b' else 'white',
                    mec=COLOR[key[0]], mew=1.5, zorder=5)
        ax.set_xlabel('Distance threshold $d_q$ (m)', fontsize=8.5)
        ax.set_ylabel(ylabel, fontsize=8.5)
        tidy(ax, title)
    axs[0].legend(fontsize=8, frameon=False)
    fig.savefig(run / 'fig4_patch_metrics.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def fig_stage04_comparison(run, metrics, curve, islands, versus04, by_size, summary):
    settings = summary['settings']
    cen = central(metrics, settings['w_s_main_m_per_s'], settings['q_star'])
    key = (float(settings['main_width_m']), 'b')
    grid = run / f'grid_w{key[0]:g}_b_agreement.tif'
    if key not in cen or not versus04 or not grid.exists():
        print('no comparison with Stage 04 in this run; fig5 skipped')
        return
    r = cen[key]
    here = lambda x: float(x['w_m']) == key[0] and x['case'] == r['case']   # noqa: E731
    v = [x for x in versus04 if here(x)][0]
    code, T = pc.read(grid, decimate=2)
    ext = pc.extent(T, code.shape)
    aspect = (ext[3] - ext[2]) / (ext[1] - ext[0])
    w_left, w_map = 5.6, 6.0 / aspect
    fig = plt.figure(figsize=(w_left + w_map + 0.6, 6.8), constrained_layout=True)
    gs = fig.add_gridspec(2, 2, width_ratios=[w_left, w_map])
    ax1, ax2, ax3 = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[:, 1])

    # a: share of the platform farther than d, against an exponential with scale L = A / P_w
    for w in (3.0, 5.0):
        rr = [x for x in curve if float(x['w_m']) == w and float(x['d_q_m']) <= 300]
        d = [float(x['d_q_m']) for x in rr]
        ax1.semilogy(d, [100 * float(x['low_share']) for x in rr], color=COLOR[w], lw=2.0)
        ax1.semilogy(d, [100 * float(x['exp_minus_d_over_L']) for x in rr], color=COLOR[w], lw=1.0, ls='--')
    scales = ' and '.join(f"{summary['widths'][f'w{w:g}']['L_m']:.0f}" for w in (3.0, 5.0))
    handles = [Line2D([], [], color=COLOR[w], lw=2.0, label=f'{w:g} m network, measured') for w in (3.0, 5.0)]
    handles.append(Line2D([], [], color=INK2, lw=1.0, ls='--', label=f'exp($-d/L$) with $L = A/P_w$ = {scales} m'))
    ax1.legend(handles=handles, fontsize=7.5, frameon=False, loc='upper right')
    ax1.set_xlim(0, 300); ax1.set_ylim(0.7, 100)
    ax1.yaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:g}'))
    ax1.set_xlabel('Distance $d$ from the nearest supply bank (m)', fontsize=8.5)
    ax1.set_ylabel('Platform farther than $d$ (%)', fontsize=8.5)
    ax1.text(0.03, 0.12, 'If $S(d) = e^{-d/L}$, then $S^\\Lambda = e^{-d/L_D}$ with $L_D = L/\\Lambda$',
             transform=ax1.transAxes, fontsize=7.5, color=INK2)
    tidy(ax1, 'a  Distance from supply is close to exponential out to about 150 m')

    # b: low-supply share of each island
    rr = [x for x in islands if here(x)]
    area = np.array([float(x['area_ha']) for x in rr])
    s_star = 100 * settings['q_star'] ** (1 / settings['stage04_lambda'])
    ax2.axhline(s_star, color=ONLY_04, lw=1.6, label=f'per island (Stage 04): {s_star:.1f} % of each island, set by the closure')
    ax2.scatter(area, [100 * float(x['low_share']) for x in rr], s=26, facecolor=ONLY_05, edgecolor='white', lw=0.5,
                zorder=3, label=f'one $L_D$ (Stage 05): share of the island farther than {num(r, "d_q_m"):.0f} m')
    sizes = [x for x in by_size if here(x)]
    limits = [float(x) for x in settings['island_size_limits_ha']]
    for x in limits:
        ax2.axvline(x, color='#c3c2b7', lw=1, ls=':')
    lo, hi = 0.004, 800.0
    for x, a, b in zip(sizes, [lo] + limits, limits + [hi]):
        if int(x['islands']):
            ax2.text(np.sqrt(a * b), 76, f"{int(x['islands'])} islands\none $L_D$: {100 * num(x, 'low_share_one_L_D'):.1f} %",
                     fontsize=7.5, color=INK2, ha='center', va='top')
    ax2.set_xscale('log'); ax2.set_xlim(lo, hi); ax2.set_ylim(-3, 78)
    ax2.xaxis.set_major_formatter(FuncFormatter(lambda y, _: f'{y:g}'))
    ax2.set_xlabel('Island area (ha)', fontsize=8.5)
    ax2.set_ylabel('Low-supply share of the island (%)', fontsize=8.5)
    ax2.legend(fontsize=7.5, frameon=False, loc='center left', bbox_to_anchor=(0.0, 0.42))
    tidy(ax2, 'b  One $L_D$ leaves small islands supplied')

    # c: where the low-supply label differs
    classes = [(BOTH_SUPPLIED, 'supplied under both', 'supplied_in_both'), (BOTH_LOW, 'low supply under both', 'low_in_both'),
               (ONLY_04, 'low supply only per island (Stage 04)', 'low_only_per_island'),
               (ONLY_05, 'low supply only with one $L_D$ (Stage 05)', 'low_only_one_L_D')]
    pc.classed(ax3, np.where(code > 0, code - 0.5, np.nan), [0, 1, 2, 3, 4], [c for c, _, _ in classes], ext)
    pc.style_map(ax3, ext)
    pc.scalebar(ax3, ext)
    fig.legend(handles=[Patch(color=c, label=f'{l}: {100 * float(v[k]):.1f} % of the platform') for c, l, k in classes],
               loc='outside lower right', ncol=2, fontsize=8, frameon=False,
               title=f'{key[0]:g} m network, $w_s$ = {settings["w_s_main_m_per_s"] * 1e4:g} × 10$^{{-4}}$ m/s, '
                     f'$q^*$ = {settings["q_star"]:g}', title_fontsize=8, alignment='left')
    ax3.set_title(f'c  Same low-supply label on {100 * float(v["same_label"]):.1f} % of the platform',
                  fontsize=10, loc='left', color=INK)
    fig.savefig(run / 'fig5_stage04_comparison.png', dpi=200, bbox_inches='tight')
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--run', required=True)
    a = ap.parse_args()
    run = Path(a.run)
    summary = json.loads((run / 'summary.json').read_text())
    settings = summary['settings']
    metrics, sweep, curve = rows(run / 'metrics.csv'), rows(run / 'sweep_ws.csv'), rows(run / 'curve_low_share.csv')
    patches, islands = rows(run / 'patches.csv'), rows(run / 'islands.csv')
    versus04 = rows(run / 'stage04_comparison.csv') if (run / 'stage04_comparison.csv').exists() else []
    by_size = rows(run / 'islands_by_size.csv') if (run / 'islands_by_size.csv').exists() else []
    fig_low_share(run, metrics, sweep, curve, settings)
    fig_maps(run, metrics, patches, settings)
    fig_patch_metrics(run, metrics, settings)
    fig_stage04_comparison(run, metrics, curve, islands, versus04, by_size, summary)
    print('figures written to', run)


if __name__ == '__main__':
    main()
