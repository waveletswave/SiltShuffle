"""Figures for the Stage 03 notebook (matplotlib, static).

Colour roles
  platform        #e1e0d9 (neutral)        water / surface  #fcfcfb
  loop channels   #52514e (neutral ink)    Strahler order 1-4: blue ordinal ramp
  removal width   orange ordinal ramp (validated light-end contrast >= 2:1)
"""
from __future__ import annotations

import numpy as np
import shapely
import matplotlib.pyplot as plt
import matplotlib.patheffects as pe
from matplotlib.collections import LineCollection
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle

import centerline_order as co

SURFACE = '#fcfcfb'
PLATFORM = '#e1e0d9'
INK = '#0b0b0b'
INK2 = '#52514e'
MUTED = '#898781'
GRID = '#e1e0d9'
ORDER_COLORS = {1: '#86b6ef', 2: '#3987e5', 3: '#1c5cab', 4: '#0d366b', 5: '#0d366b'}
REMOVAL_COLORS = ['#f3906c', '#e56635', '#be4b19', '#8e350e']
LOW = '#2a78d6'
SUPPLIED = '#c3c2b7'
LOW_LARGEST = '#0d366b'

plt.rcParams.update({
    'font.family': 'sans-serif', 'font.size': 10, 'axes.edgecolor': MUTED, 'axes.labelcolor': INK2,
    'xtick.color': MUTED, 'ytick.color': MUTED, 'axes.titlesize': 11, 'axes.titleweight': 'bold',
    'axes.titlecolor': INK, 'axes.spines.top': False, 'axes.spines.right': False,
    'figure.facecolor': 'white', 'savefig.facecolor': 'white', 'legend.frameon': False,
})


def _map_axes(ax, xlim, ylim, scalebar=True, sb_len=None):
    ax.set_xlim(*xlim)
    ax.set_ylim(*ylim)
    ax.set_aspect('equal')
    ax.set_xticks([])
    ax.set_yticks([])
    for s in ax.spines.values():
        s.set_visible(True)
        s.set_color(MUTED)
        s.set_linewidth(0.6)
    if scalebar:
        span = xlim[1] - xlim[0]
        L = sb_len or (100 if span < 700 else 500 if span < 3000 else 2000)
        x0 = xlim[0] + 0.05 * span
        y0 = ylim[0] + 0.05 * (ylim[1] - ylim[0])
        halo = [pe.withStroke(linewidth=4, foreground='white')]
        ax.plot([x0, x0 + L], [y0, y0], color=INK, lw=2, solid_capstyle='butt', path_effects=halo, zorder=10)
        ax.text(x0 + L / 2, y0 + 0.015 * (ylim[1] - ylim[0]), f'{L:g} m' if L < 1000 else f'{L/1000:g} km',
                ha='center', va='bottom', fontsize=8.5, color=INK, path_effects=halo, zorder=10)


def base_layer(ax, area):
    """Platform grey, water white (raster of the test domain)."""
    img = np.where(area.water, 0, 1)
    ax.imshow(img, extent=area.grid.extent, cmap=ListedColormap([SURFACE, PLATFORM]), vmin=0, vmax=1,
              interpolation='nearest', zorder=0)


def centerline_collection(G, lw_scale=1.0, classes=('core', 'tree', 'edge_cut', 'reticulated'),
                          trim_mouths=True):
    """Centerlines as a LineCollection. With trim_mouths, the part of each creek's first
    segment that lies inside the receiving loop channel (within its half-width) is not drawn."""
    segs, cols, lws = [], [], []
    grid = G.graph['grid']
    rr, cc = G.graph['rr'], G.graph['cc']
    for (u, v, k), ls in co.lines_for_export(G):
        d = G.edges[u, v, k]
        c = d.get('cls')
        if c not in classes:
            continue
        if trim_mouths and c == 'tree' and d.get('is_root_edge') and d.get('down') is not None:
            path = co.oriented_path(G, u, v, k, d['down'])
            s = co.cumulative_length(G, path)
            keep = s >= max(G.nodes[d['down']]['R'] - grid.h, 0.0)
            if keep.sum() >= 2:
                x, y = grid.xy(rr[path[keep]], cc[path[keep]])
                ls = shapely.linestrings(np.c_[x, y])
        if c == 'tree' and d.get('order') is not None:
            col = ORDER_COLORS[min(int(d['order']), 5)]
            lw = (0.7 + 0.35 * int(d['order'])) * lw_scale
        elif c == 'core':
            col, lw = INK2, 1.1 * lw_scale
        else:
            col, lw = MUTED, 0.6 * lw_scale
        segs.append(np.asarray(ls.coords))
        cols.append(col)
        lws.append(lw)
    return LineCollection(segs, colors=cols, linewidths=lws, capstyle='round', zorder=3)


def order_legend(ax, max_order, loc='lower right', title=None, extra=()):
    handles = [Line2D([], [], color=ORDER_COLORS[o], lw=0.7 + 0.35 * o + 0.6, label=f'order {o}')
               for o in range(1, max_order + 1)]
    handles.append(Line2D([], [], color=INK2, lw=1.6, label='loop channel (no order)'))
    handles.extend(extra)
    leg = ax.legend(handles=handles, loc=loc, fontsize=8.5, title=title, title_fontsize=8.5,
                    frameon=True, facecolor='white', edgecolor='none', framealpha=0.9)
    return leg


def removal_width_raster(masks):
    """Smallest w (index into sorted widths) at which each cell is removed; -1 never."""
    ws = sorted(masks)
    out = np.full(next(iter(masks.values())).shape, -1, dtype=np.int16)
    for i, w in reversed(list(enumerate(ws))):
        out[masks[w]] = i
    return out, ws


def removal_classes_image(masks, edges=(2, 5, 10, 20)):
    """Class 0..3 for removal at <=2, 2-5, 5-10, 10-20 m; -1 otherwise."""
    cls = np.full(next(iter(masks.values())).shape, -1, dtype=np.int8)
    prev = None
    for i, w in enumerate(edges):
        m = masks[w] if prev is None else (masks[w] & ~masks[prev])
        cls[m] = i
        prev = w
    return cls


def draw_removal(ax, area, cls_img, edges=(2, 5, 10, 20)):
    base_layer(ax, area)
    rgba = np.zeros(cls_img.shape + (4,))
    from matplotlib.colors import to_rgba
    for i, c in enumerate(REMOVAL_COLORS):
        rgba[cls_img == i] = to_rgba(c)
    ax.imshow(rgba, extent=area.grid.extent, interpolation='nearest', zorder=1)
    labels = [f'removed at w ≤ {edges[0]:g} m'] + [f'removed at {a:g} < w ≤ {b:g} m' for a, b in zip(edges[:-1], edges[1:])]
    return [Patch(facecolor=c, label=l) for c, l in zip(REMOVAL_COLORS, labels)]


def fig_footprint(fp, windows, small_missing=None):
    fig, ax = plt.subplots(figsize=(5.6, 9.2), constrained_layout=True)
    from shapely.plotting import plot_polygon
    plot_polygon(fp.platform, ax=ax, add_points=False, facecolor=PLATFORM, edgecolor='none')
    handles = [Patch(facecolor=PLATFORM, label='mapped platform (Full)')]
    if small_missing is not None and not small_missing.is_empty:
        plot_polygon(small_missing, ax=ax, add_points=False, facecolor='none', edgecolor=MUTED,
                     hatch='////', linewidth=0.0)
        handles.append(Patch(facecolor='white', edgecolor=MUTED, hatch='////', label='not in Small'))
    for name, (x0, y0, x1, y1) in windows.items():
        ax.add_patch(Rectangle((x0, y0), x1 - x0, y1 - y0, fill=False, ec=INK, lw=1.4))
        ax.text(x1 + 150, (y0 + y1) / 2, name, ha='left', va='center', fontsize=11, color=INK, fontweight='bold')
    handles.append(Patch(facecolor='none', edgecolor=INK, label='test area (1.6 km)'))
    b = fp.platform.bounds
    _map_axes(ax, (b[0] - 300, b[2] + 900), (b[1] - 300, b[3] + 300))
    ax.set_title('North Inlet mapped platform', loc='left')
    ax.legend(handles=handles, loc='upper left', fontsize=8.5)
    return fig


def fig_removal_window(area, cls_img, title):
    fig, ax = plt.subplots(figsize=(9.5, 9.5), constrained_layout=True)
    handles = draw_removal(ax, area, cls_img)
    w = area.window
    _map_axes(ax, (w[0], w[2]), (w[1], w[3]))
    ax.set_title(title, loc='left')
    ax.legend(handles=handles + [Patch(facecolor=SURFACE, edgecolor=MUTED, label='water kept at w = 20 m'),
                                 Patch(facecolor=PLATFORM, label='mapped platform')],
              loc='lower right', fontsize=8.5, frameon=True, facecolor='white', edgecolor='none', framealpha=0.92)
    return fig


def fig_zoom_compare(area, cls_img, box_xy, size=500):
    x0, y0 = box_xy
    fig, axs = plt.subplots(1, 2, figsize=(13, 6.6), constrained_layout=True)
    handles = draw_removal(axs[0], area, cls_img)
    _map_axes(axs[0], (x0, x0 + size), (y0, y0 + size))
    axs[0].set_title('(a) Width rule: removal threshold of each channel', loc='left')
    axs[0].legend(handles=handles, loc='lower right', fontsize=8.5, frameon=True, facecolor='white',
                  edgecolor='none', framealpha=0.92)
    base_layer(axs[1], area)
    axs[1].add_collection(centerline_collection(area.G, lw_scale=1.4))
    _map_axes(axs[1], (x0, x0 + size), (y0, y0 + size))
    axs[1].set_title('(b) Centerlines: Strahler order of blind creeks', loc='left')
    mo = max([r['order'] for r in area.edges if r['cls'] == 'tree' and r['order']] or [1])
    order_legend(axs[1], mo)
    return fig


def fig_orders_window(area, title):
    fig, ax = plt.subplots(figsize=(9.5, 9.5), constrained_layout=True)
    base_layer(ax, area)
    ax.add_collection(centerline_collection(area.G, lw_scale=0.8))
    w = area.window
    _map_axes(ax, (w[0], w[2]), (w[1], w[3]))
    ax.set_title(title, loc='left')
    mo = max([r['order'] for r in area.edges if r['cls'] == 'tree' and r['order']] or [1])
    cut = any(r['cls'] == 'edge_cut' and r.get('in_window', True) for r in area.edges)
    order_legend(ax, mo, extra=[Line2D([], [], color=MUTED, lw=1.0, label='cut by test-area edge')] if cut else ())
    return fig


SULLIVAN_MOUTH = {1: (4.4, 2.9), 2: (5.9, 2.7), 3: (7.6, 2.9), 4: (10.5, 4.1), 5: (16.1, 2.8)}


def fig_width_by_order(tables):
    """tables: {area name: list of edge rows}. Box plots of median width per order."""
    names = list(tables)
    fig, axs = plt.subplots(1, len(names) + 1, figsize=(4.0 * (len(names) + 1), 4.6), sharey=True,
                            constrained_layout=True)
    for ax, name in zip(axs, names):
        rows = [r for r in tables[name] if r['in_window'] and r['cls'] == 'tree' and r['order']]
        orders = sorted({int(r['order']) for r in rows})
        data = [[r['width_median_m'] for r in rows if r['order'] == o] for o in orders]
        bp = ax.boxplot(data, positions=orders, widths=0.55, patch_artist=True, showfliers=False,
                        medianprops={'color': INK, 'lw': 1.6}, whiskerprops={'color': MUTED},
                        capprops={'color': MUTED}, boxprops={'edgecolor': 'none'})
        for patch, o in zip(bp['boxes'], orders):
            patch.set_facecolor(ORDER_COLORS[o])
        for o, d in zip(orders, data):
            ax.text(o, 52, f'n={len(d)}', ha='center', va='top', fontsize=8, color=INK2)
        ax.set_title(f'Test area {name}', loc='left')
        ax.set_xlabel('Strahler order (blind creeks)')
        ax.set_xticks(orders)
        ax.set_yscale('log')
        ax.grid(axis='y', color=GRID, lw=0.6)
    axs[0].set_ylabel('median width of each segment (m)')
    ax = axs[-1]
    o = np.array(sorted(SULLIVAN_MOUTH))
    m = np.array([SULLIVAN_MOUTH[k][0] for k in o])
    s = np.array([SULLIVAN_MOUTH[k][1] for k in o])
    lo = np.clip(m - s, 0.8, None)
    ax.errorbar(o, m, yerr=[m - lo, s], fmt='D', color=INK2, ms=6, capsize=3, lw=1.2)
    ax.set_title('Sullivan et al. 2019', loc='left')
    ax.set_xlabel('Strahler order (Groves Creek, GA)')
    ax.set_xticks(o)
    ax.grid(axis='y', color=GRID, lw=0.6)
    ax.text(0.03, 0.03, 'mouth width, mean ± 1 s.d.\n(DEM-based creek lines)', transform=ax.transAxes,
            ha='left', va='bottom', fontsize=8.5, color=INK2)
    for a in axs:
        a.set_ylim(0.6, 60)
        a.set_yticks([1, 2, 5, 10, 20, 50])
        a.set_yticklabels(['1', '2', '5', '10', '20', '50'])
    return fig


def _spread(values, min_gap):
    """Shift label positions apart (keeping order) so neighbours are >= min_gap apart."""
    idx = np.argsort(values)
    pos = np.array(values, dtype=float)[idx]
    for i in range(1, len(pos)):
        pos[i] = max(pos[i], pos[i - 1] + min_gap)
    shift = max(pos[-1] - 1.04, 0) if len(pos) else 0
    pos -= shift
    for i in range(len(pos) - 2, -1, -1):
        pos[i] = min(pos[i], pos[i + 1] - min_gap)
    out = np.empty_like(pos)
    out[idx] = pos
    return out


def fig_removal_curves(curves_by_area, mark_w=(5.0,), band=(3.0, 10.0)):
    names = list(curves_by_area)
    fig, axs = plt.subplots(1, len(names), figsize=(4.7 * len(names), 4.5), sharey=True, constrained_layout=True)
    for j, (ax, name) in enumerate(zip(np.atleast_1d(axs), names)):
        curves = curves_by_area[name]
        ws = sorted(curves)
        keys = sorted([k for k in curves[ws[0]][1] if k != 'core'], key=int) + ['core']
        ax.axvspan(*band, color=GRID, alpha=0.6, lw=0, zorder=0)
        for w in mark_w:
            ax.axvline(w, color=INK2, lw=1.0, ls='--', zorder=1)
        ends, labs, handles = [], [], []
        for key in keys:
            y = [curves[w][0].get(key, np.nan) for w in ws]
            if key == 'core':
                h, = ax.plot(ws, y, color=INK2, lw=2, ls=(0, (4, 2)), zorder=3, label='loop channels')
                labs.append('loops')
            else:
                h, = ax.plot(ws, y, color=ORDER_COLORS[min(int(key), 5)], lw=2, marker='o', ms=3.5, zorder=3,
                             label=f'order {key}')
                labs.append(f'order {key}')
            handles.append(h)
            ends.append(y[-1])
        for yl, lab in zip(_spread(ends, 0.055), labs):
            ax.text(ws[-1] * 1.06, yl, lab, fontsize=8.5, color=INK2, va='center', ha='left')
        tot = curves[ws[0]][1]
        ax.set_xscale('log')
        ax.set_xticks([1, 2, 3, 5, 10, 20])
        ax.set_xticklabels(['1', '2', '3', '5', '10', '20'])
        ax.minorticks_off()
        ax.set_xlim(ws[0] * 0.9, ws[-1] * 2.3)
        ax.set_ylim(-0.02, 1.06)
        ax.grid(axis='y', color=GRID, lw=0.6)
        ax.set_xlabel('width threshold w (m)')
        ax.set_title(f'Test area {name}', loc='left')
        lens = '  '.join(f'{"loops" if k == "core" else "o" + str(k)} {tot[k]/1e3:.1f}' for k in keys if k in tot)
        ax.text(0.98, 0.02, f'centerline km: {lens}', transform=ax.transAxes, fontsize=7.5, color=MUTED,
                va='bottom', ha='right')
        if j == 0:
            handles.append(Patch(facecolor=GRID, alpha=0.6, label='sensitivity range'))
            handles.append(Line2D([], [], color=INK2, lw=1.0, ls='--', label='proposed main w'))
            ax.legend(handles=handles, loc='upper left', fontsize=8, frameon=True, facecolor='white',
                      edgecolor='none', framealpha=0.9)
    np.atleast_1d(axs)[0].set_ylabel('share of centerline length removed')
    return fig


def fig_metric_curves(width_rows, order_rows, metrics):
    """Small multiples: one closure metric per panel vs w, order scenarios as reference lines."""
    fig, axs = plt.subplots(1, len(metrics), figsize=(4.4 * len(metrics), 3.9), constrained_layout=True)
    ws = [r['w_m'] for r in width_rows]
    for ax, (key, label, scale) in zip(np.atleast_1d(axs), metrics):
        y = [r[key] * scale for r in width_rows]
        ax.plot(ws, y, color='#2a78d6', lw=2, marker='o', ms=3.5, zorder=3)
        for r in order_rows:
            val = r[key] * scale
            ax.axhline(val, color=INK2, lw=1, ls='--', zorder=2)
            ax.text(ws[-1], val, r['scenario'].replace('<=', '≤'), fontsize=8, color=INK2, va='bottom',
                    ha='right', path_effects=[pe.withStroke(linewidth=3, foreground='white')])
        ax.set_xticks([0, 2, 5, 10, 15, 20])
        ax.set_xlabel('width threshold w (m)')
        ax.set_title(label, loc='left', fontsize=10)
        ax.grid(axis='y', color=GRID, lw=0.6)
        ax.set_xlim(-0.5, ws[-1] + 0.5)
    return fig


def fig_low_supply(area, panels, lam, q_star):
    """panels: list of (title, fields dict from scenario_metrics)."""
    n = len(panels)
    fig, axs = plt.subplots(1, n, figsize=(4.0 * n + 2.2, 4.7), constrained_layout=True)
    w = area.window
    r0, r1, c0, c1 = _window_slices(area)
    g = area.grid
    ext = (g.left + c0 * g.h, g.left + c1 * g.h, g.top - r1 * g.h, g.top - r0 * g.h)
    cmap = ListedColormap([SURFACE, SUPPLIED, LOW, LOW_LARGEST])
    for ax, (title, f) in zip(np.atleast_1d(axs), panels):
        img = np.zeros(area.water.shape, dtype=np.int8)       # 0 channel kept
        img[f['valid']] = 1                                    # platform
        img[f['low']] = 2                                      # low supply
        img[f['largest']] = 3                                  # largest low-supply patch
        ax.imshow(img[r0:r1, c0:c1], extent=ext, cmap=cmap, vmin=0, vmax=3, interpolation='nearest')
        _map_axes(ax, (w[0], w[2]), (w[1], w[3]))
        ax.set_title(title.replace('<=', '≤'), loc='left', fontsize=10)
    np.atleast_1d(axs)[-1].legend(handles=[Patch(facecolor=LOW, label=f'q < {q_star:g}  (Λ = {lam:g})'),
                                           Patch(facecolor=LOW_LARGEST, label='largest connected\nlow-supply patch'),
                                           Patch(facecolor=SUPPLIED, label=f'platform, q ≥ {q_star:g}'),
                                           Patch(facecolor=SURFACE, edgecolor=MUTED, label='channel kept')],
                                  loc='upper left', bbox_to_anchor=(1.02, 1.0), fontsize=8.5)
    return fig


def _window_slices(area):
    m = area.in_window
    rows = np.flatnonzero(m.any(axis=1))
    cols = np.flatnonzero(m.any(axis=0))
    return rows[0], rows[-1] + 1, cols[0], cols[-1] + 1
