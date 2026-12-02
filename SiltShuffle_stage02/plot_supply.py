"""Stage 02 inspection figures (PNG + PDF). No geometry is modified.

Colour roles (validated with the dataviz palette checks):
  q magnitude      one-hue blue ramp, dark = higher supply index
  low-supply zone  orange; ordinal orange ramp when several Lambda are shown
  pilot            blue line      parallel control  aqua line
  equal-area disk  muted gray reference line
"""
from pathlib import Path

import numpy as np
import shapely
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, PathPatch
from matplotlib.path import Path as MPath

from supply_closure import supply_index, threshold_exceedance

INK, INK2, MUTED = '#0b0b0b', '#52514e', '#898781'
GRID, AXIS, OUTSIDE = '#e1e0d9', '#c3c2b7', '#f3f2ef'
PILOT, CONTROL, DISK = '#2a78d6', '#1baf7a', '#898781'
LOW = '#eb6834'
LOW_RAMP = ['#f2a07c', '#eb6834', '#c04a1a', '#7f2e0d']   # light -> dark
BLUE_STEPS = ['#cde2fb', '#b7d3f6', '#9ec5f4', '#86b6ef', '#6da7ec', '#5598e7', '#3987e5',
              '#2a78d6', '#256abf', '#1c5cab', '#184f95', '#104281', '#0d366b']
Q_CMAP = LinearSegmentedColormap.from_list('q_blue', BLUE_STEPS)
_SLIDE = False   # slide mode: larger type, no figure titles, footnotes or metric captions


def _fs(size):
    return size * 1.35 if _SLIDE else size


def _figsize(w, h):
    return (w * 1.1, h * 1.15) if _SLIDE else (w, h)


def _suptitle(fig, text, **kw):
    if not _SLIDE:
        fig.suptitle(text, **kw)


def _footnote(fig, x, y, text, **kw):
    if not _SLIDE:
        fig.text(x, y, text, **kw)


def _style():
    plt.rcParams.update({
        'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
        'font.size': _fs(10), 'axes.edgecolor': AXIS, 'axes.linewidth': 0.8, 'axes.labelcolor': INK2,
        'xtick.color': INK2, 'ytick.color': INK2, 'xtick.major.size': 3, 'ytick.major.size': 3,
        'axes.titlesize': _fs(11), 'axes.titleweight': 'bold', 'axes.titlecolor': INK, 'axes.titlelocation': 'left',
        'axes.titlepad': 8, 'legend.frameon': False, 'pdf.fonttype': 42, 'savefig.facecolor': 'white'})


def _save(fig, out, name):
    fig.savefig(Path(out) / f'{name}.png', dpi=200, bbox_inches='tight')
    if not _SLIDE:
        fig.savefig(Path(out) / f'{name}.pdf', bbox_inches='tight')
    plt.close(fig)


def _extent(grid, origin):
    h = grid['resolution_m']
    x0 = grid['left'] - origin[0]
    y1 = grid['top'] - origin[1]
    return (x0, x0 + grid['width'] * h, y1 - grid['height'] * h, y1)


def _outline(ax, poly, origin, colour=INK2, lw=0.6):
    for ring in [poly.exterior, *poly.interiors]:
        xy = np.asarray(ring.coords)[:, :2] - np.asarray(origin)
        ax.plot(xy[:, 0], xy[:, 1], color=colour, lw=lw, solid_joinstyle='round')


def _map_axes(ax, title):
    ax.set_aspect('equal')
    ax.set_facecolor(OUTSIDE)
    ax.set_title(title)
    ax.tick_params(length=2)
    for s in ax.spines.values():
        s.set_color(AXIS)


def _q_image(ax, grid, s, lam, origin, q_star, outline_poly=None):
    q = supply_index(s, lam)
    im = ax.imshow(np.ma.masked_invalid(q), extent=_extent(grid, origin), origin='upper',
                   cmap=Q_CMAP, vmin=0, vmax=1, interpolation='nearest')
    low = np.where(grid['valid'], (q < q_star).astype(float), np.nan)
    ex = _extent(grid, origin)
    h = grid['resolution_m']
    xs = np.linspace(ex[0] + h / 2, ex[1] - h / 2, grid['width'])
    ys = np.linspace(ex[3] - h / 2, ex[2] + h / 2, grid['height'])
    ax.contour(xs, ys, np.nan_to_num(low, nan=0.0), levels=[0.5], colors=[LOW], linewidths=1.4)
    if outline_poly is not None:
        _outline(ax, outline_poly, origin)
    return im


def make_figures(out, poly, grids, s_grids, s_flow, control_grids, controls, rows, scale_rows, curves,
                 h0, lam0, q0, lambdas, slide=False):
    """Write the four Stage 02 figures; slide=True gives larger type and no titles/captions."""
    global _SLIDE
    _SLIDE = bool(slide)
    _style()
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)
    g0 = grids[h0]
    origin = (np.floor(poly.bounds[0] / 100) * 100, np.floor(poly.bounds[1] / 100) * 100)

    def row(case, closure='platform', h=h0, lam=lam0, qs=q0, conn=8):
        for r in rows:
            if (r['case'], r['closure'], r['resolution_m'], r['lambda'], r['q_star'], r['connectivity']) == \
                    (case, closure, h, lam, qs, conn):
                return r
        raise KeyError(case)

    pr = row('pilot')
    # ------------------------------------------------------------ Figure 1
    fig, axes = plt.subplots(1, 2, figsize=_figsize(11.2, 5.6), layout='constrained')
    im = _q_image(axes[0], g0, s_grids[h0], lam0, origin, q0, poly)
    _map_axes(axes[0], f'a  Supply index q = S(d)$^{{{lam0:g}}}$')
    axes[0].set_xlabel('Easting offset (m)'); axes[0].set_ylabel('Northing offset (m)')
    cb = fig.colorbar(im, ax=axes[0], shrink=0.72, pad=0.02)
    cb.set_label('q (relative to bank water)', color=INK2); cb.outline.set_edgecolor(AXIS)
    axes[0].legend(handles=[Line2D([0], [0], color=LOW, lw=1.4, label=f'q = {q0:g} contour (low supply inside)')],
                   loc='upper center', bbox_to_anchor=(0.5, -0.11), fontsize=_fs(8.5))
    ax = axes[1]
    base = np.where(g0['valid'], 1.0, np.nan)
    ax.imshow(np.ma.masked_invalid(base), extent=_extent(g0, origin), origin='upper',
              cmap=ListedColormap(['#dcdbd5']), vmin=0, vmax=2, interpolation='nearest')
    lam_sorted = sorted(lambdas, reverse=True)           # largest zone first (lightest)
    colours = dict(zip(lam_sorted, LOW_RAMP[-len(lam_sorted):] if len(lam_sorted) <= 4 else LOW_RAMP))
    handles = []
    for lam in lam_sorted:
        q = supply_index(s_grids[h0], lam)
        zone = np.where(g0['valid'] & (q < q0), 1.0, np.nan)
        ax.imshow(np.ma.masked_invalid(zone), extent=_extent(g0, origin), origin='upper',
                  cmap=ListedColormap([colours[lam]]), vmin=0, vmax=2, interpolation='nearest')
        r = row('pilot', lam=lam)
        handles.append(Patch(facecolor=colours[lam],
                             label=f'Λ = {lam:g}: d > {r["d_star_m"]:.1f} m  ({100 * r["low_fraction"]:.1f}% of area)'))
    _outline(ax, poly, origin)
    _map_axes(ax, f'b  Low-supply zone q < {q0:g} for each Λ')
    ax.set_xlabel('Easting offset (m)')
    ax.legend(handles=handles, loc='upper center', bbox_to_anchor=(0.5, -0.11), ncol=2, fontsize=_fs(8.5),
              title='Nested low-supply zones (q < q*)', title_fontsize=_fs(8.5))
    _suptitle(fig, 'Pilot FID 69: predicted supply under S(d) = A(distance > d) / A_platform', fontsize=12.5,
                 color=INK, x=0.01, ha='left')
    _footnote(fig, 0.01, -0.07, f'{h0:g} m grid; all mapped boundary segments treated as sources (standalone component; '
             f'roles not yet verified against imagery). Origin E {origin[0]:,.0f} m, N {origin[1]:,.0f} m, EPSG:32617.',
             fontsize=_fs(8), color=MUTED, ha='left')
    _save(fig, out, 'supply_maps')

    # ------------------------------------------------------------ Figure 2
    fig, axes = plt.subplots(1, 2, figsize=_figsize(11.2, 4.6), layout='constrained')
    ax = axes[0]
    d = curves['distance_m']
    primary = controls[0]
    s_star = threshold_exceedance(q0, lam0)
    ax.plot(d, curves['equal_area_disk_S_analytic'], color=DISK, lw=1.4)
    ax.plot(d, curves[f'{primary[0]}_S_analytic'], color=CONTROL, lw=2)
    ax.plot(d, curves[f'pilot_S_{h0:g}m'], color=PILOT, lw=2)
    band = [c for c in controls if c[0].startswith('parallel_bank')]
    if len(band) > 1:
        lo = np.min([curves[f'{c[0]}_S_analytic'] for c in band], axis=0)
        hi = np.max([curves[f'{c[0]}_S_analytic'] for c in band], axis=0)
        ax.fill_between(d, lo, hi, color=CONTROL, alpha=0.12, lw=0)
    ax.axhline(s_star, color=AXIS, lw=0.8)
    ax.text(1, s_star + 0.012, f'S* = {s_star:.3f}\n(q = q*)', ha='left', va='bottom',
            fontsize=_fs(8.5), color=INK2)
    cr = row(primary[0])
    for r, c in [(pr, PILOT), (cr, CONTROL)]:
        ax.plot([r['d_star_m']], [s_star], 'o', ms=6, color=c, mec='white', mew=1.5, zorder=5)
    ax.annotate(f'pilot\nd* = {pr["d_star_m"]:.1f} m', (pr['d_star_m'], s_star),
                xytext=(pr['d_star_m'] + 6, s_star + 0.07), textcoords='data', fontsize=_fs(8.5), color=INK,
                va='bottom', arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.6))
    ax.annotate(f'parallel\nd* = {cr["d_star_m"]:.1f} m', (cr['d_star_m'], s_star),
                xytext=(1, s_star - 0.2), textcoords='data', fontsize=_fs(8.5), color=INK, ha='left',
                va='top', arrowprops=dict(arrowstyle='-', color=MUTED, lw=0.6))
    W = primary[1]
    ax.text(W / 2 + 1, 0.03, f'parallel strips\nW = {W:.1f} m', fontsize=_fs(8.5), color=INK2)
    ax.text(pr['d_max_m'] - 1, 0.06, 'pilot', fontsize=_fs(8.5), color=INK2, ha='right')
    radius = np.sqrt(pr['platform_area_m2'] / np.pi)
    xd = 0.25 * d[-1]
    ax.text(xd, (1 - xd / radius) ** 2 + 0.03, f'equal-area disk (R = {radius:.0f} m)', fontsize=_fs(8.5),
            color=INK2, va='bottom')
    ax.set_xlim(0, d[-1]); ax.set_ylim(0, 1.0)
    ax.set_xlabel('Distance to nearest mapped bank, d (m)'); ax.set_ylabel('S(d) = fraction of platform farther than d')
    ax.grid(color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_title('a  Exceedance S(d): pilot vs matched references')
    ax.legend(handles=[Line2D([0], [0], color=PILOT, lw=2, label=f'Pilot ({h0:g} m grid)'),
                       Line2D([0], [0], color=CONTROL, lw=2, label='Parallel strips, equal channel density'),
                       Patch(facecolor=CONTROL, alpha=0.12, label='  W range from bank-length scale'),
                       Line2D([0], [0], color=DISK, lw=1.4, label='Equal-area disk')],
              loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=1 if _SLIDE else 2, fontsize=_fs(8.5))
    ax = axes[1]
    lams = sorted(lambdas)
    pd_ = [row('pilot', lam=l)['d_star_m'] for l in lams]
    pm = [row('pilot', lam=l)['d_max_m'] for l in lams]
    cd_ = [row(primary[0], lam=l)['d_star_m'] for l in lams]
    cm = [row(primary[0], lam=l)['d_max_m'] for l in lams]
    x = np.arange(len(lams))
    for xi, a_, b_ in zip(x, pd_, pm):
        ax.plot([xi - 0.12, xi - 0.12], [a_, b_], color=PILOT, lw=6, solid_capstyle='butt', alpha=0.9)
    for xi, a_, b_ in zip(x, cd_, cm):
        ax.plot([xi + 0.12, xi + 0.12], [a_, b_], color=CONTROL, lw=6, solid_capstyle='butt', alpha=0.9)
    for xi, a_, b_ in zip(x, pd_, cd_):
        ax.text(xi - 0.2, a_, f'{a_:.0f}', ha='right', va='center', fontsize=_fs(8), color=INK2)
        ax.text(xi + 0.2, b_, f'{b_:.0f}', ha='left', va='center', fontsize=_fs(8), color=INK2)
    ax.set_xticks(x, [f'Λ = {l:g}' for l in lams])
    ax.set_xlim(-0.6, len(lams) - 0.4)
    ax.set_ylim(0, max(pm) * 1.12)
    ax.set_ylabel('Distance from nearest bank (m)')
    ax.grid(axis='y', color=GRID, lw=0.6); ax.set_axisbelow(True)
    ax.set_title(f'b  Depth of the low-supply zone (q < {q0:g})')
    ax.legend(handles=[Line2D([0], [0], color=PILOT, lw=6, label='Pilot: from d* to deepest cell'),
                       Line2D([0], [0], color=CONTROL, lw=6, label='Parallel strips: from d* to W/2')],
              loc='upper center', bbox_to_anchor=(0.5, -0.14), ncol=1 if _SLIDE else 2, fontsize=_fs(8.5))
    ax.text(x[-1] - 0.12, pm[-1] + 1.2, f'deepest pilot cell {pm[-1]:.0f} m', ha='center', va='bottom',
            fontsize=_fs(8), color=INK2)
    _save(fig, out, 'supply_curves')

    # ------------------------------------------------------------ Figure 3
    cg = control_grids[(primary[0], h0)]
    fig = plt.figure(figsize=_figsize(11.2, 5.4), layout='constrained')
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1])
    ax0 = fig.add_subplot(gs[0]); ax1 = fig.add_subplot(gs[1])
    _q_image(ax0, g0, s_grids[h0], lam0, origin, q0, poly)
    _map_axes(ax0, f'a  Mapped pilot ({pr["platform_area_m2"] / 1e4:.2f} ha)')
    s_c = np.full(cg['distance'].shape, np.nan)
    from supply_closure import exceedance_grid
    s_c = exceedance_grid(cg['distance'], cg['valid'])
    im = _q_image(ax1, cg, s_c, lam0, (0.0, 0.0), q0)
    for k in range(cg['n_strips'] + 1):
        ax1.plot([0, cg['strip_length_m']], [k * cg['strip_width_m']] * 2, color=INK2, lw=0.6)
    _map_axes(ax1, f'b  Parallel control: {cg["n_strips"]} strips, W = {cg["strip_width_m"]:.1f} m')
    span = max(g0['width'] * h0, g0['height'] * h0, cg['width'] * h0, cg['height'] * h0) * 1.02
    for ax, gr, org in [(ax0, g0, origin), (ax1, cg, (0.0, 0.0))]:
        ex = _extent(gr, org)
        cx, cy = (ex[0] + ex[1]) / 2, (ex[2] + ex[3]) / 2
        ax.set_xlim(cx - span / 2, cx + span / 2); ax.set_ylim(cy - span / 2, cy + span / 2)
        ax.set_xlabel('m')
    ax0.set_ylabel('m')
    cb = fig.colorbar(im, ax=[ax0, ax1], shrink=0.7, pad=0.01)
    cb.set_label(f'q = S$^{{{lam0:g}}}$', color=INK2); cb.outline.set_edgecolor(AXIS)
    rp, rc = pr, row(primary[0])
    for ax, r, extra in [(ax0, rp, ''), (ax1, rc, f'\nper strip: {rc["largest_patch_m2"]:,.0f} m²')]:
        txt = (f'low-supply patches (8-conn): {r["n_patches"]}\n'
               f'largest: {r["largest_patch_m2"] / 1e4:.2f} ha ({100 * r["largest_patch_fraction"]:.1f}%)\n'
               f'd* = {r["d_star_m"]:.1f} m   max depth = {r["depth_max_m"]:.1f} m{extra}')
        if not _SLIDE:
            ax.text(0.0, -0.13, txt, transform=ax.transAxes, fontsize=_fs(8.5), color=INK, va='top')
    _suptitle(fig, f'Same area, equal channel density, Λ = {lam0:g}, q* = {q0:g}: '
                 'one deep core vs thin parallel bands', fontsize=12.5, x=0.01, ha='left', color=INK)
    _footnote(fig, 0.01, 0.0, 'Orange contour: q = q*. Parallel layout (strip count, length) is a choice; '
             'S(d), d* and depth do not depend on it, patch count does.', fontsize=_fs(8), color=MUTED, ha='left')
    _save(fig, out, 'pilot_vs_parallel')

    # ------------------------------------------------------------ Figure 4
    fig, axes = plt.subplots(1, 2, figsize=_figsize(11.2, 5.4), layout='constrained')
    im = _q_image(axes[0], g0, s_grids[h0], lam0, origin, q0, poly)
    _map_axes(axes[0], 'a  Planned: platform-normalized S')
    _q_image(axes[1], g0, s_flow, lam0, origin, q0, poly)
    _map_axes(axes[1], 'b  Exploratory: flow-path-normalized S')
    fr = row('pilot', closure=next(r['closure'] for r in rows if r['closure'].startswith('flowpath')))
    for ax, r in [(axes[0], pr), (axes[1], fr)]:
        if not _SLIDE:
            ax.text(0.0, -0.12, f'low-supply area {100 * r["low_fraction"]:.1f}%; patches (8-conn): {r["n_patches"]}, '
                    f'largest {100 * r["largest_patch_fraction"]:.1f}%\n'
                    f'nearest low-supply cell: {r["d_star_m"]:.1f} m from bank',
                    transform=ax.transAxes, fontsize=_fs(8.5), color=INK, va='top')
        ax.set_xlabel('Easting offset (m)')
    axes[0].set_ylabel('Northing offset (m)')
    cb = fig.colorbar(im, ax=axes, shrink=0.7, pad=0.01)
    cb.set_label(f'q = S$^{{{lam0:g}}}$', color=INK2); cb.outline.set_edgecolor(AXIS)
    _suptitle(fig, 'Closure-structure check: same distances, different normalization', fontsize=12.5,
                 x=0.01, ha='left', color=INK)
    _footnote(fig, 0.01, 0.0, 'Flow paths: cells grouped by the 5 m bank station holding their nearest boundary segment '
             '(straight rays to the medial axis). Identical for parallel strips; exploratory only.',
             fontsize=_fs(8), color=MUTED, ha='left')
    _save(fig, out, 'closure_structure_check')
