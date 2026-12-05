"""Draw the AGU 2026 poster figures from the Stage 07 record run and write them as PDF files.

    cd ~/Desktop/NEXRAD/SiltShuffle
    python SiltShuffle_poster/make_poster_figures.py                  # PDFs in results/poster_agu2026/
    python SiltShuffle_poster/make_poster_figures.py --png            # also a PNG copy of each at 300 dpi
    python SiltShuffle_poster/make_poster_figures.py --only fig1,fig3 # some of the figures

Read only: the Stage 07 record run (results/07_local_basin_length_20261203_local), the geometry and
boundaries that run read, and the Stage 05 and Stage 07 code (with the Stage 03 and 04 code it imports), which
cut the supply-bank pieces as the run did. In this folder: the outlines of Locations 1 and 2 of the Murray et al.
draft (remote_sensing_boxes.geojson, read from the vector paths of the GeoPDF Site_Map.pdf) and, for fig4, the
draft's Figures 7 and 5b as digitized (draft_digitized/draft_fig7_aorg_digitized.csv,
draft_fig7_wedges_digitized.csv, draft_fig5b_digitized.csv).
Nothing in the repository is changed.

    fig1_study_area.pdf             analysed platform, supply banks, banks that are not supply, Locations 1 and 2, with
                                    latitude and longitude on the frame
    fig2_method.pdf                 distance d over the marsh, A and P_w in a zoom window, the decay law, the numbers
    fig3_concentration_maps.pdf     C with one basin length for the marsh, and in Locations 1 and 2 with each
                                    location's own basin length A/P_w
    fig4_locations.pdf              Locations 1 and 2: a, distributions of C (own L and single L); b, c, in the manner
                                    of the draft's Figure 7, the slopes of A_inorg that C gives over each location
                                    beside the draft's wedge (--anchor B writes fig4_locations_anchorB.pdf instead)
    fig5_distributions.pdf          only with --only fig5, not on the poster: distributions of the distance d and of C
    box_stats.csv                   the numbers behind figs 3 to 5
"""
from __future__ import annotations

import argparse
import csv
import glob
import json
import os
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
RUN = ROOT / 'results' / '07_local_basin_length_20261203_local'
GEOMETRY = ROOT / 'results' / '01_geometry_review' / 'derived_geometry.gpkg'
BOUNDARIES = ROOT / 'results' / '04_boundaries_20261201_local' / 'boundaries.gpkg'
OUT = ROOT / 'results' / 'poster_agu2026'
BOXES = HERE / 'remote_sensing_boxes.geojson'
DIGITIZED = HERE / 'draft_digitized'

W_M = 3.0                                # the record run's 3 m network of supply banks (bookkeeping.prepare_width)
# Apex of the draft's A_inorg lines in Figures 5b and 7: D at MHHW (m) and R_SLR (mm/yr); the draft's figures as digitized
# on 3 December 2026 are read from DIGITIZED (load_draft)
F7_APEX = (-0.35, 4.0)
WINDOW = (5760, 3200, 480, 640)          # 1 m grid: first row, first column, rows, columns of the zoom window

# colours
INK, GREY = '#1a1a1a', '#444444'         # text and lines; secondary text
SINGLE = '#1c5cab'                       # the single L of the whole marsh
# Locations 1 and 2 of the Murray et al. draft: red and orange, which stand apart from the viridis and Blues map colours
LOC = {'One': ('1', '#e31a1c'), 'Two': ('2', '#ff8c00')}
MARSH, OTHER = '#b9d5ac', '#dcdcdc'      # analysed platform, other mapped marsh
ROAD, UPLAND = '#4d4d4d', '#9a9a9a'      # fig1: greys, so that they do not compete with the colours of the locations
FALLBACK = False
T0 = time.time()


def log(msg):
    print(f'[{time.time() - T0:6.0f} s] {msg}', flush=True)


def pl(letter):
    """Panel letter in bold (cmr10 has no bold weight, so the fallback uses bold Computer Modern from mathtext)."""
    return r'$\mathbf{%s}$' % letter if FALLBACK else letter


def tx(s):
    """Text for the fallback font (cmr10 has no en dash or degree sign)."""
    if not FALLBACK:
        return s
    return s.replace('–', '-').replace('°', r'$^\circ$').replace('< ', r'$<$ ').replace('> ', r'$>$ ')


# ---------------------------------------------------------------- font and style

def choose_font():
    """Latin Modern Roman (or CMU Serif) if matplotlib knows it or it is found in a TeX or font folder."""
    from matplotlib import font_manager
    for want in ('Latin Modern Roman', 'CMU Serif'):
        files = [f.fname for f in font_manager.fontManager.ttflist if f.name == want]
        if files:
            return want, os.path.dirname(sorted(files)[0])
    patterns = ['/Library/TeX/Root/texmf-dist/fonts/opentype/public/lm/lmroman10-*.otf',
                '/usr/local/texlive/*/texmf-dist/fonts/opentype/public/lm/lmroman10-*.otf',
                '/opt/homebrew/Cellar/texlive/*/share/texmf-dist/fonts/opentype/public/lm/lmroman10-*.otf',
                '/usr/share/texmf/fonts/opentype/public/lm/lmroman10-*.otf',
                '/usr/share/texlive/texmf-dist/fonts/opentype/public/lm/lmroman10-*.otf',
                os.path.expanduser('~/Library/Fonts/lmroman10-*.otf'), '/Library/Fonts/lmroman10-*.otf',
                os.path.expanduser('~/Library/Fonts/cmunrm.*'), '/Library/Fonts/cmunrm.*']
    for pattern in patterns:
        files = sorted(glob.glob(pattern))
        if files:
            for f in files:
                font_manager.fontManager.addfont(f)
            return font_manager.FontProperties(fname=files[0]).get_name(), os.path.dirname(files[0])
    return None, None


def style(font):
    import matplotlib.pyplot as plt
    from matplotlib import font_manager
    otf = bool(font) and font_manager.findfont(font_manager.FontProperties(family=font)).lower().endswith('.otf')
    plt.rcParams.update({
        'font.family': 'serif', 'font.serif': [font or 'cmr10'], 'mathtext.fontset': 'cm',
        'axes.formatter.use_mathtext': True, 'font.size': 32, 'axes.labelsize': 32, 'axes.titlesize': 32,
        'xtick.labelsize': 28, 'ytick.labelsize': 28, 'legend.fontsize': 28, 'legend.frameon': False,
        'axes.linewidth': 2.0, 'xtick.major.width': 2.0, 'ytick.major.width': 2.0, 'xtick.major.size': 9,
        'ytick.major.size': 9, 'xtick.direction': 'out', 'ytick.direction': 'out', 'axes.spines.top': False,
        'axes.spines.right': False, 'axes.grid': False, 'savefig.dpi': 300,
        # OpenType (CFF) fonts such as Latin Modern are embedded as Type 3, which every PDF viewer shows alike
        'pdf.fonttype': 3 if otf else 42, 'ps.fonttype': 3 if otf else 42})


def save(fig, name, out, png):
    """PDF, and a PNG at 300 dpi if asked. Fonts are embedded as style() sets them (Type 3 for OpenType fonts such as
    Latin Modern, Type 42 otherwise); if Type 42 fails, Type 3."""
    import matplotlib.pyplot as plt
    path = out / f'{name}.pdf'
    try:
        fig.savefig(path, bbox_inches='tight')
    except Exception as e:                                     # some versions cannot embed OpenType CFF as Type 42
        log(f'{name}: Type 42 fonts failed ({type(e).__name__}); fonts embedded as Type 3')
        plt.rcParams['pdf.fonttype'] = 3
        fig.savefig(path, bbox_inches='tight')
    if png:
        fig.savefig(out / f'{name}.png', dpi=300, bbox_inches='tight')
    plt.close(fig)
    log(f'wrote {shown(path)} ({path.stat().st_size / 1e6:.1f} MB)')


def plt_fonttype():
    import matplotlib.pyplot as plt
    return plt.rcParams['pdf.fonttype']


def shown(path):
    try:
        return path.relative_to(ROOT)
    except ValueError:
        return path


# ---------------------------------------------------------------- inputs

def load_record():
    """The record grids the figures need."""
    names = ['ray_end', 'C_single']
    need = [f'grid_w3_{n}.tif' for n in names] + ['summary.json']
    missing = ([n for n in need if not (RUN / n).exists()] +
               [str(p) for p in (GEOMETRY, BOUNDARIES, BOXES) if not p.exists()])
    if missing:
        sys.exit('missing inputs: ' + ', '.join(missing))
    import rasterio
    grids = {}
    for n in names:
        with rasterio.open(RUN / f'grid_w3_{n}.tif') as src:
            grids[n] = src.read(1)
            transform = src.transform
    summary = json.loads((RUN / 'summary.json').read_text())
    return grids, transform, summary


def load_state(summary):
    """Platform grid, supply-bank pieces and nearest piece of every 1 m cell, as in local_basin_length.py."""
    sys.path[:0] = [str(ROOT / 'SiltShuffle_stage05'), str(ROOT / 'SiltShuffle_stage07')]
    os.chdir(ROOT)
    import shapely
    import bookkeeping as bk
    from bookkeeping import wp, H, STEP, STEP_M, MARGIN_M
    import transects as tr
    c = bk.load_common(str(GEOMETRY.relative_to(ROOT)), str(BOUNDARIES.relative_to(ROOT)))
    s = bk.prepare_width(c, W_M)
    rings = [p.exterior for p in wp.polygon_parts(c.fp.platform)]
    mid_all, tan_all, half_all = tr.bank_frames(rings, STEP_M)
    keep = shapely.contains_xy(c.domain.buffer(MARGIN_M), mid_all[:, 0], mid_all[:, 1])
    if not (np.array_equal(mid_all[keep], c.mid) and np.allclose(2 * half_all[keep], c.piece_m, rtol=0, atol=1e-12)):
        sys.exit('the bank pieces cut here are not those of Stage 05; nothing drawn.')
    mid, tan, half = c.mid[s.src], tan_all[keep][s.src], half_all[keep][s.src]
    indom = np.asarray(c.in_dom[s.src], bool)           # supply-bank pieces that count towards P_w
    frame = tr.Frame(c.T.c + 0.5 * H, c.T.f - 0.5 * H, STEP * H)
    valid = np.ascontiguousarray((s.orig | s.filled)[::STEP, ::STEP])
    orig1 = np.ascontiguousarray(s.orig[::STEP, ::STEP])
    del c, s
    idx, dist1 = tr.nearest_piece(valid, frame, mid)
    if len(mid) != summary['platform']['supply_bank_pieces'] or int(orig1.sum()) != summary['platform']['cells_1m']:
        sys.exit('the supply-bank pieces or the 1 m platform cells differ from the record run; nothing drawn.')
    return dict(tr=tr, frame=frame, valid=valid, orig1=orig1, idx=idx, dist1=dist1, mid=mid, tan=tan, half=half,
                piece=2 * half, indom=indom, allmid=mid_all, alltan=tan_all, allhalf=half_all)


def load_boxes():
    """Outlines of Locations 1 and 2 (WGS84 in the GeoJSON) in UTM 17N."""
    import shapely
    from pyproj import Transformer
    from shapely.geometry import shape
    to_utm = Transformer.from_crs('EPSG:4326', 'EPSG:32617', always_xy=True)
    out = {}
    for f in json.loads(BOXES.read_text())['features']:
        name = f['properties']['name']
        if name in LOC:
            out[name] = shapely.transform(shape(f['geometry']), lambda xy: np.column_stack(to_utm.transform(xy[:, 0], xy[:, 1])))
    if set(out) != set(LOC):
        sys.exit('Locations 1 and 2 not found in ' + str(BOXES))
    return out


def box_stats(st, transform, shape, boxes, L0, lam):
    """Per location: platform area A (original 1 m cells), supply-bank length P_w (pieces of the domain whose
    midpoints lie in the box), L = A/P_w, distance d of each cell to the nearest supply bank of the whole network,
    and C = exp(-Lambda d / L) with the location's own L and with the single L of the marsh."""
    import shapely
    from rasterio import features
    orig1, dist1, mid, piece, indom = st['orig1'], st['dist1'], st['mid'], st['piece'], st['indom']
    out = {}
    for name, P in boxes.items():
        inbox = features.rasterize([(P, 1)], out_shape=shape, transform=transform, dtype='uint8').astype(bool)
        cells = inbox & orig1
        A = float(cells.sum())
        Pw = float(piece[shapely.contains_xy(P, mid[:, 0], mid[:, 1]) & indom].sum())
        d = dist1[cells].astype(np.float64)
        r = dict(box_km2=P.area / 1e6, platform_km2=A / 1e6, platform_share_of_box=A / P.area, supply_bank_km=Pw / 1e3,
                 L_m=A / Pw, d_median_m=float(np.median(d)), d_mean_m=float(d.mean()))
        for tag, L in (('own', A / Pw), ('single', L0)):
            c = np.exp(-lam * d / L)
            q = np.percentile(c, [10, 25, 50, 75, 90])
            r.update({f'mean_C_{tag}': float(c.mean()), f'C_p10_{tag}': q[0], f'C_p25_{tag}': q[1], f'C_p50_{tag}': q[2],
                      f'C_p75_{tag}': q[3], f'C_p90_{tag}': q[4], f'C_p75_over_p25_{tag}': q[3] / q[1]})
        out[name] = dict(r=r, inbox=inbox, d=d)
        log('location %s: A %.3f km2 (%.0f %% of the box), P_w %.2f km, L %.1f m, median d %.1f m; mean C %.3f (own L), %.3f (single L)'
            % (LOC[name][0], r['platform_km2'], 100 * r['platform_share_of_box'], r['supply_bank_km'], r['L_m'], r['d_median_m'],
               r['mean_C_own'], r['mean_C_single']))
    return out


# ---------------------------------------------------------------- helpers

def classes(a, edges, keep):
    out = np.full(a.shape, len(edges) - 1, dtype=np.uint8)
    out[keep] = (np.digitize(a[keep], edges) - 1).astype(np.uint8)
    return out


def geom_patch(geom, **kw):
    from matplotlib.path import Path as MPath
    from matplotlib.patches import PathPatch
    polys = [geom] if geom.geom_type == 'Polygon' else list(geom.geoms)
    verts, codes = [], []
    for p in polys:
        if p.is_empty:
            continue
        for ring in [p.exterior] + list(p.interiors):
            xy = np.asarray(ring.coords)[:, :2]
            verts.append(xy)
            codes.append(np.r_[MPath.MOVETO, np.full(len(xy) - 2, MPath.LINETO), MPath.CLOSEPOLY])
    return PathPatch(MPath(np.vstack(verts), np.concatenate(codes)), **kw)


class View:
    """Extent of the 1 m grid and of the zoom window, and the bank pieces inside the window."""

    def __init__(self, st, transform, shape):
        self.ext = (transform.c, transform.c + transform.a * shape[1], transform.f + transform.e * shape[0], transform.f)
        fr = st['frame']
        r0, c0, wy, wx = WINDOW
        self.r0, self.c0, self.wy, self.wx = r0, c0, wy, wx
        self.X0, self.X1 = fr.x0 + (c0 - 0.5) * fr.g, fr.x0 + (c0 + wx - 0.5) * fr.g
        self.YT, self.YB = fr.y0 - (r0 - 0.5) * fr.g, fr.y0 - (r0 + wy - 0.5) * fr.g
        self.wext = (self.X0, self.X1, self.YB, self.YT)
        from scipy.spatial import cKDTree
        sup_mid, self.sup_seg = self.pieces(st['mid'], st['tan'], st['half'])
        all_mid, all_seg = self.pieces(st['allmid'], st['alltan'], st['allhalf'])
        dsup, _ = cKDTree(sup_mid).query(all_mid)
        self.oth_seg = all_seg[dsup > 1e-6]

    def pieces(self, mid, tan, half):
        w = (mid[:, 0] > self.X0 - 2) & (mid[:, 0] < self.X1 + 2) & (mid[:, 1] > self.YB - 2) & (mid[:, 1] < self.YT + 2)
        p, t, h = mid[w], tan[w], half[w][:, None]
        return p, np.stack([p - h * t, p + h * t], axis=1)

    def win(self, a):
        return a[self.r0:self.r0 + self.wy, self.c0:self.c0 + self.wx]


def scale_bar(ax, x, y, length, label, size=28, box=None):
    from matplotlib.patches import Rectangle
    if box:
        ax.add_patch(Rectangle((x - box[0], y - box[0]), length + 2 * box[0], box[1], fc='white', ec='none', alpha=0.9, zorder=8))
    ax.plot([x, x + length], [y, y], color=INK, lw=4, solid_capstyle='butt', zorder=9)
    ax.text(x + length / 2, y + 0.08 * length if box else y + 0.16 * length, label, ha='center', va='bottom',
            fontsize=size, zorder=9)


def north_arrow(ax, x, y0, y1, size=28):
    ax.annotate('', xy=(x, y1), xytext=(x, y0), arrowprops=dict(arrowstyle='-|>', lw=3, color=INK, mutation_scale=32), zorder=6)
    ax.text(x, y0 - 100, 'N', ha='center', va='top', fontsize=size, zorder=6)


def map_axes(ax, ext, frame=False):
    ax.set_xlim(ext[0], ext[1]); ax.set_ylim(ext[2], ext[3]); ax.set_xticks([]); ax.set_yticks([])
    for sp in ax.spines.values():
        sp.set_visible(frame); sp.set_linewidth(1.5); sp.set_color(INK)


def shade(c, f):
    """Colour c with its RGB values scaled by f (f < 1 darkens)."""
    from matplotlib.colors import to_rgb
    return tuple(f * v for v in to_rgb(c))


def loc_text(name):
    """Text colour of a location: its colour a little darker, so that orange text stays legible on white."""
    return shade(LOC[name][1], 0.85)


def cased(lw):
    """Path effects for a location outline on a map: a thin dark edge on each side, so that the outline stands out on
    any map colour."""
    import matplotlib.patheffects as pe
    return [pe.Stroke(linewidth=lw + 2.0, foreground=INK), pe.Normal()]


def box_outlines(ax, boxes, lw, size, label=True):
    """Outlines of Locations 1 and 2, each labelled beside its westernmost corner."""
    for name, (num, col) in LOC.items():
        ax.add_patch(geom_patch(boxes[name], fill=False, ec=col, lw=lw, zorder=6, path_effects=cased(lw)))
        if label:
            xy = np.asarray(boxes[name].exterior.coords)[:-1]
            k = int(np.argmin(xy[:, 0]))
            ax.text(xy[k, 0] - 80, xy[k, 1], num, color=loc_text(name), fontsize=size, fontweight='bold', ha='right',
                    va='center', zorder=7, bbox=dict(fc='white', ec='none', pad=1.0, alpha=0.85))


# ---------------------------------------------------------------- figures

def fig_study_area(st, grids, view, boxes, out, png):
    import fiona
    import shapely
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap
    from matplotlib.collections import LineCollection
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    from pyproj import Transformer
    from shapely.geometry import shape
    with fiona.open(GEOMETRY, layer='full_union') as src:
        fu = shapely.union_all([shape(f['geometry']) for f in src])
    with fiona.open(BOUNDARIES, layer='analysis_domain') as src:
        dm = shapely.union_all([shape(f['geometry']) for f in src])
    with fiona.open(BOUNDARIES, layer='non_source') as src:
        ns = [(f['properties'].get('reason'), shape(f['geometry'])) for f in src]
    road = shapely.union_all([g for r, g in ns if r == 'road_bridge'])
    upland = shapely.union_all([g for r, g in ns if r in ('upland_dem', 'upland_inferred')])
    lon, lat = Transformer.from_crs('EPSG:32617', 'EPSG:4326', always_xy=True).transform(dm.centroid.x, dm.centroid.y)
    plat2 = np.ascontiguousarray((grids['ray_end'] > 0)[::2, ::2]).astype(np.uint8)
    mid, tan, half = st['mid'], st['tan'], st['half']
    sup_all = np.stack([mid - half[:, None] * tan, mid + half[:, None] * tan], axis=1)
    ext = view.ext
    ML, MB, MH = 0.75, 0.7, 5.3                         # room on the left and below for latitude and longitude
    MW = MH * (ext[1] - ext[0]) / (ext[3] - ext[2])
    FW, FH = 8.55 + ML, MB + MH + 0.1
    fig = plt.figure(figsize=(FW, FH))
    ax = fig.add_axes([ML / FW, MB / FH, MW / FW, MH / FH])
    ax.add_patch(geom_patch(fu.difference(dm), fc=OTHER, ec='none', zorder=1, rasterized=True))
    ax.imshow(np.ma.masked_where(plat2 == 0, plat2), cmap=ListedColormap([MARSH]), interpolation='nearest', extent=ext, zorder=2)
    ax.add_collection(LineCollection(sup_all, colors='#1d3b66', linewidths=0.5, zorder=3, rasterized=True))
    ax.add_patch(geom_patch(upland, fc=UPLAND, ec=UPLAND, lw=3.0, zorder=4, rasterized=True))
    ax.add_patch(geom_patch(road, fc=ROAD, ec=ROAD, lw=3.5, zorder=4, rasterized=True))
    ax.add_patch(Rectangle((view.X0, view.YB), view.X1 - view.X0, view.YT - view.YB, fill=False, lw=2.5, ec=INK, zorder=5))
    box_outlines(ax, boxes, 4.0, 32)
    map_axes(ax, ext, frame=True)
    # latitude and longitude where the parallels and meridians cross the frame; the map stays in UTM 17N, where
    # meridians are not parallel to the frame
    to_ll = Transformer.from_crs('EPSG:32617', 'EPSG:4326', always_xy=True)
    xs, ys = np.linspace(ext[0], ext[1], 2001), np.linspace(ext[2], ext[3], 2001)
    lon_b = to_ll.transform(xs, np.full_like(xs, ext[2]))[0]           # along the bottom edge
    lat_l = to_ll.transform(np.full_like(ys, ext[0]), ys)[1]           # along the left edge
    step = 0.02
    lons = np.arange(np.ceil(lon_b.min() / step - 1e-9) * step, lon_b.max(), step)
    lats = np.arange(np.ceil(lat_l.min() / step - 1e-9) * step, lat_l.max(), step)
    every_other = lambda vals, fmt: [tx(fmt % v) if k % 2 == 0 else '' for k, v in enumerate(vals)]   # labels need room
    ax.set_xticks(np.interp(lons, lon_b, xs)); ax.set_xticklabels(every_other(-lons, '%.2f° W'))
    ax.set_yticks(np.interp(lats, lat_l, ys)); ax.set_yticklabels(every_other(lats, '%.2f° N'), rotation=90, va='center')
    scale_bar(ax, ext[0] + 250, ext[2] + 300, 1000, '1 km')
    north_arrow(ax, ext[1] - 380, ext[2] + 1300, ext[2] + 2100)
    fb = fu.bounds; iw = 0.92; ih = iw * (fb[3] - fb[1]) / (fb[2] - fb[0])
    XR = ML + MW + 0.3                                    # left edge of the inset, the place name and the legend
    axi = fig.add_axes([XR / FW, (FH - 0.12 - ih) / FH, iw / FW, ih / FH])
    axi.add_patch(geom_patch(fu, fc=OTHER, ec='#888888', lw=0.5, rasterized=True))
    axi.add_patch(geom_patch(dm, fc=MARSH, ec='none', rasterized=True))
    axi.add_patch(Rectangle((ext[0], ext[2]), ext[1] - ext[0], ext[3] - ext[2], fill=False, lw=1.6, ec=INK))
    axi.set_xlim(fb[0] - 150, fb[2] + 150); axi.set_ylim(fb[1] - 150, fb[3] + 150); axi.set_aspect('equal')
    axi.set_xticks([]); axi.set_yticks([])
    for sp in axi.spines.values():
        sp.set_visible(True); sp.set_linewidth(1.2); sp.set_color('#777777')
    fig.text((XR + iw + 0.2) / FW, (FH - 0.15) / FH, tx('North Inlet,\nSouth Carolina\n%.2f° N, %.2f° W' % (lat, -lon)),
             fontsize=28, ha='left', va='top', color=INK, linespacing=1.15)
    handles = [Patch(fc=MARSH, ec='none', label='Analysed platform'), Patch(fc=OTHER, ec='none', label='Other mapped marsh'),
               Line2D([], [], color='#1d3b66', lw=2.0, label='Supply bank (3 m)'),
               Line2D([], [], color=ROAD, lw=3.5, label='Road, bridge'),
               Line2D([], [], color=UPLAND, lw=3.0, label='Upland edge'),
               tuple(Line2D([], [], color=col, lw=4.0, path_effects=cased(4.0)) for _, col in LOC.values())]
    labels = [h.get_label() for h in handles[:-1]] + ['Locations 1, 2']
    fig.legend(handles=handles, labels=labels, loc='lower left', bbox_to_anchor=((XR + iw + 0.15) / FW, (MB - 0.02) / FH),
               frameon=False, fontsize=28, handlelength=1.4, handleheight=0.9, labelspacing=0.25, borderaxespad=0,
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.3)})
    save(fig, 'fig1_study_area', out, png)


def fig_method(st, grids, view, boxes, bs, L0, lam, summary, out, png):
    """a: distance to the nearest supply bank over the marsh; b: the zoom window, where the platform cells make up A
    and the supply banks P_w, with one cell and its distance d; c: the decay law with the single L and with the
    own L of Locations 1 and 2; below, the numbers step by step."""
    import shapely
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.collections import LineCollection
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    tr, frame, valid, orig1, idx, dist1 = st['tr'], st['frame'], st['valid'], st['orig1'], st['idx'], st['dist1']
    mid, tan, half = st['mid'], st['tan'], st['half']
    se, pf = summary['settings'], summary['platform']
    plat = grids['ray_end'] > 0
    D_EDGES = [0, 25, 50, L0, 150, 1e9]
    DCOL = ['#deebf7', '#9ecae1', '#6baed6', '#2171b5', '#08306b', '#ffffff']
    dcls2 = np.ascontiguousarray(classes(dist1, D_EDGES, plat)[::2, ::2])
    # the worked cell: in the zoom window, about 50 m from its nearest supply bank, cell and foot in the middle of the window
    sub_o, sub_d = view.win(orig1), view.win(dist1)
    rr_, cc_ = np.nonzero(sub_o & (sub_d >= 40) & (sub_d <= 60))
    rr, cc = rr_ + view.r0, cc_ + view.c0
    fx, fy, ux, uy, _ = tr.launch(valid, frame, idx, mid, tan, half, rr, cc)
    px, py = frame.xy(rr, cc)
    W_, H_ = view.X1 - view.X0, view.YT - view.YB
    inside = ((np.minimum(px, fx) > view.X0 + 0.15 * W_) & (np.maximum(px, fx) < view.X0 + 0.85 * W_) &
              (np.minimum(py, fy) > view.YB + 0.25 * H_) & (np.maximum(py, fy) < view.YB + 0.85 * H_) & (np.abs(uy) < 0.5))
    in_one = shapely.contains_xy(boxes['One'], px, py) & shapely.contains_xy(boxes['One'], fx, fy)
    cand = np.flatnonzero(inside & in_one)
    if cand.size == 0:                                   # the window holds no such cell of Location 1: any cell will do
        cand = np.flatnonzero(inside)
    i = int(cand[np.argmin(np.abs(dist1[rr[cand], cc[cand]] - 50.0))])
    d_i = float(dist1[rr[i], cc[i]])
    in_loc = [n for n in LOC if shapely.contains_xy(boxes[n], px[i], py[i])]
    log('method: worked cell at (%d, %d), d %.1f m, %s' % (rr[i], cc[i], d_i, ('in Location ' + LOC[in_loc[0]][0]) if in_loc
                                                            else 'outside Locations 1 and 2'))
    ext = view.ext
    FW, FH = 30.0, 15.5
    fig = plt.figure(figsize=(FW, FH))
    TB, TH = 5.5, 9.4                                   # bottom and height of the row of panels (in)
    MW = TH * (ext[1] - ext[0]) / (ext[3] - ext[2]); ZW = TH * view.wx / view.wy
    axa = fig.add_axes([0.4 / FW, TB / FH, MW / FW, TH / FH])
    XBZ = 0.4 + MW + 4.0
    axb = fig.add_axes([XBZ / FW, TB / FH, ZW / FW, TH / FH])
    XC = XBZ + ZW + 1.9
    axc = fig.add_axes([XC / FW, (TB + 1.25) / FH, (FW - XC - 0.35) / FW, (TH - 1.6) / FH])
    # a: distance classes over the marsh, Locations 1 and 2, the zoom window
    axa.imshow(dcls2, cmap=ListedColormap(DCOL), norm=BoundaryNorm(np.arange(-0.5, 6), 6), interpolation='nearest', extent=ext)
    box_outlines(axa, boxes, 3.5, 34)
    axa.add_patch(Rectangle((view.X0, view.YB), view.X1 - view.X0, view.YT - view.YB, fill=False, lw=3, ec=INK, zorder=8))
    map_axes(axa, ext)
    scale_bar(axa, ext[0] + 250, ext[2] + 300, 1000, '1 km', size=30)
    north_arrow(axa, ext[1] - 380, ext[2] + 1300, ext[2] + 2100, size=30)
    hh = [Patch(fc=c, ec='#777777', lw=0.8, label=tx(n)) for c, n in zip(DCOL[:5], ['< 25', '25–50', '50–82', '82–150', '> 150'])]
    fig.legend(handles=hh, loc='upper left', bbox_to_anchor=((0.4 + MW + 0.35) / FW, (TB + TH) / FH), frameon=False, fontsize=32,
               title='Distance to the\nnearest supply\nbank, $d$ (m)', title_fontsize=32, alignment='left', handlelength=1.4,
               handleheight=1.0, labelspacing=0.3, borderaxespad=0)
    # b: the zoom window: platform cells (A), supply banks (P_w), other edges, the worked cell and its d
    vw = view.win(valid)
    axb.imshow(np.ma.masked_where(~vw, vw), cmap=ListedColormap([MARSH]), interpolation='nearest', extent=view.wext)
    axb.add_patch(geom_patch(boxes['One'], fill=False, ec=LOC['One'][1], lw=4.5, zorder=4, path_effects=cased(4.5)))
    axb.add_collection(LineCollection(view.oth_seg, colors='#9b9b9b', linewidths=1.8))
    axb.add_collection(LineCollection(view.sup_seg, colors='#111111', linewidths=2.8))
    axb.plot([fx[i], px[i]], [fy[i], py[i]], color=INK, lw=5.0, solid_capstyle='round', zorder=5)
    axb.plot([fx[i]], [fy[i]], 'o', ms=14, mfc=INK, mec='white', mew=1.5, zorder=6)
    axb.plot([px[i]], [py[i]], 'o', ms=22, mfc='white', mec=INK, mew=3.2, zorder=7)
    nxp, nyp = -uy[i], ux[i]
    if nyp < 0:
        nxp, nyp = -nxp, -nyp
    o = 22.0
    ax_, ay_, bx_, by_ = fx[i] + o * nxp, fy[i] + o * nyp, px[i] + o * nxp, py[i] + o * nyp
    axb.plot([ax_, bx_], [ay_, by_], color=INK, lw=3.0, zorder=8)
    for sx, sy in ((ax_, ay_), (bx_, by_)):
        axb.plot([sx - 7 * nxp, sx + 7 * nxp], [sy - 7 * nyp, sy + 7 * nyp], color=INK, lw=3.0, zorder=8)
    axb.text(0.5 * (ax_ + bx_) + 12 * nxp, 0.5 * (ay_ + by_) + 12 * nyp, '$d$ = %.0f m' % d_i, fontsize=40, ha='center', va='bottom',
             zorder=9, bbox=dict(fc='white', ec='none', pad=1.0, alpha=0.9))
    scale_bar(axb, view.X1 - 125, view.YB + 25, 100, '100 m', size=30, box=(12, 66))
    map_axes(axb, view.wext, frame=True)
    # legend of b, exactly as wide as b: two columns filled top to bottom, so that the rows read A and P_w, the other
    # edges, then the cell and its nearest supply-bank point
    h2 = [Patch(fc=MARSH, ec='none', label='Platform cells (area $A$)'),
          Line2D([], [], color='#9b9b9b', lw=2.2, label='Other platform edge'),
          Line2D([], [], color='none', marker='o', ms=22, mfc='white', mec=INK, mew=3.2, label='Cell'),
          Line2D([], [], color='#111111', lw=3.0, label='Supply banks (length $P_w$)'),
          Line2D([], [], color=LOC['One'][1], lw=4.5, path_effects=cased(4.5), label='Edge of Location 1'),
          Line2D([], [], color='none', marker='o', ms=14, mfc=INK, mec='white', label='Nearest supply-bank point')]
    fig.legend(handles=h2, loc='upper left', bbox_to_anchor=(XBZ / FW, (TB - 0.25) / FH, ZW / FW, 0), mode='expand', ncol=2,
               frameon=False, fontsize=28, handlelength=1.5, labelspacing=0.3, borderpad=0, borderaxespad=0)
    # c: decay law with the single L and with the own L of the two locations
    dd = np.linspace(0, 200, 401)
    curves = [('single $L$ = %.0f m' % L0, L0, SINGLE, '-')] + [('$L_%s$ = %.0f m' % (num, bs[n]['r']['L_m']), bs[n]['r']['L_m'], col, '-')
                                                                for n, (num, col) in LOC.items()]
    for lab, L, col, ls in curves:
        axc.plot(dd, np.exp(-lam * dd / L), color=col, lw=5.0, ls=ls, label=lab, zorder=3)
        axc.plot([d_i], [np.exp(-lam * d_i / L)], 'o', ms=16, mfc=col, mec='white', mew=1.5, zorder=4)
    axc.axvline(d_i, color='#9a9a9a', lw=2.5, zorder=1)
    axc.set_xlim(0, 200); axc.set_ylim(0, 1); axc.set_xticks([0, 50, 100, 150, 200]); axc.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axc.set_xlabel('$d$ (m)'); axc.set_ylabel('$C$')
    axc.legend(loc='upper right', frameon=False, fontsize=30, handlelength=1.0, handletextpad=0.4, labelspacing=0.3, borderaxespad=0.1)
    for ax, let, kw in ((axa, 'a', {}), (axb, 'b', dict(bbox=dict(fc='white', ec='none', pad=1.5, alpha=0.9))), (axc, 'c', {})):
        ax.text(0.02 if ax is not axc else -0.25, 0.985 if ax is not axc else 1.03, pl(let), transform=ax.transAxes, ha='left',
                va='top' if ax is not axc else 'bottom', fontsize=48, fontweight='bold', color=INK, zorder=10, **kw)
    # below: the numbers, step by step
    A_km2 = pf['platform_ha'] / 100.0
    Y0 = 3.35                                            # top of the first row of numbers (in)
    lines = [(0.4, Y0, 'Basin length $L = A/P_w$', 36, INK),
             (0.4, Y0 - 0.9, 'Whole marsh: $A$ = %.2f km$^2$ (%d islands), $P_w$ = %.2f km, $L$ = %.0f m'
              % (A_km2, pf['islands'], pf['supply_bank_km_polyline'], L0), 32, SINGLE)]
    for k, (n, (num, col)) in enumerate(LOC.items()):
        r = bs[n]['r']
        lines.append((0.4, Y0 - 1.7 - 0.8 * k, 'Location %s: $A$ = %.2f km$^2$, $P_w$ = %.1f km, $L_%s$ = %.0f m'
                      % (num, r['platform_km2'], r['supply_bank_km'], num, r['L_m']), 32, loc_text(n)))
    X2 = 14.9
    lines += [(X2, Y0, 'Decay law (Duran Vinent et al., 2021)', 36, INK),
              (X2, Y0 - 0.8, r'$C = \Phi/\Phi_0 = \exp\!\left(-\Lambda\, d\, /\, L\right)$', 44, INK),
              (X2, Y0 - 2.0, r'$\Lambda = w_s T/(\beta\delta)$ = %.2f' % lam, 32, INK),
              (X2, Y0 - 2.75, r'$w_s$ = 10$^{-4}$ m s$^{-1}$, $T$ = %s s, $\beta$ = %g, $\delta$ = %g m'
               % (format(int(se['tide_s']), ','), se['beta'], se['delta_m']), 30, GREY)]
    X3 = 24.6
    where = ('in Location %s' % LOC[in_loc[0]][0]) if in_loc else 'outside Locations 1 and 2'
    lines += [(X3, Y0, 'Cell in b, %s:' % where, 36, INK), (X3, Y0 - 0.8, '$d$ = %.0f m' % d_i, 36, INK)]
    shown_L = [(curves[0], SINGLE)] + [(cv, loc_text(n)) for cv, n in zip(curves[1:], LOC) if n in in_loc]
    for k, ((lab, L, col, ls), tcol) in enumerate(shown_L):
        lines.append((X3, Y0 - 1.6 - 0.72 * k, '%s: $C$ = %.2f' % (lab, np.exp(-lam * d_i / L)), 32, tcol))
    for x, y, s, size, col in lines:
        fig.text(x / FW, y / FH, s, fontsize=size, ha='left', va='top', color=col)
    save(fig, 'fig2_method', out, png)


def fig_concentration_maps(st, grids, transform, boxes, bs, L0, lam, out, png):
    """a: C with the single L for the whole marsh; b, c: C in Locations 1 and 2 with each location's own L."""
    import matplotlib.pyplot as plt
    from matplotlib import cm
    from matplotlib.colors import ListedColormap, BoundaryNorm
    EDGES = [0, 0.1, 0.2, 0.3, 0.5, 0.7, 1.0001]
    cols = [cm.viridis(v) for v in np.linspace(0.04, 0.96, len(EDGES) - 1)]
    cmap6 = ListedColormap(cols + [(1, 1, 1, 1)]); norm6 = BoundaryNorm(np.arange(-0.5, len(cols) + 1), len(cols) + 1)
    Cs, orig1, dist1 = grids['C_single'], st['orig1'], st['dist1']
    plat = np.isfinite(Cs)
    cls_a = np.ascontiguousarray(classes(Cs, EDGES, plat)[::2, ::2])
    mean_a, med_a = float(Cs[orig1].mean()), float(np.median(Cs[orig1]))
    ny, nx = Cs.shape
    ext = (transform.c, transform.c + transform.a * nx, transform.f + transform.e * ny, transform.f)
    # one window size for both locations, centred on each box, so that b and c share a scale
    bb = {n: P.bounds for n, P in boxes.items()}
    WX = max(b[2] - b[0] for b in bb.values()) + 160.0; WY = max(b[3] - b[1] for b in bb.values()) + 160.0
    win = {}
    for name, P in boxes.items():
        cx_, cy_ = 0.5 * (bb[name][0] + bb[name][2]), 0.5 * (bb[name][1] + bb[name][3])
        c0 = max(int(np.floor((cx_ - WX / 2 - transform.c) / transform.a)), 0)
        c1 = min(int(np.ceil((cx_ + WX / 2 - transform.c) / transform.a)), nx)
        r0 = max(int(np.floor((transform.f - (cy_ + WY / 2)) / -transform.e)), 0)
        r1 = min(int(np.ceil((transform.f - (cy_ - WY / 2)) / -transform.e)), ny)
        sub = plat[r0:r1, c0:c1] & bs[name]['inbox'][r0:r1, c0:c1]
        C_own = np.exp(-lam * dist1[r0:r1, c0:c1] / bs[name]['r']['L_m'])
        k = np.ascontiguousarray(classes(C_own, EDGES, sub)[::2, ::2])
        wext = (transform.c + c0 * transform.a, transform.c + c1 * transform.a, transform.f + r1 * transform.e, transform.f + r0 * transform.e)
        win[name] = (k, wext)
    FW, FH = 15.0, 11.5
    fig = plt.figure(figsize=(FW, FH))
    MB, MH = 2.3, 8.3
    MW = MH * (ext[1] - ext[0]) / (ext[3] - ext[2])
    PW = 4.2; PH = PW * WY / WX; XB = 0.3 + MW + 0.75
    axa = fig.add_axes([0.3 / FW, MB / FH, MW / FW, MH / FH])
    axb = fig.add_axes([XB / FW, (MB + PH + 0.55) / FH, PW / FW, PH / FH])
    axc = fig.add_axes([XB / FW, MB / FH, PW / FW, PH / FH])
    axa.imshow(cls_a, cmap=cmap6, norm=norm6, interpolation='nearest', extent=ext)
    map_axes(axa, ext)
    box_outlines(axa, boxes, 3.5, 32)
    axa.text(-0.02, 1.0 + 1.3 / MH, pl('a'), transform=axa.transAxes, ha='left', va='top', fontsize=40, fontweight='bold', color=INK)
    axa.text(0.12, 1.0 + 1.3 / MH, 'Single $L$ = %.0f m' % L0, transform=axa.transAxes, ha='left', va='top', fontsize=32, color=INK)
    axa.text(0.12, 1.0 + 0.72 / MH, 'one $L$ for the whole marsh', transform=axa.transAxes, ha='left', va='top', fontsize=28,
             color=GREY)
    axa.text(0.5, -0.03, 'mean %.2f, median %.2f' % (mean_a, med_a), transform=axa.transAxes, ha='center', va='top', fontsize=28,
             color=INK)
    scale_bar(axa, ext[0] + 250, ext[2] + 300, 1000, '1 km')
    north_arrow(axa, ext[1] - 400, ext[2] + 700, ext[2] + 1500)
    for ax, name, let in ((axb, 'One', 'b'), (axc, 'Two', 'c')):
        k, wext = win[name]
        num, col = LOC[name]; r = bs[name]['r']
        ax.imshow(k, cmap=cmap6, norm=norm6, interpolation='nearest', extent=wext)
        ax.add_patch(geom_patch(boxes[name], fill=False, ec=col, lw=3.5, zorder=6, path_effects=cased(3.5)))
        map_axes(ax, wext)
        ax.text(-0.02, 1.0, pl(let), transform=ax.transAxes, ha='left', va='top', fontsize=40, fontweight='bold', color=INK)
        tx0 = 1.04
        ax.text(tx0, 0.96, 'Location %s' % num, transform=ax.transAxes, ha='left', va='top', fontsize=32, color=loc_text(name),
                fontweight='bold')
        ax.text(tx0, 0.80, 'own $L$ = $A/P_w$', transform=ax.transAxes, ha='left', va='top', fontsize=28, color=INK)
        ax.text(tx0, 0.67, '= %.0f m' % r['L_m'], transform=ax.transAxes, ha='left', va='top', fontsize=28, color=INK)
        ax.text(tx0, 0.47, 'mean %.2f' % r['mean_C_own'], transform=ax.transAxes, ha='left', va='top', fontsize=28, color=INK)
        ax.text(tx0, 0.34, 'median %.2f' % r['C_p50_own'], transform=ax.transAxes, ha='left', va='top', fontsize=28, color=INK)
    k, wext = win['Two']
    scale_bar(axc, wext[0] + 120, wext[2] + 140, 500, '500 m')
    cax = fig.add_axes([0.9 / FW, 0.95 / FH, (XB + PW - 1.2) / FW, 0.38 / FH])
    sm = plt.cm.ScalarMappable(cmap=ListedColormap(cols), norm=BoundaryNorm(EDGES, len(cols)))
    cb = fig.colorbar(sm, cax=cax, orientation='horizontal', ticks=EDGES[:-1] + [1.0])
    cb.ax.set_xticklabels(['0', '0.1', '0.2', '0.3', '0.5', '0.7', '1'])
    cb.ax.tick_params(labelsize=28, width=2, length=8)
    cb.outline.set_linewidth(1.5)
    cb.set_label(r'Relative concentration $C = \Phi/\Phi_0$ at $w_s = 10^{-4}$ m s$^{-1}$', fontsize=32, labelpad=10)
    save(fig, 'fig3_concentration_maps', out, png)


def load_draft():
    """Draft Figures 7 and 5b (R_SLR = 4 mm/yr) for Locations 1 and 2, as digitized on 3 December 2026: the A_org
    circles (D, A_org, drawn size), the wedge edges from the apex to the circles of the shallowest and deepest bins with
    at least 10 % of the depths, and the Fig. 5b line at the modal depth."""
    files = [DIGITIZED / f for f in ('draft_fig7_aorg_digitized.csv', 'draft_fig7_wedges_digitized.csv',
                                     'draft_fig5b_digitized.csv')]
    missing = [str(p) for p in files if not p.exists()]
    if missing:
        sys.exit('missing inputs: ' + ', '.join(missing))

    def rows(path, num):
        with open(path, newline='') as fh:
            return [r for r in csv.DictReader(fh) if r['location'] == num]

    out = {}
    for name, (num, _) in LOC.items():
        circ = rows(files[0], num)
        edge = {r['edge']: r for r in rows(files[1], num)}
        f5b = rows(files[2], num)[0]
        out[name] = dict(D=np.array([float(r['D_m']) for r in circ]), A=np.array([float(r['Aorg_mm_yr']) for r in circ]),
                         size=np.array([float(r['fill_diameter_px']) for r in circ]),
                         edge_D=tuple(float(edge[e]['bin_D_m']) for e in ('steep', 'shallow')),
                         s=tuple(float(edge[e]['slope_apex_to_circle']) for e in ('steep', 'shallow')),
                         s5b=float(f5b['slope_through_apex']), D5b=float(f5b['modal_depth_m']),
                         A5b=float(f5b['rate_at_modal_depth']))
    return out


def fig_locations(bs, L0, lam, draft, out, png, anchor='A'):
    """a: cumulative distributions of C over the platform cells of Locations 1 and 2, with each location's own L (solid)
    and with the single L of the marsh (dashed); the grey bands mark the 25 to 75 % and 10 to 90 % ranges, whose ends
    give the model bands of b and c. b, c: Locations 1 and 2 drawn as the R_SLR = 4 mm/yr panels of the draft's Figure 7:
    lines R_SLR - A_inorg(D) run from the apex with slopes proportional to C. Grey: the draft's A_org circles (size as
    drawn there, after the share of depths in each bin), its wedge and its Fig. 5b line at the modal depth. Colour: the
    slopes that C over each location's platform gives, C25 to C75 (dark) and C10 to C90 (light), with the location's own
    L (filled) and with the single L (dashed). The model gives slope ratios only, so it needs an anchor: A puts the
    geometric centre of each C25-C75 band on that of the wedge, B puts the median C on the Fig. 5b line."""
    import matplotlib.pyplot as plt
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Polygon
    D0, R0 = F7_APEX
    DX = (-0.4, 1.0)                                    # the apex stays clear of the left spine
    dd = np.linspace(D0, DX[1], 400)

    def line(s):
        return R0 - s * (dd - D0)

    WEDGE_FILL, DRAFT = '#a8a8a8', '#666666'
    MS = 1.7                                             # marker size (pt) per pixel of circle diameter in the draft
    FW = 15.0
    AX0, AW, GAP = 1.95, 5.9, 0.5                        # columns: a above b on the left; the legend above c on the right
    AY, AH = 1.55, 5.9                                   # b, c
    DY, DH = 9.25, 3.6                                   # a
    FH = DY + DH + 0.75
    fig = plt.figure(figsize=(FW, FH))
    axd = fig.add_axes([AX0 / FW, DY / FH, AW / FW, DH / FH])
    axs = {'One': fig.add_axes([AX0 / FW, AY / FH, AW / FW, AH / FH]),
           'Two': fig.add_axes([(AX0 + AW + GAP) / FW, AY / FH, AW / FW, AH / FH])}
    # a: distributions of C (the quantiles of C follow from those of d); grey bands where the model bands of b and c end
    axd.axhspan(10, 90, color='#000000', alpha=0.05, lw=0, zorder=0)
    axd.axhspan(25, 75, color='#000000', alpha=0.07, lw=0, zorder=0)
    qs = np.linspace(0, 100, 401)
    for n, (num, col) in LOC.items():
        dq = np.percentile(bs[n]['d'], qs)
        for L, ls, lw in ((bs[n]['r']['L_m'], '-', 5.0), (L0, (0, (4, 2)), 3.5)):
            axd.plot(np.exp(-lam * dq / L), 100 - qs, color=col, lw=lw, ls=ls, zorder=3)
    axd.set_xlim(0, 1); axd.set_ylim(0, 100); axd.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axd.set_yticks([0, 25, 50, 75, 100])
    axd.set_xticklabels(['0', '0.25', '0.5', '0.75', '1'])
    axd.set_xlabel('Relative concentration $C$')
    axd.set_ylabel('Platform with\n$C$ or less (%)')
    # the locations named beside their curves: Location 1 above its single-L curve, the highest; Location 2 below its
    # single-L curve, the lowest (places read off these curves)
    for n, (x, y) in (('One', (0.03, 88)), ('Two', (0.42, 38))):
        axd.text(x, y, 'Location %s' % LOC[n][0], color=loc_text(n), fontsize=28, ha='left', va='center', zorder=4)
    axd.legend(handles=[Line2D([], [], color=INK, lw=5, label='own $L$'),
                        Line2D([], [], color=INK, lw=3.5, ls=(0, (4, 2)), label='single $L$')],
               loc='lower right', frameon=False, fontsize=28, handlelength=1.8, labelspacing=0.25, borderaxespad=0.1)
    axd.text(-0.27, 1.01, pl('a'), transform=axd.transAxes, ha='left', va='bottom', fontsize=40, fontweight='bold', color=INK)
    for (n, (num, col)), let in zip(LOC.items(), 'bc'):
        ax, r, g = axs[n], bs[n]['r'], draft[n]
        s_st, s_sh = g['s']
        s = {}
        for tag in ('own', 'single'):
            q = {p: r[f'C_p{p}_{tag}'] for p in (10, 25, 50, 75, 90)}
            k = np.sqrt(s_st * s_sh / (q[25] * q[75])) if anchor == 'A' else g['s5b'] / q[50]
            s[tag] = {p: k * v for p, v in q.items()}
        log('fig4, location %s (anchor %s): wedge %.2f to %.2f; own L, C25-C75 %.2f to %.2f, C10-C90 %.2f to %.2f; '
            'single L, C25-C75 %.2f to %.2f, C10-C90 %.2f to %.2f (mm/yr)/m'
            % (num, anchor, s_sh, s_st, s['own'][25], s['own'][75], s['own'][10], s['own'][90],
               s['single'][25], s['single'][75], s['single'][10], s['single'][90]))
        o, sg, dk = s['own'], s['single'], shade(col, 0.55)
        ax.fill_between(dd, line(o[10]), line(o[90]), color=col, alpha=0.22, lw=0, zorder=1)
        ax.fill_between(dd, line(o[25]), line(o[75]), color=col, alpha=0.6, lw=0, zorder=2)
        # the draft's wedge as it draws it: apex, the circle of the shallowest 10 % bin, the circles between, the circle of
        # the deepest 10 % bin, back to the apex
        inside = (g['D'] >= g['edge_D'][0] - 1e-9) & (g['D'] <= g['edge_D'][1] + 1e-9)
        ax.add_patch(Polygon(np.vstack([[D0, R0], np.column_stack([g['D'][inside], g['A'][inside]])]), closed=True,
                             fc=WEDGE_FILL, ec='none', alpha=0.9, zorder=3))
        for D in g['edge_D']:
            A = g['A'][np.argmin(np.abs(g['D'] - D))]
            ax.plot([D0, D], [R0, A], color=DRAFT, lw=3.0, solid_capstyle='round', zorder=4)
        for p, lw, a in ((25, 3.5, 1.0), (75, 3.5, 1.0), (10, 2.2, 0.8), (90, 2.2, 0.8)):
            ax.plot(dd, line(sg[p]), color=dk, lw=lw, alpha=a, ls=(0, (4, 2)), zorder=5)
        ax.plot([D0, g['D5b']], [R0, g['A5b']], color=INK, lw=2.2, zorder=6)
        ax.plot(g['D'], g['A'], color=DRAFT, lw=2.5, zorder=7)
        ax.scatter(g['D'], g['A'], s=(MS * g['size']) ** 2, c=DRAFT, edgecolors='white', linewidths=1.5, zorder=8)
        ax.set_xlim(*DX); ax.set_ylim(0, 5.6)
        ax.set_xticks([-0.3, 0, 0.3, 0.6, 0.9]); ax.set_xticklabels(['$-$0.3', '0', '0.3', '0.6', '0.9'])
        ax.set_yticks([0, 1, 2, 3, 4, 5])
        ax.text(0.97, 0.975, 'Location %s' % num, transform=ax.transAxes, ha='right', va='top', fontsize=32, fontweight='bold',
                color=loc_text(n))
        ax.text(0.97, 0.875, 'Slope ratio: data %.1f' % (s_st / s_sh), transform=ax.transAxes, ha='right', va='top',
                fontsize=28, color=GREY)
        ax.text(0.97, 0.79, 'own $L$ %.1f, single $L$ %.1f' % (r['C_p75_over_p25_own'], r['C_p75_over_p25_single']),
                transform=ax.transAxes, ha='right', va='top', fontsize=28, color=INK)
        ax.text(-0.27 if n == 'One' else -0.05, 1.01, pl(let), transform=ax.transAxes, ha='left', va='bottom', fontsize=40,
                fontweight='bold', color=INK)
    axs['One'].set_ylabel('Rate of change (mm yr$^{-1}$)')
    axs['Two'].tick_params(labelleft=False)
    fig.text((AX0 + AW + GAP / 2) / FW, (AY - 0.9) / FH, 'Depth below MHW, $D$ (m)', ha='center', va='top', fontsize=32)
    cols = [c for _, c in LOC.values()]
    handles = [Patch(fc=WEDGE_FILL, ec=DRAFT, lw=2.5),
               Line2D([], [], color=DRAFT, lw=2.5, marker='o', ms=17, mfc=DRAFT, mec='white', mew=1.5),
               Line2D([], [], color=INK, lw=2.2),
               tuple(Patch(fc=c, alpha=0.6, ec='none') for c in cols),
               tuple(Patch(fc=c, alpha=0.22, ec='none') for c in cols),
               tuple(Line2D([], [], color=shade(c, 0.55), lw=3.5, ls=(0, (4, 2))) for c in cols)]
    labels = ['Slopes for common depths', '$A_{org}(D)$, size: share of depths', 'Slope for the modal depth',
              tx('Model, own $L$: $C_{25}$–$C_{75}$'), tx('Model, own $L$: $C_{10}$–$C_{90}$'), 'Model, single $L$: dashed edges']
    fig.legend(handles=handles, labels=labels, loc='upper left', bbox_to_anchor=((AX0 + AW + GAP) / FW, (DY + DH) / FH),
               ncol=1, frameon=False, fontsize=28, handlelength=2.2, handleheight=0.9, labelspacing=0.3, borderaxespad=0,
               handler_map={tuple: HandlerTuple(ndivide=None, pad=0.2)})
    save(fig, 'fig4_locations' if anchor == 'A' else 'fig4_locations_anchorB', out, png)


def fig_distributions(bs, L0, lam, out, png):
    """Locations 1 and 2, cumulative over the platform cells: a, distance d to the nearest supply bank, with each
    location's own L and the single L marked; b, relative concentration C with the location's own L (solid) and with
    the single L of the marsh (dashed)."""
    import matplotlib.pyplot as plt
    from matplotlib.lines import Line2D
    qs = np.linspace(0, 100, 401)
    dq = {n: np.percentile(bs[n]['d'], qs) for n in LOC}
    FW, FH = 15.0, 5.5
    fig = plt.figure(figsize=(FW, FH))
    axA = fig.add_axes([1.95 / FW, 1.3 / FH, 5.2 / FW, 3.7 / FH])
    axB = fig.add_axes([9.45 / FW, 1.3 / FH, 5.2 / FW, 3.7 / FH])
    # a: distance to the nearest supply bank; triangles on the d axis at each location's own L and at the single L
    for n, (num, col) in LOC.items():
        axA.plot(dq[n], qs, color=col, lw=5.0, zorder=3)
        axA.plot([bs[n]['r']['L_m']], [3.5], '^', ms=24, mfc=col, mec='white', mew=1.5, zorder=5, clip_on=False)
    axA.plot([L0], [3.5], '^', ms=24, mfc='#8a8a8a', mec='white', mew=1.5, zorder=4, clip_on=False)
    axA.set_xlim(0, 400); axA.set_ylim(0, 100); axA.set_xticks([0, 100, 200, 300, 400]); axA.set_yticks([0, 25, 50, 75, 100])
    axA.set_xlabel('Distance $d$ (m)')
    axA.set_ylabel('Platform\nwithin $d$ (%)')
    axA.legend(handles=[Line2D([], [], color=LOC['One'][1], lw=5, label='Location 1'),
                        Line2D([], [], color=LOC['Two'][1], lw=5, label='Location 2'),
                        Line2D([], [], color=INK, ls='none', marker='^', ms=22, label='own $L$'),
                        Line2D([], [], color='#8a8a8a', ls='none', marker='^', ms=22, label='single $L$')],
               loc='lower right', bbox_to_anchor=(1.0, 0.1), frameon=False, fontsize=28, handlelength=1.6, labelspacing=0.25,
               borderaxespad=0.1)
    # b: C with the location's own L (solid) and with the single L (dashed); quantiles of C follow from those of d
    for n, (num, col) in LOC.items():
        for L, ls, lw in ((bs[n]['r']['L_m'], '-', 5.0), (L0, (0, (4, 2)), 3.5)):
            axB.plot(np.exp(-lam * dq[n] / L), 100 - qs, color=col, lw=lw, ls=ls, zorder=3)
    axB.set_xlim(0, 1); axB.set_ylim(0, 100); axB.set_xticks([0, 0.25, 0.5, 0.75, 1.0]); axB.set_yticks([0, 25, 50, 75, 100])
    axB.set_xticklabels(['0', '0.25', '0.5', '0.75', '1'])
    axB.set_xlabel('Relative concentration $C$')
    axB.set_ylabel('Platform with\n$C$ or less (%)')
    axB.legend(handles=[Line2D([], [], color=INK, lw=5, label='own $L$'),
                        Line2D([], [], color=INK, lw=3.5, ls=(0, (4, 2)), label='single $L$')],
               loc='lower right', frameon=False, fontsize=28, handlelength=1.8, labelspacing=0.25, borderaxespad=0.1)
    for ax, let in ((axA, 'a'), (axB, 'b')):
        ax.text(-0.33, 1.03, pl(let), transform=ax.transAxes, fontsize=40, fontweight='bold', va='bottom')
    save(fig, 'fig5_distributions', out, png)


def write_box_stats(bs, out):
    keys = list(next(iter(bs.values()))['r'].keys())
    with open(out / 'box_stats.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(['location'] + keys)
        for n, (num, _) in LOC.items():
            w.writerow([num] + ['%.6g' % bs[n]['r'][k] for k in keys])
    log(f"wrote {shown(out / 'box_stats.csv')}")


# ---------------------------------------------------------------- main

def main():
    global FALLBACK
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=str(OUT), help='folder for the PDF files')
    ap.add_argument('--png', action='store_true', help='also write a PNG copy of each figure at 300 dpi')
    ap.add_argument('--cm', action='store_true', help="use matplotlib's own Computer Modern (cmr10) even if Latin Modern is found")
    ap.add_argument('--only', default='fig1,fig2,fig3,fig4',
                    help='comma-separated figures to draw (default: the four poster figures; fig5 is drawn only when named)')
    ap.add_argument('--anchor', choices=('A', 'B'), default='A',
                    help='fig4: A puts the centre of the model band on that of the Fig. 7 wedge, B the median C on the Fig. 5b line')
    a = ap.parse_args()
    want = {f.strip() for f in a.only.split(',') if f.strip()}
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    import logging
    for noisy in ('matplotlib.font_manager', 'fontTools'):      # font-file notices that do not affect the figures
        logging.getLogger(noisy).setLevel(logging.ERROR)
    import matplotlib
    matplotlib.use('Agg')
    font, where = (None, None) if a.cm else choose_font()
    FALLBACK = font is None
    style(font)
    log(f'font: {font} ({where}); PDF fonts Type {plt_fonttype()}' if font else
        "font: matplotlib's Computer Modern (cmr10); Latin Modern was " + ('not used (--cm)' if a.cm else 'not found'))
    grids, transform, summary = load_record()
    log(f'record run: {RUN.relative_to(ROOT)}')
    L0, lam = float(summary['platform']['single_L_m']), float(summary['Lambda']['0.0001'])
    st = load_state(summary)
    if not np.array_equal(grids['ray_end'] > 0, st['valid']):
        sys.exit('the platform cells differ from those of the record run; nothing drawn.')
    log(f"{len(st['mid']):,} supply-bank pieces and {int(st['orig1'].sum()):,} original 1 m cells, as in the record run")
    view = View(st, transform, grids['ray_end'].shape)
    boxes = load_boxes()
    bs = box_stats(st, transform, grids['C_single'].shape, boxes, L0, lam)
    write_box_stats(bs, out)
    if 'fig1' in want:
        fig_study_area(st, grids, view, boxes, out, a.png)
    if 'fig2' in want:
        fig_method(st, grids, view, boxes, bs, L0, lam, summary, out, a.png)
    if 'fig3' in want:
        fig_concentration_maps(st, grids, transform, boxes, bs, L0, lam, out, a.png)
    if 'fig4' in want:
        fig_locations(bs, L0, lam, load_draft(), out, a.png, a.anchor)
    if 'fig5' in want:
        fig_distributions(bs, L0, lam, out, a.png)
    log(f'done: {", ".join(sorted(want))} in {out}')


if __name__ == '__main__':
    main()
