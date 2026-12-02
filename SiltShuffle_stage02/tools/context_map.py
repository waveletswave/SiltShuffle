#!/usr/bin/env python3
"""Locator figure: full mapped footprint and the FID 69 pilot (for slides/reports).

Reads any GeoPackage with layers 'full_union' and 'pilot_fid69' (for example the
output of recover_pdf_geometry.py). Display only; no geometry is modified.
"""
import argparse
from pathlib import Path

import fiona
import numpy as np
from shapely.geometry import shape
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.path import Path as MPath
from matplotlib.patches import PathPatch, Rectangle

INK, INK2, MUTED, AXIS = '#0b0b0b', '#52514e', '#898781', '#c3c2b7'
MARSH, PILOT = '#d5d9d3', '#2a78d6'


def polys(g):
    return [g] if g.geom_type == 'Polygon' else list(g.geoms)


def draw(ax, g, face, edge, lw, origin, scale):
    for p in polys(g):
        verts, codes = [], []
        for ring in [p.exterior, *p.interiors]:
            xy = (np.asarray(ring.coords)[:, :2] - origin) / scale
            verts.extend(xy)
            codes.extend([MPath.MOVETO] + [MPath.LINETO] * (len(xy) - 2) + [MPath.CLOSEPOLY])
        ax.add_patch(PathPatch(MPath(verts, codes), facecolor=face, edgecolor=edge, lw=lw))


def main():
    a = argparse.ArgumentParser(description=__doc__)
    a.add_argument('--gpkg', type=Path, required=True)
    a.add_argument('--out', type=Path, required=True, help='Output path without extension')
    a.add_argument('--slide', action='store_true', help='Larger type, no caption, PNG only')
    args = a.parse_args()
    k = 1.55 if args.slide else 1.0
    with fiona.open(args.gpkg, layer='full_union') as ds:
        full = shape(next(iter(ds))['geometry'])
    with fiona.open(args.gpkg, layer='pilot_fid69') as ds:
        pilot = shape(next(iter(ds))['geometry'])
    plt.rcParams.update({'font.family': 'sans-serif', 'font.sans-serif': ['Helvetica', 'Arial', 'DejaVu Sans'],
                         'font.size': 10 * k, 'axes.edgecolor': AXIS, 'axes.labelcolor': INK2, 'xtick.color': INK2,
                         'ytick.color': INK2, 'axes.titlesize': 11 * k, 'axes.titleweight': 'bold',
                         'axes.titlelocation': 'left', 'pdf.fonttype': 42})
    fig, axes = plt.subplots(1, 2, figsize=(9.6, 6.4), gridspec_kw={'width_ratios': [0.62, 1]}, layout='constrained')
    origin = np.array([665000.0, 3680000.0])
    ax = axes[0]
    draw(ax, full, MARSH, '#9aa39d', 0.15, origin, 1000)
    draw(ax, pilot, PILOT, PILOT, 0.8, origin, 1000)
    x0, y0, x1, y1 = full.bounds
    ax.set_xlim((x0 - origin[0]) / 1000 - 0.3, (x1 - origin[0]) / 1000 + 0.3)
    ax.set_ylim((y0 - origin[1]) / 1000 - 0.3, (y1 - origin[1]) / 1000 + 0.3)
    px0, py0, px1, py1 = pilot.bounds
    m = 380
    ax.add_patch(Rectangle(((px0 - m - origin[0]) / 1000, (py0 - m - origin[1]) / 1000),
                           (px1 - px0 + 2 * m) / 1000, (py1 - py0 + 2 * m) / 1000, fill=False, ec=INK, lw=0.9))
    ax.set_aspect('equal'); ax.set_xlabel('Easting offset (km)'); ax.set_ylabel('Northing offset (km)')
    ax.set_title(f'a  Mapped footprint, {full.area / 1e6:.1f} km²')
    ax = axes[1]
    o2 = np.array([np.floor((px0 - m) / 100) * 100, np.floor((py0 - m) / 100) * 100])
    draw(ax, full, MARSH, '#9aa39d', 0.4, o2, 1)
    draw(ax, pilot, PILOT, '#184f95', 0.8, o2, 1)
    ax.set_xlim(px0 - m - o2[0], px1 + m - o2[0]); ax.set_ylim(py0 - m - o2[1], py1 + m - o2[1])
    ax.set_aspect('equal'); ax.set_xlabel('Easting offset (m)'); ax.set_ylabel('Northing offset (m)')
    ax.set_title(f'b  Pilot FID 69: {pilot.area / 1e4:.2f} ha standalone component')
    ax.text(0.02, 0.02, 'White = unmapped gaps (channels / open water)', transform=ax.transAxes,
            fontsize=8.5 * k, color=INK2, bbox=dict(fc='white', ec=AXIS, lw=0.6, boxstyle='round,pad=0.3'))
    for a_ in axes:
        a_.set_facecolor('white')
    if not args.slide:
        fig.text(0.0, -0.02, f'EPSG:32617. Panel a origin E {origin[0]:,.0f}, N {origin[1]:,.0f}; panel b origin '
                 f'E {o2[0]:,.0f}, N {o2[1]:,.0f}. Geometry: repaired marshAreaPolygon union.',
                 fontsize=8, color=MUTED)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(str(args.out) + '.png', dpi=200, bbox_inches='tight')
    if not args.slide:
        fig.savefig(str(args.out) + '.pdf', bbox_inches='tight')


if __name__ == '__main__':
    main()
