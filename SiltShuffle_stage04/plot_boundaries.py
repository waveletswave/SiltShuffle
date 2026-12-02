"""Check map for Stage 04 boundaries (domain, non-source banks).

Import order follows the Stage 04 scripts that run on macOS: matplotlib first, the geometry
read with fiona next, rasterio last. The DEM is read once; the detail panel is cut from that
array instead of a second, boundless and resampled read.
"""
import faulthandler
faulthandler.enable()
import os
for _k in ('PROJ_LIB', 'PROJ_DATA'):
    if 'homebrew' in os.environ.get(_k, ''):
        os.environ.pop(_k)
import sys, argparse
from pathlib import Path
import numpy as np, shapely
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / 'SiltShuffle_stage03'))
import width_pruning as wp

ap = argparse.ArgumentParser()
ap.add_argument('--geometry', required=True); ap.add_argument('--layer', default='full_union')
ap.add_argument('--dem', required=True); ap.add_argument('--out', required=True)
a = ap.parse_args()
out = Path(a.out)
union, _ = wp.load_recovered_footprint(a.geometry, a.layer)
fp = wp.clean_footprint(union)
import fiona  # noqa: E402
with fiona.open(out / 'boundaries.gpkg', layer='analysis_domain') as s:
    domain = shapely.geometry.shape(next(iter(s))['geometry'])
with fiona.open(out / 'boundaries.gpkg', layer='dem_block_reference') as s:
    block_ref = shapely.geometry.shape(next(iter(s))['geometry'])
R = np.load(out / 'bank_roles.npz')
mid, upland, road, water_outer, zout, basis = R['mid'], R['upland'], R['road'], R['water_outer'], R['zout'], R['basis']
dem_b = basis == 'dem'
import rasterio  # noqa: E402
from rasterio.features import rasterize  # noqa: E402
with rasterio.open(a.dem) as s:
    T = s.transform; full = s.read(1)
valid = np.isfinite(full)


def dem_window(x0, x1, y0, y1):
    """DEM cells covering a map window, cut from the array in memory (NaN outside the DEM)."""
    c0, c1 = int(np.floor((x0 - T.c) / T.a)), int(np.ceil((x1 - T.c) / T.a))
    r0, r1 = int(np.floor((T.f - y1) / -T.e)), int(np.ceil((T.f - y0) / -T.e))
    z = np.full((r1 - r0, c1 - c0), np.nan, dtype='float32')
    rr0, rr1, cc0, cc1 = max(r0, 0), min(r1, full.shape[0]), max(c0, 0), min(c1, full.shape[1])
    if rr1 > rr0 and cc1 > cc0:
        z[rr0 - r0:rr1 - r0, cc0 - c0:cc1 - c0] = full[rr0:rr1, cc0:cc1]
    return z, (T.c + c0 * T.a, T.c + c1 * T.a, T.f + r1 * T.e, T.f + r0 * T.e)

SURF, PLAT, DOM = '#fcfcfb', '#d6d5ce', '#86b6ef'
C_ROAD, C_UP, C_UPN, C_WAT, C_WATN = '#e56635', '#6b2a0c', '#c48a5a', '#1c5cab', '#5aa0e6'

def panel(ax, x0, x1, y0, y1, h, dem_bg=False, s=1.6):
    from rasterio.transform import from_origin
    W, H = int((x1 - x0) / h), int((y1 - y0) / h)
    Tg = from_origin(x0, y1, h, h)
    plat = rasterize([(fp.platform, 1)], out_shape=(H, W), transform=Tg, fill=0, dtype='uint8').astype(bool)
    dom = rasterize([(domain, 1)], out_shape=(H, W), transform=Tg, fill=0, dtype='uint8').astype(bool)
    if dem_bg:
        z, ext = dem_window(x0, x1, y0, y1)
        ax.imshow(z, extent=ext, cmap='gray_r', vmin=-0.8, vmax=2.0, alpha=0.9)
        ax.imshow(np.ma.masked_where(~plat, plat), extent=(x0, x1, y0, y1), cmap='Greens', vmin=0, vmax=4, alpha=0.25)
    else:
        rgb = np.ones((H, W, 3)) * np.array([0.99, 0.99, 0.985])
        rgb[plat] = (0.84, 0.835, 0.81)
        rgb[plat & dom] = (0.78, 0.85, 0.78)
        ax.imshow(rgb, extent=(x0, x1, y0, y1))
    sel = (mid[:, 0] > x0) & (mid[:, 0] < x1) & (mid[:, 1] > y0) & (mid[:, 1] < y1)
    for m, c in [(water_outer & dem_b, C_WAT), (water_outer & ~dem_b, C_WATN), (upland & dem_b, C_UP),
                 (upland & ~dem_b, C_UPN), (road, C_ROAD)]:
        p = mid[sel & m]
        ax.scatter(p[:, 0], p[:, 1], s=s, color=c, lw=0, rasterized=True)
    for p in wp.polygon_parts(block_ref):
        xx, yy = p.exterior.xy; ax.plot(xx, yy, color='k', lw=0.8, ls=':')
    ax.set_xlim(x0, x1); ax.set_ylim(y0, y1)
    step = 1000 if x1 - x0 > 3000 else 200
    xt = np.arange(np.ceil(x0 / step) * step, x1, step); yt = np.arange(np.ceil(y0 / step) * step, y1, step)
    ax.set_xticks(xt); ax.set_yticks(yt)
    fmt = (lambda v: f'{v/1000:.0f}') if step == 1000 else (lambda v: f'{v/1000:.1f}')
    ax.set_xticklabels([fmt(v) for v in xt]); ax.set_yticklabels([fmt(v) for v in yt])
    ax.tick_params(labelsize=7); ax.set_xlabel('Easting (km)', fontsize=7); ax.set_ylabel('Northing (km)', fontsize=7)

fig = plt.figure(figsize=(13, 9.6))
ax1 = fig.add_axes([0.04, 0.06, 0.46, 0.86]); ax2 = fig.add_axes([0.55, 0.38, 0.43, 0.54])
panel(ax1, 665300, 671000, 3683800, 3692200, 4.0)
ax1.set_title('a  Domain and bank roles', fontsize=10, loc='left')
x0, x1, y0, y1 = 666300, 668400, 3688200, 3690200
panel(ax2, x0, x1, y0, y1, 1.0, dem_bg=True, s=2.5)
ax1.plot([x0, x1, x1, x0, x0], [y0, y0, y1, y1, y0], color='k', lw=0.8, ls=':')
ax2.set_title('b  NW road/bridge area on the DEM (darker = higher)', fontsize=10, loc='left')
handles = [Patch(color=(0.78, 0.85, 0.78), label='Domain: complete 5 m islands, >= 50% DEM cover'),
           Patch(color=(0.84, 0.835, 0.81), label='Platform outside the domain'),
           Line2D([], [], color='k', lw=0.8, ls=':', label='DEM block edge (reference only)'),
           Line2D([], [], color=C_ROAD, lw=3, label='Non-source: road/bridge'),
           Line2D([], [], color=C_UP, lw=3, label='Non-source: upland edge (DEM: land side)'),
           Line2D([], [], color=C_UPN, lw=3, label='Non-source: upland edge, inferred (no DEM; please check)'),
           Line2D([], [], color=C_WAT, lw=3, label='Outer edge on water: stays a supply bank (DEM)'),
           Line2D([], [], color=C_WATN, lw=3, label='Outer edge on water, inferred (no DEM; please check)')]
fig.legend(handles=handles, loc='lower left', bbox_to_anchor=(0.56, 0.06), fontsize=8.5, frameon=False)
fig.savefig(out / 'boundaries_check.png', dpi=150)
print('saved', out / 'boundaries_check.png')
