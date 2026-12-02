# %% [markdown]
# # SiltShuffle Stage 03, step 1 — Which channels count as "main"? Width threshold vs Strahler order
#
# **North Inlet, mapped marsh polygons.** Prepared for discussion with Brad Murray.
#
# **Why this step.** The AGU analysis computes, for every platform cell, the distance *d* to the nearest
# channel, the exceedance fraction S(d) = A(distance > d) / A_platform and the supply index q = S^Λ.
# At our last meeting we discussed removing the finest mapped creeks first and focusing on the main channels
# before doing this network-wide. This notebook turns "finest creeks" into a reproducible rule and checks it
# against the literature.
#
# **Two possible definitions.**
#
# * *Strahler order* — used in the literature. Sullivan, Torres & Garrett (2019, JGR Earth Surface) filled
#   the 1st- and 2nd-order creeks of a 1.4 km² basin (Groves Creek, Georgia) in a 1 m DEM: drainage
#   density fell by 65 % (21.7 → 7.6 km km⁻²) with negligible change in overmarsh circulation and
#   tracer spreading. Filling orders 1–4 (−78 %) did change the system (switch to flood dominance;
#   loss of "short-circuiting" conduits).
# * *Width* — directly measurable on our polygons, with no centerline extraction and no choice about loops.
#
# **What the notebook does.**
#
# 1. Loads and cleans the mapped footprint.
# 2. Applies a width rule to the polygons: remove channels narrower than *w*.
# 3. Extracts centerlines on three 1.6 km × 1.6 km test areas, measures width, and assigns Strahler order.
# 4. Measures which orders each width threshold removes (calibrating width against order).
# 5. Tests how stable Strahler order is to the mapping of the smallest creeks.
# 6. Shows how the choice changes the closure metrics (d*, drainage density, low-supply patches) on test area C.
# 7. Summarizes a recommendation and the questions to settle.
#
# **Data.** If the original shapefiles are present in `marshAreaDigitization/`, they are used.
# Otherwise the notebook uses the geometry recovered from the Stage 01 PDF
# (`results/00_recovered_geometry/recovered_geometry.gpkg`), which reproduces the source footprint to
# 0.003 m² in area and the same 191 parts and 12 holes (Stage 02 validation).
# Runtime is about 3–4 minutes on a laptop.

# %%
from datetime import datetime, timezone
from pathlib import Path
import json
import platform
import sys
import time
import warnings

import numpy as np
import pandas as pd
import shapely
import matplotlib.pyplot as plt

HERE = Path.cwd()
REPO = next((p for p in [HERE, *HERE.parents] if (p / 'SiltShuffle_stage03').is_dir()), None)
if REPO is None:
    raise RuntimeError('Open this notebook from the SiltShuffle repository (SiltShuffle_stage03/).')
if not (REPO / 'SiltShuffle_stage02' / 'supply_closure.py').exists():
    raise RuntimeError('SiltShuffle_stage02/ is missing: unzip the Stage 02 delivery into the repository first.')
sys.path.insert(0, str(REPO / 'SiltShuffle_stage03'))
import width_pruning as wp            # noqa: E402  polygon width rule
import centerline_order as co         # noqa: E402  centerlines, widths, Strahler order
import order_width_analysis as owa    # noqa: E402  comparisons and closure metrics
import plot_stage03 as pl             # noqa: E402  figures

pd.set_option('display.precision', 3)
pd.set_option('display.width', 160)
T0 = time.time()
print('repository folder:', REPO.name)

# %% [markdown]
# ### Settings
# Everything that changes a number is set here.

# %%
SOURCE_DIR = REPO / 'marshAreaDigitization'        # original shapefiles (not in Git)
RECOVERED = REPO / 'results' / '00_recovered_geometry' / 'recovered_geometry.gpkg'
DATASET = 'marshAreaPolygon'                        # "Full"; the Small version is used only for a comparison

H = 0.5                     # grid spacing for centerlines (m); WorldView-2 pixel size
WINDOW_HALF = 800.0         # test areas are 1.6 km x 1.6 km
MARGIN = 200.0              # extra ring around each test area (channels and sources outside the window)
TEST_AREAS = {              # window centres (EPSG:32617); C contains the Stage 01/02 pilot (FID 69)
    'C': (669181.8, 3686655.5),
    'N': (668900.0, 3690300.0),
    'S': (668800.0, 3683000.0),
}
SPECK_M2 = 25.0             # land specks smaller than this are ignored when tracing centerlines
SPUR_ASPECT, SPUR_MIN_LEN = 1.0, 2.0   # spur rule (see section 3)
FILL_FACTOR = 3.0           # trapped remnants narrower than FILL_FACTOR * w are filled (section 2)
W_NETWORK = [0, 2, 3, 5, 10, 20]                       # thresholds for the network-wide table (m)
W_CURVE = [1, 1.5, 2, 3, 4, 5, 6, 7, 8, 10, 12, 15, 20]  # thresholds for the calibration curves (m)
W_MAIN, W_BAND = 5.0, (3.0, 10.0)                      # proposed main threshold and sensitivity range
LAMBDA, Q_STAR = 3.0, 0.10                              # closure settings, as in Stage 02

STAMP = datetime.now(timezone.utc).strftime('%Y%m%d')
OUT = REPO / 'results' / f'03_width_vs_order_{STAMP}'
FIG = OUT / 'figures'
FIG.mkdir(parents=True, exist_ok=True)
print('outputs ->', OUT.relative_to(REPO))


def save(fig, name):
    fig.savefig(FIG / f'{name}.png', dpi=200, bbox_inches='tight')
    plt.show()

# %% [markdown]
# ## 1. The mapped footprint
#
# The union of the 257 Full polygons has 191 parts. 34 of them are digitizing slivers below 1 m² (0.5 m² in
# total) that touch real islands; they are dropped, leaving the real islands. The 12 mapped holes are areas
# inside the marsh that are not marsh (ponds or upland hammocks). They are **excluded**: never platform,
# never a sediment source.

# %%
src_shp = SOURCE_DIR / f'{DATASET}.shp'
if src_shp.exists():
    union, input_info = wp.load_source_footprint(SOURCE_DIR, DATASET)
    small_union = (wp.load_source_footprint(SOURCE_DIR, 'marshAreaPolygonSmall')[0]
                   if (SOURCE_DIR / 'marshAreaPolygonSmall.shp').exists() else None)
else:
    layer = {'marshAreaPolygon': 'full_union', 'marshAreaPolygonSmall': 'small_union'}[DATASET]
    union, input_info = wp.load_recovered_footprint(RECOVERED, layer)
    small_union = wp.load_recovered_footprint(RECOVERED, 'small_union')[0]
fp = wp.clean_footprint(union)
print('input:', input_info['mode'], '|', input_info['path'])
print(f'union parts {len(wp.polygon_parts(union))}; islands kept {fp.n_islands}; '
      f'slivers dropped {fp.sliver_parts_dropped} ({fp.sliver_area_dropped_m2:.2f} m2)')
print(f'platform area {fp.platform.area/1e6:.3f} km2; mapped boundary {fp.platform.length/1e3:.1f} km; '
      f'excluded holes {len(fp.hole_areas_m2)} ({sum(fp.hole_areas_m2)/1e4:.1f} ha)')

# %% [markdown]
# **Full vs Small is a choice of domain, not of mapping detail.** Small equals Full minus a few large
# blocks (mostly the southern marsh). Apart from those blocks the two versions are identical; the remaining
# differences are numerical slivers.

# %%
small_missing = None
if small_union is not None:
    diff = union.difference(small_union)
    parts = np.array([p.area for p in wp.polygon_parts(diff)])
    big = parts >= 1000
    small_missing = shapely.union_all([p for p in wp.polygon_parts(diff) if p.area >= 1000])
    print(f'Full minus Small: {diff.area/1e6:.3f} km2 in {big.sum()} blocks >= 1000 m2 '
          f'({parts[big].sum()/1e6:.3f} km2); {np.count_nonzero(~big)} remaining pieces total '
          f'{parts[~big].sum():.1f} m2')

# %% [markdown]
# **Figure 1.** The mapped platform and the three test areas used below. C contains the Stage 01/02 pilot;
# N and S sample the northern and southern marsh (S lies in the part that Small omits).

# %%
windows = {k: (x0 - WINDOW_HALF, y0 - WINDOW_HALF, x0 + WINDOW_HALF, y0 + WINDOW_HALF)
           for k, (x0, y0) in TEST_AREAS.items()}
fig = pl.fig_footprint(fp, windows, small_missing=small_missing)
save(fig, 'fig1_footprint_test_areas')

# %% [markdown]
# ## 2. The width rule on the polygons
#
# Removing every channel narrower than *w* is a morphological **closing** of the platform with a disk of
# diameter *w*: `platform.buffer(+w/2).buffer(-w/2)`. It fills every gap that the disk cannot pass through.
#
# Where a creek narrows below *w* somewhere along its length, the wider water upstream of the constriction is
# left enclosed (a **trapped remnant**). Rule used here:
#
# * remnants narrower than 3*w* (maximum inscribed circle) are parts of a near-threshold creek: they are
#   filled and become platform, as in a creek-filling experiment;
# * wider enclosed water bodies are kept as water and listed for review. In practice they are wider channel
#   reaches behind a narrower reach, or non-marsh features whose role must be classified in the next step.
#
# Mapped holes stay excluded at every *w*. Edges of the outer footprint (open water vs upland) are not
# classified yet, so the network-wide numbers below treat all boundaries alike.

# %%
t = time.time()
net_rows, pruned = wp.network_summary(fp, W_NETWORK, fill_factor=FILL_FACTOR)
net = pd.DataFrame(net_rows).set_index('w_m')
net.to_csv(OUT / 'network_summary.csv')
print(f'closing for {len(W_NETWORK)} thresholds: {time.time()-t:.0f} s')
net[['platform_area_km2', 'area_added_km2', 'boundary_length_km', 'boundary_length_pct_of_mapped',
     'islands_ge_100m2', 'equivalent_density_km_1', 'trapped_filled_n', 'trapped_kept_n', 'trapped_kept_m2']]

# %% [markdown]
# Reading the table: `equivalent_density` is P / (2A), the drainage density of parallel channels with the same
# bank length and platform area (the matching rule of the Stage 02 controls). `trapped_kept` are the enclosed
# water bodies wider than 3*w*. The largest of them (about 12 ha, near 667,000 E / 3,688,800 N) is an elongated
# non-marsh feature connected to the open water only by a narrow gap; its role (upland ridge, impoundment or
# water) must be classified before the network-wide closure.

# %%
for w in W_NETWORK[1:]:
    kept = pruned[w].trapped_kept
    if kept:
        big = sorted(zip([k.area for k in kept], pruned[w].trapped_kept_width_m, kept), key=lambda z: -z[0])[:3]
        txt = '; '.join(f'{a:,.0f} m2, {wd:.0f} m wide at ({g.centroid.x:,.0f}, {g.centroid.y:,.0f})'
                        for a, wd, g in big)
        print(f'w = {w:>2} m: {len(kept)} kept enclosed water bodies; largest: {txt}')

# %% [markdown]
# ## 3. Centerlines and Strahler order on test area C, step by step
#
# Test area C (1.6 km × 1.6 km) contains the Stage 01/02 pilot polygon. All raster steps use a 0.5 m grid on
# the window plus a 200 m margin, so channels and sources just outside the window are included.
#
# **3a. Water mask and centerline.** Water = domain − platform − excluded holes. Land specks below 25 m² are
# ignored (they would create tiny loops). The centerline is the skeleton of the water mask
# (`skimage.morphology.skeletonize`). The mask is padded by edge replication first, so channels that leave the
# domain run straight out of it.

# %%
cx, cy = TEST_AREAS['C']
win_c = (cx - WINDOW_HALF, cy - WINDOW_HALF, cx + WINDOW_HALF, cy + WINDOW_HALF)
grid = co.Grid.from_bounds(win_c[0] - MARGIN, win_c[1] - MARGIN, win_c[2] + MARGIN, win_c[3] + MARGIN, H)
dbox = shapely.box(*grid.bounds)
islands_c = [p for p in wp.polygon_parts(fp.platform) if p.intersects(dbox.buffer(100))]
water, land, excl = co.water_mask(grid, shapely.union_all(islands_c).intersection(dbox),
                                  fp.excluded.intersection(dbox), SPECK_M2)
skel = co.channel_skeleton(water, pad_px=int(80 / H))
print(f'grid {grid.shape}, water {water.mean():.1%} of the domain, centerline pixels {skel.sum():,}')

# %% [markdown]
# **3b. From pixels to a channel graph.** Pixels with three or more neighbours are junctions (adjacent junction
# pixels form one node); pixels with one neighbour are channel ends; the pixel chains between them are the
# channel segments. A diagonal step is not used when the same two pixels are also linked through an orthogonal
# neighbour, which removes three-pixel triangles.
#
# **3c. Width and spurs.** The half-width *r* at every centerline pixel is the exact distance from the pixel
# centre to the mapped polygon boundary (vector, as in Stage 01). Width = 2*r* + *h*/2: a raster centerline
# pixel lies on average *h*/4 off the true axis (checked on synthetic straight channels 1–12 m wide; mean bias
# −0.255 m at *h* = 0.5 m; residual about ±0.25 m). A dead-end segment is a **spur** (a bank irregularity, not a
# creek) when it reaches less than max(its own width, 2 m) beyond the bank of the channel it joins.

# %%
G = co.skeleton_graph(skel, grid)
n0 = (G.number_of_nodes(), G.number_of_edges())
x, y = grid.xy(G.graph['rr'], G.graph['cc'])
co.attach_half_widths(G, co.nearest_distance(x, y, co.boundary_tree(islands_c)))
n_spurs = co.prune_spurs(G, aspect=SPUR_ASPECT, min_len=SPUR_MIN_LEN, protect=co.border_nodes(G))
print(f'graph: {n0[0]} nodes / {n0[1]} segments -> {n_spurs} spurs removed -> '
      f'{G.number_of_nodes()} nodes / {G.number_of_edges()} segments')

# %% [markdown]
# **3d. Loops vs trees, then Strahler order.** Every channel that runs around an island is part of a loop.
# Strahler order is defined only on trees, so the graph is split in two:
#
# * **loop channels** — segments that lie on a loop (the domain edge counts as connected to the outside);
#   these are the channels between islands, including narrow through-creeks that cut an island in two;
# * **blind-creek trees** — everything else, i.e. the dendritic, dead-ended creek networks inside islands, each
#   rooted where it meets a loop channel.
#
# Trees that contain a loop of their own are flagged "reticulated" and left out of the order statistics, as
# Novakowski et al. (2004) did for North Inlet. Trees cut by the domain edge are flagged and left out. On each
# tree: dead ends are order 1; where the two highest incoming orders are equal, the order increases by one.

# %%
co.classify(G, co.border_nodes(G))
area_c = owa.TestArea(window=win_c, grid=grid, water=water, land=land, excluded=excl,
                      in_window=grid.window_mask(*win_c), islands=islands_c, G=G,
                      edges=owa.annotate_edges(G, win_c), spurs_removed=n_spurs)
edges_c = pd.DataFrame(area_c.edges)
inw = edges_c[edges_c.in_window]
print('segments whose midpoint lies in the window:')
print(inw.groupby('cls').agg(segments=('length_m', 'size'), centerline_km=('own_length_m', lambda s: s.sum() / 1e3)))

# %% [markdown]
# **Figure 2.** Test area C: loop channels (dark grey) and blind-creek trees coloured by Strahler order.

# %%
fig = pl.fig_orders_window(area_c, 'Test area C: loop channels and blind-creek Strahler order')
save(fig, 'fig2_orders_area_C')

# %% [markdown]
# Per-order summary for test area C. *Streams* are Strahler streams (chains of equal-order segments);
# *segments* run between junctions. Median width ignores the parts of a segment inside the junction disks at
# its ends; mouth width is the median over the first 10 m beyond the receiving channel's bank.

# %%
def order_summary(edges_df, G, window_area_km2):
    t = edges_df[(edges_df.in_window) & (edges_df.cls == 'tree') & edges_df.order.notna()]
    st = pd.DataFrame(co.streams(G))
    out = t.groupby('order').agg(segments=('length_m', 'size'),
                                 centerline_km=('own_length_m', lambda s: s.sum() / 1e3),
                                 mean_segment_m=('length_m', 'mean'),
                                 width_median_m=('width_median_m', 'median'),
                                 width_q25_m=('width_median_m', lambda s: s.quantile(0.25)),
                                 width_q75_m=('width_median_m', lambda s: s.quantile(0.75)),
                                 mouth_width_m=('mouth_width_m', 'median'))
    if len(st):
        out['streams_in_domain'] = st.groupby('order').size()
    out.index = out.index.astype(int)
    return out

window_km2 = (2 * WINDOW_HALF / 1e3) ** 2
summary_c = order_summary(edges_c, G, window_km2)
summary_c

# %% [markdown]
# **Sanity check against Novakowski et al. (2004).** They traced creek centerlines at North Inlet on 0.7 m
# imagery (8.67 km², 56 islands): maximum order 5, regional drainage density 13.1 km km⁻², and 6 % of channel
# length in reticulating networks (excluded). The centerline density here is computed the same way (all
# centerline length in the window ÷ window area).

# %%
cl_km = owa.retained_centerline_km(area_c, np.zeros_like(area_c.water))
print(f'centerline density, test area C: {cl_km / window_km2:.1f} km/km2 '
      f'(loop channels {inw[inw.cls == "core"].own_length_m.sum() / 1e3 / window_km2:.1f}, '
      f'blind-creek trees {inw[inw.cls == "tree"].own_length_m.sum() / 1e3 / window_km2:.1f})')
print('reticulated share of centerline length:',
      f'{inw[inw.cls == "reticulated"].own_length_m.sum() / max(inw.own_length_m.sum(), 1):.1%}')

# %% [markdown]
# ## 4. Which Strahler orders does a width threshold remove?
#
# The same pipeline runs on test areas N and S. For each threshold *w* the polygon rule of section 2 is
# rasterized, and every centerline pixel is checked: is it inside water that the rule removes? The result is
# the share of each order's centerline length that the rule removes (only the part of each segment beyond the
# bank of the channel it joins is counted).

# %%
areas = {'C': area_c}
for name, (x0, y0) in TEST_AREAS.items():
    if name == 'C':
        continue
    t = time.time()
    areas[name] = owa.build_test_area(fp, (x0 - WINDOW_HALF, y0 - WINDOW_HALF, x0 + WINDOW_HALF, y0 + WINDOW_HALF),
                                      margin=MARGIN, h=H, speck_m2=SPECK_M2, spur_aspect=SPUR_ASPECT,
                                      spur_min_len=SPUR_MIN_LEN)
    print(f'test area {name}: {time.time()-t:.0f} s')

masks, curves = {}, {}
for name, A in areas.items():
    t = time.time()
    fpl = owa.local_footprint(fp, A)
    masks[name], _ = owa.width_pruned_masks(A, fpl, sorted(set(W_CURVE) | {W_MAIN}), fill_factor=FILL_FACTOR)
    curves[name] = {w: owa.removal_by_order(A, masks[name][w]) for w in W_CURVE}
    print(f'width rule on test area {name}: {time.time()-t:.0f} s')

# %% [markdown]
# **Figure 3.** Test area C: each channel the width rule removes, coloured by the threshold at which it
# disappears.

# %%
cls_c = pl.removal_classes_image(masks['C'])
fig = pl.fig_removal_window(area_c, cls_c, 'Test area C: channels removed by the width rule')
save(fig, 'fig3_removal_area_C')

# %% [markdown]
# **Figure 4.** The same 500 m × 500 m part of test area C: (a) the width rule, (b) the Strahler orders.

# %%
fig = pl.fig_zoom_compare(area_c, cls_c, (668700.0, 3686950.0), size=500)
save(fig, 'fig4_zoom_width_vs_order')

# %% [markdown]
# **Figure 5.** Width of each blind-creek segment by Strahler order in the three test areas, and the creek-mouth
# widths by order reported by Sullivan et al. (2019, their Table 1) for Groves Creek. Log scale.

# %%
fig = pl.fig_width_by_order({k: A.edges for k, A in areas.items()})
save(fig, 'fig5_width_by_order')
per_area = pd.concat({k: order_summary(pd.DataFrame(A.edges), A.G, window_km2)[
    ['segments', 'centerline_km', 'width_median_m', 'width_q25_m', 'width_q75_m', 'mouth_width_m']]
    for k, A in areas.items()}, names=['area', 'order'])
per_area.to_csv(OUT / 'order_width_summary.csv')
per_area

# %% [markdown]
# **Figure 6.** Share of each order's centerline length removed by the width rule, as a function of *w*.
# Dashed vertical line: proposed main threshold; grey band: proposed sensitivity range.

# %%
fig = pl.fig_removal_curves(curves, mark_w=(W_MAIN,), band=W_BAND)
save(fig, 'fig6_removal_curves')

rows = []
for name, cv in curves.items():
    for w, (frac, tot) in cv.items():
        for key, f in frac.items():
            rows.append({'area': name, 'w_m': w, 'channels': 'loop' if key == 'core' else f'order {key}',
                         'share_removed': f, 'centerline_km': tot[key] / 1e3})
removal = pd.DataFrame(rows)
removal.to_csv(OUT / 'width_order_removal.csv', index=False)
removal[removal.w_m.isin([2, 3, 5, 6, 10, 20])].pivot_table(index=['area', 'w_m'], columns='channels',
                                                              values='share_removed')

# %% [markdown]
# **Best-matching threshold.** For an order-based rule "remove orders ≤ *k*", the width that best reproduces it
# maximizes the balanced accuracy: the mean of (share of orders ≤ *k* removed) and (share of the other channels
# kept). Computed twice: against the higher-order blind creeks only, and against those plus the loop channels
# (which an order rule never removes).

# %%
best = []
for name, cv in curves.items():
    tot = cv[W_CURVE[0]][1]
    orders = sorted(k for k in tot if k != 'core')
    for k in (1, 2):
        if k >= max(orders):
            continue
        for keep_label, keep in (('higher orders', [o for o in orders if o > k]),
                                 ('higher orders + loops', [o for o in orders if o > k] + ['core'])):
            b = owa.best_threshold(cv, [o for o in orders if o <= k], keep)
            if b:
                best.append({'area': name, 'rule': f'orders <= {k}', 'kept set': keep_label, 'best w (m)': b[0],
                             'removed share': b[2], 'kept share': b[3], 'balanced accuracy': b[1]})
best = pd.DataFrame(best)
best.to_csv(OUT / 'best_width_per_order_rule.csv', index=False)
best

# %% [markdown]
# ## 5. How stable is Strahler order?
#
# Strahler order depends on how completely the smallest creeks were mapped: dropping one first-order tributary
# can lower the order of a long reach downstream. Test: suppose creeks narrower than 1.5, 2 or 3 m had not been
# mapped. Dead-end segments narrower than that are removed (repeatedly), orders are recomputed, and the
# remaining blind-creek length whose order changes is measured. Widths of the remaining channels do not change
# at all in this test.

# %%
shift = []
for name, A in areas.items():
    for mw in (1.5, 2.0, 3.0):
        s = owa.order_shift_without_small(A, mw)
        shift.append({'area': name, 'unmapped below (m)': mw,
                      'tree km removed': s['removed_tree_length_km'],
                      'remaining tree km': s['remaining_tree_length_km'],
                      'share with lower order': s['share_order_lowered'],
                      **{f'order {o} lowered': v for o, v in s['share_lowered_by_order'].items()}})
shift = pd.DataFrame(shift)
shift.to_csv(OUT / 'order_stability.csv', index=False)
shift

# %% [markdown]
# ## 6. Effect on the closure metrics (test area C)
#
# Stage 02 closure, unchanged: sources are the channel cells kept in each scenario (margin included), the
# platform is every other cell of the window, *d* is the distance to the nearest kept channel, S(d) is
# normalized on the window platform, q = S^Λ with Λ = 3, low supply is q < 0.1, patches use 8-connectivity.
# Scenarios: the width rule for every *w*, and the order rule (fill all blind creeks of order ≤ *k*).
# The order rule removes a water cell when its nearest centerline pixel belongs to a removed creek and it lies
# outside the maximal disk of the nearest kept centerline pixel, so receiving channels keep their full width.
#
# As in Stage 02, the platform-mean q (= 1/(Λ+1) = 0.25) and the low-supply area fraction
# (= q*^(1/Λ) = 0.464) do not depend on the network; they are listed as numerical checks. What changes is the
# distance at which supply becomes low (d*), the drainage density, and how the low-supply area is arranged.

# %%
A = area_c
owner = owa.edge_owner(A)
order_masks = {k: owa.order_pruned(A, k, owner=owner) for k in (1, 2, 3)}
del owner
metric_rows, fields = [], {}
for w in [0] + W_CURVE:
    rem = np.zeros_like(A.water) if w == 0 else masks['C'][w]
    r, f = owa.scenario_metrics(A, rem, LAMBDA, Q_STAR)
    r.update(scenario='mapped' if w == 0 else f'width {w:g} m', rule='width', w_m=float(w),
             centerline_km_per_km2=owa.retained_centerline_km(A, rem) / window_km2)
    metric_rows.append(r)
    if w in (0, W_MAIN, 10):
        fields[r['scenario']] = f
for k, rem in order_masks.items():
    r, f = owa.scenario_metrics(A, rem, LAMBDA, Q_STAR)
    r.update(scenario=f'orders <= {k}', rule='order', w_m=np.nan,
             centerline_km_per_km2=owa.retained_centerline_km(A, rem) / window_km2)
    metric_rows.append(r)
    fields[r['scenario']] = f
metrics = pd.DataFrame(metric_rows)
metrics.to_csv(OUT / 'closure_metrics_area_C.csv', index=False)
cols = ['scenario', 'centerline_km_per_km2', 'platform_area_m2', 'd_star_m', 'd_max_m', 'largest_patch_m2',
        'n_patches_ge_100m2', 'effective_mesh_m2', 'mean_q', 'low_fraction']
show = metrics[cols].copy()
for c in ('platform_area_m2', 'largest_patch_m2', 'effective_mesh_m2'):
    show[c.replace('_m2', '_ha')] = show.pop(c) / 1e4
show.set_index('scenario')

# %% [markdown]
# **Figure 7.** Closure metrics against *w* (blue) with the order-rule scenarios as dashed reference lines: where
# a dashed line crosses the blue curve is the width that gives the same metric as that order rule.

# %%
wrows = metrics[metrics.rule == 'width'].to_dict('records')
orows = metrics[(metrics.rule == 'order') & metrics.scenario.isin(['orders <= 1', 'orders <= 2'])].to_dict('records')
fig = pl.fig_metric_curves(wrows, orows, [('centerline_km_per_km2', 'Centerline density (km km⁻²)', 1.0),
                                          ('d_star_m', 'd* where q drops below 0.1 (m)', 1.0),
                                          ('largest_patch_m2', 'Largest low-supply patch (ha)', 1e-4)])
save(fig, 'fig7_metrics_vs_w')

def crossing(xs, ys, target):
    """Smallest w at which the metric curve reaches `target` (linear interpolation)."""
    for (x0, y0), (x1, y1) in zip(zip(xs, ys), zip(xs[1:], ys[1:])):
        if (y0 - target) * (y1 - target) <= 0 and y1 != y0:
            return x0 + (target - y0) * (x1 - x0) / (y1 - y0)
    return np.nan

ws_ = [r['w_m'] for r in wrows]
equiv = pd.DataFrame([{'order rule': r['scenario'],
                       **{m: crossing(ws_, [q[m] for q in wrows], r[m])
                          for m in ('centerline_km_per_km2', 'd_star_m')}} for r in orows]).set_index('order rule')
equiv.columns = ['w with same centerline density (m)', 'w with same d* (m)']
equiv

# %% [markdown]
# **Figure 8.** Low-supply cells (q < 0.1) on test area C for the mapped network, the proposed main threshold,
# *w* = 10 m, and the order rule "orders ≤ 2". The darkest colour is the largest connected low-supply patch.

# %%
panels = [(name, fields[name]) for name in ['mapped', f'width {W_MAIN:g} m', 'width 10 m', 'orders <= 2']]
fig = pl.fig_low_supply(area_c, panels, LAMBDA, Q_STAR)
save(fig, 'fig8_low_supply_maps')

# %% [markdown]
# ### Key numbers of this run

# %%
mw = per_area['width_median_m'].unstack(0).round(1)
print('median segment width (m) by order and test area:')
print(mw.to_string())
s2 = shift[shift['unmapped below (m)'] == 2.0].set_index('area')['share with lower order']
print('\nshare of remaining blind-creek length whose order drops if creeks < 2 m were unmapped:',
      ', '.join(f'{k} {v:.0%}' for k, v in s2.items()))
loops = inw[inw.cls == 'core'].own_length_m.sum() / inw.own_length_m.sum()
print(f'loop channels: {loops:.0%} of the centerline length in test area C')
fr, _ = curves['C'][W_MAIN]
print(f'w = {W_MAIN:g} m in test area C removes: ' +
      ', '.join(f'{"loops" if k == "core" else "order " + str(k)} {v:.0%}' for k, v in sorted(fr.items(), key=str)))
m = metrics.set_index('scenario')
for name in ['mapped', 'width 3 m', f'width {W_MAIN:g} m', 'width 10 m', 'orders <= 1', 'orders <= 2']:
    r = m.loc[name]
    print(f'{name:>12}: centerline {r.centerline_km_per_km2:4.1f} km/km2, d* {r.d_star_m:5.1f} m, '
          f'patches >= 100 m2 {int(r.n_patches_ge_100m2):3d}, largest {r.largest_patch_m2/1e4:5.1f} ha, '
          f'mean q {r.mean_q:.3f}, low fraction {r.low_fraction:.3f}')

# %% [markdown]
# ## 7. Summary and proposal
#
# *Numbers quoted here come from the run on the recovered geometry (20 Nov 2026). The "key numbers" cell above
# prints the same quantities for the current run and is authoritative if the two differ.*
#
# 1. **A Strahler order is not a fixed width.** Median segment widths of order-1 creeks are 1.9 m (S), 2.7 m (C)
#    and 2.9 m (N); of order-2 creeks 2.7, 4.7 and 6.9 m. All four orders in area S are narrower than about 5 m.
#    "Remove orders 1–2" therefore means roughly 2–3 m in S, 4–8 m in C, and 12–15 m in N.
# 2. **Order is the less stable measure.** If creeks narrower than 2 m had not been mapped, 9 % (C), 11 % (N) and
#    40 % (S) of the remaining blind-creek length would drop to a lower order. Widths would not change.
# 3. **Order covers only the tree-like part of the network.** 38 % of the centerline length in area C lies on
#    loops between islands, where Strahler order is undefined. A width rule treats loops and creeks alike.
#    Sullivan et al. (2019) removed the reticulated (net-like) drainage of their basin first; that changed their
#    results by less than 0.05 %.
# 4. **Width is the hydraulically relevant measure.** Conveyance and tidal prism scale with channel cross-section.
#    Read in widths, Sullivan et al. filled creeks with mouths of 4.4 ± 2.9 m (order 1) and 5.9 ± 2.7 m (order 2)
#    with negligible effect, and saw clear effects only once creeks with 7.6–10.5 m mouths (orders 3–4) were also
#    filled.
# 5. **Proposal: one width threshold for all of North Inlet; main *w* = 5 m; sensitivity runs at 3 m and 10 m;
#    the mapped network (*w* = 0) as the other end member.** In area C, 5 m removes 84 % of order-1 and 71 % of
#    order-2 length, but 20 % of order-3 length and 11 % of loop channels; centerline density falls from 10.3 to
#    5.0 km km⁻² (−52 %; Sullivan's orders 1–2: −65 %). The 3–10 m range brackets both order rules in area C:
#    "orders ≤ 1" matches *w* ≈ 3 m and "orders ≤ 2" matches *w* ≈ 7–8 m in centerline density and d*.
# 6. **What the threshold does to the closure.** The platform-mean q and the low-supply fraction do not change
#    (checks). The threshold moves d* (24.9 m mapped, 50.6 m at 5 m, 74.4 m at 10 m), merges low-supply patches
#    (44, 15 and 8 patches ≥ 100 m²) and can move the largest connected low-supply patch to another island
#    (Figure 8). The arrangement result must therefore always be reported together with its threshold.
#
# **To settle with Brad.**
#
# * Width as the definition, with 5 m main and 3 / 10 m sensitivity? Or anchor the main run to "orders ≤ 2"
#   in area C (*w* ≈ 8 m)?
# * Remove narrow loop channels (through-creeks that split islands) by the same rule? It merges islands; an order
#   rule would keep them.
# * Trapped remnants: fill below 3*w*, keep and review above — acceptable?
# * Before the network-wide run, boundary roles are needed: the outer footprint edge (open water vs upland) and
#   the enclosed 12 ha feature near 667,000 E / 3,688,800 N. That is the next step.

# %% [markdown]
# ## 8. Files written
#
# Centerlines with order and width (one GeoPackage layer per test area), the pruned platform at the main
# threshold, and the enclosed water bodies kept for review, for inspection in QGIS. Also a provenance record.

# %%
import fiona
from shapely.geometry import mapping

gpkg = OUT / 'stage03_network_definition.gpkg'
schema = {'geometry': 'LineString', 'properties': {
    'area': 'str', 'cls': 'str', 'order': 'int', 'length_m': 'float', 'width_median_m': 'float',
    'mouth_width_m': 'float', 'in_window': 'int', 'removed_at_w_m': 'float'}}
for name, A in areas.items():
    rr, cc = A.G.graph['rr'], A.G.graph['cc']
    ws_sorted = sorted(masks[name])
    with fiona.open(gpkg, 'w', driver='GPKG', layer=f'centerlines_{name}', crs='EPSG:32617', schema=schema) as dst:
        rows_by_key = {(r['u'], r['v'], r['key']): r for r in A.edges}
        for key, geom in co.lines_for_export(A.G):
            r = rows_by_key[key]
            own, wts = owa.own_pixels(A.G, *key)
            d = A.G.edges[key]
            start = d['down'] if d.get('down') is not None else d['u0']
            path = co.oriented_path(A.G, *key, start)
            removed_at = None
            for w in ws_sorted:
                hit = masks[name][w][rr[path], cc[path]]
                if wts[own & hit].sum() >= 0.5 * wts[own].sum():
                    removed_at = float(w)
                    break
            dst.write({'geometry': mapping(geom), 'properties': {
                'area': name, 'cls': r['cls'], 'order': int(r['order']) if r['order'] is not None else None,
                'length_m': r['length_m'], 'width_median_m': r['width_median_m'],
                'mouth_width_m': r['mouth_width_m'], 'in_window': int(r['in_window']),
                'removed_at_w_m': removed_at}})
poly_schema = {'geometry': 'MultiPolygon', 'properties': {'w_m': 'float', 'what': 'str'}}
with fiona.open(gpkg, 'w', driver='GPKG', layer=f'pruned_platform_w{W_MAIN:g}m', crs='EPSG:32617',
                schema=poly_schema) as dst:
    pn = wp.width_prune(fp, W_MAIN, fill_factor=FILL_FACTOR)
    dst.write({'geometry': mapping(pn.platform), 'properties': {'w_m': W_MAIN, 'what': 'platform after width rule'}})
with fiona.open(gpkg, 'w', driver='GPKG', layer='enclosed_water_kept_for_review', crs='EPSG:32617',
                schema={'geometry': 'Polygon', 'properties': {'w_m': 'float', 'inscribed_width_m': 'float'}}) as dst:
    for w in W_NETWORK[1:]:
        for g, wd in zip(pruned[w].trapped_kept, pruned[w].trapped_kept_width_m):
            dst.write({'geometry': mapping(g), 'properties': {'w_m': float(w), 'inscribed_width_m': wd}})

import importlib.metadata as md
prov = {
    'created_utc': datetime.now(timezone.utc).isoformat(timespec='seconds'),
    'input': input_info, 'settings': {
        'h_m': H, 'window_half_m': WINDOW_HALF, 'margin_m': MARGIN, 'test_areas': TEST_AREAS,
        'speck_m2': SPECK_M2, 'spur_aspect': SPUR_ASPECT, 'spur_min_len_m': SPUR_MIN_LEN,
        'fill_factor': FILL_FACTOR, 'w_network': W_NETWORK, 'w_curve': W_CURVE, 'w_main': W_MAIN,
        'w_band': W_BAND, 'lambda': LAMBDA, 'q_star': Q_STAR},
    'environment': {'python': platform.python_version(), 'platform': platform.platform(),
                    **{p: md.version(p) for p in ('numpy', 'scipy', 'shapely', 'networkx', 'scikit-image',
                                                  'rasterio', 'fiona', 'pandas', 'matplotlib')}},
    'runtime_s': round(time.time() - T0, 1),
}
(OUT / 'provenance.json').write_text(json.dumps(prov, indent=2))
print('written:', *sorted(p.name for p in OUT.iterdir()), sep='\n  ')
print(f'total runtime {time.time() - T0:.0f} s')
