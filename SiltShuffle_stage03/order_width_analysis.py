"""Stage 03, part 3: compare width-based and order-based removal on a test area.

Functions used by the Stage 03 notebook:

* build_test_area   rasterize a window (+ margin), extract and order centerlines
* removal_by_order  how much of each Strahler order a removal mask takes away
* order_pruned      water removed when all tree edges of order <= k are filled
* scenario_metrics  S(d), q = S^Lambda and low-supply patches on the window
                    (Stage 02 closure, unchanged)
"""
from __future__ import annotations

from dataclasses import dataclass, field
import math
import sys
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import box
from scipy import ndimage

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import centerline_order as co  # noqa: E402
import width_pruning as wp  # noqa: E402


def stage02_closure():
    """Import the Stage 02 closure functions from the repository."""
    stage02 = HERE.parent / 'SiltShuffle_stage02'
    if str(stage02) not in sys.path:
        sys.path.insert(0, str(stage02))
    import supply_closure  # noqa: E402
    return supply_closure


@dataclass
class TestArea:
    window: tuple
    grid: co.Grid
    water: np.ndarray            # mapped water (land specks filled)
    land: np.ndarray             # mapped platform (rasterized)
    excluded: np.ndarray         # mapped ponds / hammocks
    in_window: np.ndarray        # cell centres inside the window
    islands: list                # whole islands intersecting the domain
    G: object                    # ordered centerline graph
    edges: list                  # edge_table rows (+ in_window, own-length)
    spurs_removed: int
    params: dict = field(default_factory=dict)


def build_test_area(fp, window, margin=200.0, h=0.5, speck_m2=25.0, pad_m=80.0,
                    spur_aspect=1.0, spur_min_len=2.0):
    xmin, ymin, xmax, ymax = window
    grid = co.Grid.from_bounds(xmin - margin, ymin - margin, xmax + margin, ymax + margin, h)
    dbox = box(*grid.bounds)
    islands = [p for p in wp.polygon_parts(fp.platform) if p.intersects(dbox.buffer(100.0))]
    plat = shapely.union_all(islands) if islands else shapely.Polygon()
    water, land, excl = co.water_mask(grid, plat.intersection(dbox), fp.excluded.intersection(dbox), speck_m2)
    sk = co.channel_skeleton(water, pad_px=int(round(pad_m / h)))
    G = co.skeleton_graph(sk, grid)
    x, y = grid.xy(G.graph['rr'], G.graph['cc'])
    r = co.nearest_distance(x, y, co.boundary_tree(islands))
    co.attach_half_widths(G, r)
    borders = co.border_nodes(G)
    n_spurs = co.prune_spurs(G, aspect=spur_aspect, min_len=spur_min_len, protect=borders)
    co.classify(G, co.border_nodes(G))
    rows = annotate_edges(G, window)
    return TestArea(window=tuple(window), grid=grid, water=water, land=land, excluded=excl,
                    in_window=grid.window_mask(*window), islands=islands, G=G, edges=rows,
                    spurs_removed=n_spurs,
                    params={'margin_m': margin, 'h_m': h, 'speck_m2': speck_m2, 'pad_m': pad_m,
                            'spur_aspect': spur_aspect, 'spur_min_len_m': spur_min_len})


def annotate_edges(G, window):
    """edge_table rows plus in_window (segment midpoint inside the window) and
    own_length_m (length beyond the receiving channel's bank)."""
    xmin, ymin, xmax, ymax = window
    grid = G.graph['grid']
    rr, cc = G.graph['rr'], G.graph['cc']
    rows = co.edge_table(G)
    for row in rows:
        path = G.edges[row['u'], row['v'], row['key']]['path']
        mid = path[len(path) // 2]
        mx, my = grid.xy(rr[mid], cc[mid])
        row['in_window'] = bool(xmin < mx < xmax and ymin < my < ymax)
        own, wts = own_pixels(G, row['u'], row['v'], row['key'])
        row['own_length_m'] = float(wts[own].sum())
    return rows


def own_pixels(G, u, v, k):
    """Path pixels that belong to the channel itself, with length weights.

    Pixels inside the junction disk of the downstream node (radius R) lie in
    the receiving channel and are excluded; for core edges both end disks are.
    Returns (boolean mask over the path oriented downstream->upstream, weights m).
    """
    d = G.edges[u, v, k]
    start = d['down'] if d.get('down') is not None else d['u0']
    path = co.oriented_path(G, u, v, k, start)
    s = co.cumulative_length(G, path)
    other = v if start == u else u
    own = s > G.nodes[start]['R']
    if d.get('cls') == 'core' and G.nodes[other]['kind'] == 'junction':
        own &= s < s[-1] - G.nodes[other]['R']
    if len(s) > 1:
        ds = np.diff(s)
        wts = np.r_[ds[0] / 2, (ds[:-1] + ds[1:]) / 2, ds[-1] / 2]
    else:
        wts = np.array([G.graph['h']])
    if not own.any():
        own = np.ones_like(own)
    return own, wts


def removal_by_order(area, removed, max_order=None):
    """Length-weighted fraction of each order (and of the core) inside `removed`.

    Only edges whose midpoint lies inside the window are counted.
    """
    G = area.G
    rr, cc = G.graph['rr'], G.graph['cc']
    tot, rem = {}, {}
    for row in area.edges:
        if not row['in_window']:
            continue
        if row['cls'] == 'tree' and row['order'] is not None:
            key = int(row['order'])
        elif row['cls'] == 'core':
            key = 'core'
        else:
            continue
        d = G.edges[row['u'], row['v'], row['key']]
        start = d['down'] if d.get('down') is not None else d['u0']
        path = co.oriented_path(G, row['u'], row['v'], row['key'], start)
        own, wts = own_pixels(G, row['u'], row['v'], row['key'])
        hit = removed[rr[path], cc[path]]
        tot[key] = tot.get(key, 0.0) + float(wts[own].sum())
        rem[key] = rem.get(key, 0.0) + float(wts[own & hit].sum())
    return {key: (rem[key] / tot[key] if tot[key] else float('nan')) for key in tot}, tot


def _retained_and_labels(G, shape, removed_keys):
    rr, cc = G.graph['rr'], G.graph['cc']
    lab = np.full(shape, -1, dtype=np.int32)
    keep = np.zeros(shape, dtype=bool)
    r_img = np.zeros(shape, dtype=np.float32)
    r_pix = G.graph['r_pix']
    for i, (u, v, k, d) in enumerate(G.edges(keys=True, data=True)):
        p = d['path']
        lab[rr[p], cc[p]] = i
        r_img[rr[p], cc[p]] = r_pix[p]
        if (u, v, k) not in removed_keys:
            keep[rr[p], cc[p]] = True
    return lab, keep, r_img


def order_pruned(area, k, owner=None):
    """Water removed when every tree edge of Strahler order <= k is filled.

    A water cell is removed when its nearest centerline pixel belongs to a
    removed edge and it is not inside the maximal disk (radius r) of the
    nearest retained centerline pixel, so the receiving channel keeps its
    full width at each junction. Detached pieces are always removed.
    """
    G = area.G
    h = G.graph['h']
    removed_keys = set()
    for u, v, kk, d in G.edges(keys=True, data=True):
        if d.get('cls') == 'detached':
            removed_keys.add((u, v, kk))
        elif d.get('cls') in ('tree', 'edge_cut', 'reticulated') and d.get('order') is not None \
                and d['order'] <= k:
            removed_keys.add((u, v, kk))
    lab, keep, r_img = _retained_and_labels(G, area.water.shape, removed_keys)
    keys = list(G.edges(keys=True))
    removed_idx = np.array([i for i, e in enumerate(keys) if e in removed_keys], dtype=np.int64)
    if owner is None:
        owner = edge_owner(area, lab)
    owner_removed = np.isin(owner, removed_idx)
    dret, ind = ndimage.distance_transform_edt(~keep, return_indices=True)
    covered = dret * h < r_img[ind[0], ind[1]] + h / 2.0
    del ind
    return area.water & owner_removed & ~covered


def edge_owner(area, lab=None):
    """Index of the edge owning the nearest centerline pixel, for every cell."""
    if lab is None:
        lab, _, _ = _retained_and_labels(area.G, area.water.shape, set())
    _, ind = ndimage.distance_transform_edt(lab < 0, return_indices=True)
    return lab[ind[0], ind[1]]


def width_pruned_masks(area, fp_local, widths, fill_factor=3.0):
    """Rasterized removal mask (water that becomes platform) for each w."""
    dbox = box(*area.grid.bounds)
    out, info = {}, {}
    for w in widths:
        pn = wp.width_prune(fp_local, w, fill_factor=fill_factor)
        land_w = co.rasterize(pn.platform.intersection(dbox), area.grid)
        out[w] = area.water & land_w
        info[w] = {'trapped_filled': len(pn.trapped_filled), 'trapped_kept': len(pn.trapped_kept),
                   'trapped_kept_width_m': pn.trapped_kept_width_m}
    return out, info


def local_footprint(fp, area, extra=150.0):
    """Footprint restricted to islands near the test domain (faster closing)."""
    dbox = box(*area.grid.bounds).buffer(extra)
    parts = [p for p in wp.polygon_parts(fp.platform) if p.intersects(dbox)]
    return wp.clean_footprint(shapely.union_all(parts), sliver_area=0.0)


def scenario_metrics(area, removed, lam=3.0, q_star=0.10, connectivity=8):
    """Stage 02 closure on the window for one removal mask.

    Sources: every retained water cell in the domain (margin included).
    Platform: window cells that are not retained water and not excluded.
    Distance: Euclidean distance from the cell centre to the nearest source
    cell centre minus h/2 (approximate distance to the bank).
    """
    sc = stage02_closure()
    h = area.grid.h
    water_kept = area.water & ~removed
    valid = area.in_window & ~water_kept & ~area.excluded
    dist = ndimage.distance_transform_edt(~water_kept) * h - h / 2.0
    row, q, low, labels = sc.low_supply_metrics(dist, valid, h, lam, q_star, connectivity)
    row['window_area_m2'] = float(area.in_window.sum() * h * h)
    largest = np.zeros_like(low)
    if labels.max() > 0:
        sizes = np.bincount(labels.ravel())
        sizes[0] = 0
        largest = labels == sizes.argmax()
    return row, {'valid': valid, 'low': low, 'largest': largest}


def retained_centerline_km(area, removed):
    """Centerline length (own pixels) in the window not inside `removed`, km."""
    G = area.G
    rr, cc = G.graph['rr'], G.graph['cc']
    total = 0.0
    for row in area.edges:
        if not row['in_window'] or row['cls'] in ('detached',):
            continue
        d = G.edges[row['u'], row['v'], row['key']]
        start = d['down'] if d.get('down') is not None else d['u0']
        path = co.oriented_path(G, row['u'], row['v'], row['key'], start)
        own, wts = own_pixels(G, row['u'], row['v'], row['key'])
        keep = ~removed[rr[path], cc[path]]
        total += float(wts[own & keep].sum())
    return total / 1e3


def best_threshold(curves, remove_orders, keep_orders):
    """w maximizing balanced accuracy: mean of (removed share of remove_orders,
    kept share of keep_orders), length-weighted within each group."""
    best = None
    for w, (frac, tot) in sorted(curves.items()):
        rem_len = sum(frac[o] * tot[o] for o in remove_orders if o in tot)
        rem_tot = sum(tot[o] for o in remove_orders if o in tot)
        keep_len = sum((1 - frac[o]) * tot[o] for o in keep_orders if o in tot)
        keep_tot = sum(tot[o] for o in keep_orders if o in tot)
        if not rem_tot or not keep_tot:
            continue
        score = 0.5 * (rem_len / rem_tot + keep_len / keep_tot)
        if best is None or score > best[1]:
            best = (w, score, rem_len / rem_tot, keep_len / keep_tot)
    return best


def order_shift_without_small(area, min_width):
    """Recompute Strahler order as if creeks narrower than min_width were unmapped.

    Dead-end tree edges with median width < min_width are removed repeatedly
    (a parent whose children are all gone becomes a dead end and is tested in
    turn). Orders of the remaining tree edges inside the window are compared
    with the original ones. Returns a dict of length-weighted summaries.
    """
    G2 = area.G.copy()
    width = {(r['u'], r['v'], r['key']): r['width_median_m'] for r in area.edges}
    removed_len = 0.0
    changed = True
    while changed:
        changed = False
        for u, v, k, d in list(G2.edges(keys=True, data=True)):
            if d.get('cls') != 'tree' or d.get('down') is None:
                continue
            up = v if d['down'] == u else u
            if G2.degree(up) == 1 and width[(u, v, k)] < min_width:
                removed_len += d['length']
                G2.remove_edge(u, v, k)
                G2.remove_node(up)
                changed = True
    co.classify(G2, co.border_nodes(G2))
    tot = same = 0.0
    shift = []
    by_order = {}
    for r in area.edges:
        e = (r['u'], r['v'], r['key'])
        if not r['in_window'] or r['cls'] != 'tree' or r['order'] is None or not G2.has_edge(*e):
            continue
        o2 = G2.edges[e]['order']
        if o2 is None:
            continue
        L = r['own_length_m']
        tot += L
        same += L * (o2 == r['order'])
        shift.append((r['order'] - o2, L))
        b = by_order.setdefault(int(r['order']), [0.0, 0.0])
        b[0] += L
        b[1] += L * (o2 < r['order'])
    lowered = sum(L for s, L in shift if s > 0)
    return {'min_width_m': min_width, 'removed_tree_length_km': removed_len / 1e3,
            'remaining_tree_length_km': tot / 1e3,
            'share_order_unchanged': same / tot if tot else float('nan'),
            'share_order_lowered': lowered / tot if tot else float('nan'),
            'share_lowered_by_order': {o: (b[1] / b[0] if b[0] else float('nan')) for o, b in sorted(by_order.items())}}
