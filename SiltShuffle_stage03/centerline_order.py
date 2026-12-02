"""Stage 03, part 2: centerlines, widths and Strahler order of the mapped channels.

Pipeline on a test area (all raster steps on a regular grid of spacing h):

1. water = test domain minus mapped platform minus excluded holes;
   land specks smaller than `speck_m2` are filled so they do not create loops.
2. Centerline = skimage skeletonize() of the water mask. The mask is padded by
   edge replication before thinning, so channels that cross the domain edge
   run straight out of it instead of forking at the edge.
3. The skeleton becomes a graph: junctions (pixels with >= 3 neighbours,
   clustered), ends (1 neighbour) and the pixel chains between them. A diagonal
   step is not used when the same two pixels are also joined through an
   orthogonal neighbour (this removes 3-pixel triangles).
4. Half-width r at every centerline pixel is the exact distance from the pixel
   centre to the mapped platform boundary (vector, as in Stage 01).
5. Spurs: a dead-end edge is removed when it reaches less than
   max(aspect * its own width, min_len) beyond the bank of the channel it
   joins (bank = half-width R of the junction). Repeated until stable.
6. Loops vs trees. Every channel that goes around an island is part of a loop.
   Edges in loops (2-edge-connected to the domain edge, which counts as
   connected to the outside) form the "core"; Strahler order is not defined
   there. All other edges form trees rooted on the core: the blind-ended creek
   networks inside islands. Trees that themselves contain a loop are flagged
   "reticulated" and excluded from order statistics, as in Novakowski et al.
   (2004). Pieces not attached to anything are "detached".
7. Strahler order on each tree: leaves are 1; where the two highest incoming
   orders are equal the order increases by one.
"""
from __future__ import annotations

from collections import Counter
from dataclasses import dataclass
import math

import numpy as np
import networkx as nx
import shapely
from scipy import ndimage, sparse
from scipy.sparse import csgraph
from skimage.morphology import skeletonize

SQRT2 = math.sqrt(2.0)
OUT = -1


# --------------------------------------------------------------------------- grid
@dataclass
class Grid:
    left: float
    top: float
    h: float
    nrows: int
    ncols: int

    @classmethod
    def from_bounds(cls, xmin, ymin, xmax, ymax, h):
        left = math.floor(xmin / h) * h
        right = math.ceil(xmax / h) * h
        bottom = math.floor(ymin / h) * h
        top = math.ceil(ymax / h) * h
        return cls(left, top, float(h), int(round((top - bottom) / h)), int(round((right - left) / h)))

    @property
    def shape(self):
        return (self.nrows, self.ncols)

    @property
    def bounds(self):
        return (self.left, self.top - self.nrows * self.h, self.left + self.ncols * self.h, self.top)

    @property
    def transform(self):
        from rasterio.transform import from_origin
        return from_origin(self.left, self.top, self.h, self.h)

    @property
    def extent(self):
        """matplotlib imshow extent."""
        b = self.bounds
        return (b[0], b[2], b[1], b[3])

    def xy(self, r, c):
        return (self.left + (np.asarray(c, dtype=np.float64) + 0.5) * self.h,
                self.top - (np.asarray(r, dtype=np.float64) + 0.5) * self.h)

    def window_mask(self, xmin, ymin, xmax, ymax):
        x, y = self.xy(np.arange(self.nrows)[:, None], np.arange(self.ncols)[None, :])
        return (x > xmin) & (x < xmax) & (y > ymin) & (y < ymax)


def rasterize(geom, grid):
    """Cells whose centre lies inside geom."""
    from rasterio import features
    if geom is None or geom.is_empty:
        return np.zeros(grid.shape, dtype=bool)
    return features.rasterize([(geom, 1)], out_shape=grid.shape, transform=grid.transform,
                              fill=0, dtype='uint8', all_touched=False).astype(bool)


# --------------------------------------------------------------------------- distances
def boundary_tree(polygons):
    """STRtree over every straight boundary segment of the given polygons."""
    pieces = []
    for p in polygons:
        for ring in [p.exterior, *p.interiors]:
            xy = np.asarray(ring.coords, dtype=np.float64)[:, :2]
            seg = np.stack([xy[:-1], xy[1:]], axis=1)
            seg = seg[np.any(seg[:, 0] != seg[:, 1], axis=1)]
            if len(seg):
                pieces.append(seg)
    segs = shapely.linestrings(np.concatenate(pieces, axis=0))
    return shapely.STRtree(segs)


def nearest_distance(x, y, tree):
    pts = shapely.points(np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64))
    idx, dist = tree.query_nearest(pts, all_matches=False, return_distance=True)
    out = np.full(len(pts), np.nan)
    out[idx[0]] = dist
    return out


# --------------------------------------------------------------------------- skeleton
def fill_small_land(water, max_cells):
    """Turn land specks of at most max_cells cells (not touching the edge) into water."""
    land = ~water
    lab, n = ndimage.label(land)
    if n == 0 or max_cells <= 0:
        return water.copy()
    sizes = np.bincount(lab.ravel())
    small = sizes <= max_cells
    small[0] = False
    edge = np.unique(np.concatenate([lab[0], lab[-1], lab[:, 0], lab[:, -1]]))
    small[edge] = False
    return water | small[lab]


def water_mask(domain_grid, platform, excluded=None, speck_m2=25.0):
    """Water = domain minus platform minus excluded; small land specks filled."""
    land = rasterize(platform, domain_grid)
    excl = rasterize(excluded, domain_grid) if excluded is not None else np.zeros_like(land)
    water = ~land & ~excl
    if speck_m2 > 0:
        water = fill_small_land(water, int(speck_m2 / domain_grid.h ** 2)) & ~excl
    return water, land, excl


def channel_skeleton(water, pad_px):
    if pad_px <= 0:
        return skeletonize(water)
    padded = np.pad(water, pad_px, mode='edge')
    return skeletonize(padded)[pad_px:-pad_px, pad_px:-pad_px]


def _pixel_adjacency(sk):
    """Symmetric CSR adjacency of skeleton pixels with step lengths (cells)."""
    H, W = sk.shape
    rr, cc = np.nonzero(sk)
    ids = np.full(sk.shape, -1, dtype=np.int64)
    ids[rr, cc] = np.arange(rr.size)
    pad = np.pad(sk, 1)

    def at(dr, dc):
        return pad[1 + dr:1 + dr + H, 1 + dc:1 + dc + W]

    a_list, b_list, w_list = [], [], []
    for dr, dc, extra in [(0, 1, None), (1, 0, None),
                          (1, 1, ((0, 1), (1, 0))), (1, -1, ((0, -1), (1, 0)))]:
        m = sk & at(dr, dc)
        if extra is not None:
            for er, ec in extra:
                m &= ~at(er, ec)
        r, c = np.nonzero(m)
        a_list.append(ids[r, c])
        b_list.append(ids[r + dr, c + dc])
        w_list.append(np.full(r.size, 1.0 if extra is None else SQRT2))
    a = np.concatenate(a_list)
    b = np.concatenate(b_list)
    w = np.concatenate(w_list)
    n = rr.size
    A = sparse.coo_matrix((np.concatenate([w, w]), (np.concatenate([a, b]), np.concatenate([b, a]))),
                          shape=(n, n)).tocsr()
    return A, rr, cc


def skeleton_graph(sk, grid):
    """Graph of a skeleton. Nodes: junction clusters, ends, loop anchors.

    Edge attribute 'path' holds skeleton pixel ids ordered from node 'u0' to the
    other end; 'length' is the along-path length in metres.
    """
    A, rr, cc = _pixel_adjacency(sk)
    n = rr.size
    deg = np.diff(A.indptr)
    indptr, indices, data = A.indptr, A.indices, A.data
    node_of = np.full(n, -1, dtype=np.int64)

    junction = np.flatnonzero(deg >= 3)
    if junction.size:
        J = A[junction][:, junction]
        nj, jlab = csgraph.connected_components(J, directed=False)
        node_of[junction] = jlab
    else:
        nj = 0
    ends = np.flatnonzero(deg == 1)
    node_of[ends] = nj + np.arange(ends.size)
    n_nodes = nj + ends.size

    node_pix = [[] for _ in range(n_nodes)]
    for p in np.flatnonzero(node_of >= 0):
        node_pix[node_of[p]].append(p)
    kinds = ['junction'] * nj + ['end'] * ends.size

    def step(p, q):
        for k in range(indptr[p], indptr[p + 1]):
            if indices[k] == q:
                return data[k]
        return math.hypot(rr[p] - rr[q], cc[p] - cc[q])

    edges = []   # (u, v, path list)
    chain = deg == 2
    chain_ids = np.flatnonzero(chain)
    if chain_ids.size:
        C = A[chain_ids][:, chain_ids]
        nc, clab = csgraph.connected_components(C, directed=False)
        cdeg = np.diff(C.indptr)
        order = np.argsort(clab, kind='stable')
        bounds = np.searchsorted(clab[order], np.arange(nc + 1))
        for k in range(nc):
            local = order[bounds[k]:bounds[k + 1]]
            members = chain_ids[local]
            end_local = local[cdeg[local] < 2]
            if end_local.size == 0:
                # closed loop without junctions: anchor a node on it
                start = members[0]
                path = [start]
                prev, cur = -1, start
                while True:
                    nxt = [q for q in indices[indptr[cur]:indptr[cur + 1]] if chain[q] and q != prev]
                    if not nxt or nxt[0] == start:
                        break
                    prev, cur = cur, nxt[0]
                    path.append(cur)
                path.append(start)
                node_id = n_nodes
                n_nodes += 1
                node_pix.append([start])
                kinds.append('loop')
                edges.append((node_id, node_id, path))
                continue
            start = chain_ids[end_local[0]]
            path = [start]
            prev, cur = -1, start
            while True:
                nxt = [q for q in indices[indptr[cur]:indptr[cur + 1]] if chain[q] and q != prev]
                if not nxt:
                    break
                prev, cur = cur, nxt[0]
                path.append(cur)
            first_nodes = [q for q in indices[indptr[path[0]]:indptr[path[0] + 1]] if not chain[q]]
            last_nodes = [q for q in indices[indptr[path[-1]]:indptr[path[-1] + 1]] if not chain[q]]
            if len(path) == 1:
                if len(first_nodes) < 2:
                    continue  # should not occur for a degree-2 pixel
                pu, pv = first_nodes[0], first_nodes[1]
            else:
                if not first_nodes or not last_nodes:
                    continue
                pu, pv = first_nodes[0], last_nodes[0]
            edges.append((node_of[pu], node_of[pv], [pu] + path + [pv]))

    # direct node-to-node steps (e.g. a one-pixel spur next to a junction)
    is_node = node_of >= 0
    for p in np.flatnonzero(is_node):
        for k in range(indptr[p], indptr[p + 1]):
            q = indices[k]
            if q > p and is_node[q] and node_of[q] != node_of[p]:
                edges.append((node_of[p], node_of[q], [p, q]))

    G = nx.MultiGraph()
    for i in range(n_nodes):
        pix = np.asarray(node_pix[i], dtype=np.int64)
        if pix.size == 0:
            continue
        G.add_node(i, pix=pix, kind=kinds[i], r=float(rr[pix].mean()), c=float(cc[pix].mean()))
    for k, (u, v, path) in enumerate(edges):
        path = np.asarray(path, dtype=np.int64)
        length = sum(step(path[i], path[i + 1]) for i in range(len(path) - 1)) * grid.h
        G.add_edge(int(u), int(v), key=k, path=path, u0=int(u), length=float(length))
    # drop isolated nodes (no edges)
    G.remove_nodes_from([x for x in list(G.nodes) if G.degree(x) == 0])
    G.graph.update(rr=rr, cc=cc, h=grid.h, grid=grid, next_key=len(edges))
    return G


def oriented_path(G, u, v, k, start):
    d = G.edges[u, v, k]
    return d['path'] if d['u0'] == start else d['path'][::-1]


def cumulative_length(G, path):
    rr, cc, h = G.graph['rr'], G.graph['cc'], G.graph['h']
    if len(path) < 2:
        return np.zeros(len(path))
    dr = np.diff(rr[path].astype(np.float64))
    dc = np.diff(cc[path].astype(np.float64))
    return np.concatenate([[0.0], np.cumsum(np.hypot(dr, dc))]) * h


def attach_half_widths(G, r_pix):
    """Store per-pixel half-width (m) and node radius R (max over node pixels)."""
    G.graph['r_pix'] = r_pix
    for n, d in G.nodes(data=True):
        d['R'] = float(r_pix[d['pix']].max())


def merge_degree_two(G, protect=()):
    """Join the two edges at every node of degree 2 into one edge."""
    protect = set(protect)
    changed = True
    while changed:
        changed = False
        for n in list(G.nodes):
            if n in protect or n not in G or G.degree(n) != 2:
                continue
            inc = list(G.edges(n, keys=True))
            if len(inc) != 2:
                continue  # a self-loop gives degree 2 with one edge
            (a0, a1, ka), (b0, b1, kb) = inc
            a = a1 if a0 == n else a0
            b = b1 if b0 == n else b0
            if a == n or b == n:
                continue
            pa = oriented_path(G, a, n, ka, a)
            pb = oriented_path(G, n, b, kb, n)
            la, lb = G.edges[a, n, ka]['length'], G.edges[n, b, kb]['length']
            rr, cc, h = G.graph['rr'], G.graph['cc'], G.graph['h']
            gap = math.hypot(rr[pa[-1]] - rr[pb[0]], cc[pa[-1]] - cc[pb[0]]) * h
            path = np.concatenate([pa, pb[1:] if pa[-1] == pb[0] else pb])
            G.remove_node(n)
            key = G.graph['next_key']
            G.graph['next_key'] += 1
            G.add_edge(a, b, key=key, path=path, u0=a, length=la + lb + gap)
            changed = True


def prune_spurs(G, aspect=1.0, min_len=2.0, protect=()):
    """Remove dead-end edges that barely reach beyond the bank of their parent."""
    protect = set(protect)
    r_pix = G.graph['r_pix']
    removed_total = 0
    while True:
        removed = 0
        for u, v, k in list(G.edges(keys=True)):
            if not G.has_edge(u, v, k) or u == v:
                continue
            du, dv = G.degree(u), G.degree(v)
            if du == 1 and dv >= 3:
                tip, j = u, v
            elif dv == 1 and du >= 3:
                tip, j = v, u
            else:
                continue
            if tip in protect:
                continue
            path = oriented_path(G, j, tip, k, j)
            s = cumulative_length(G, path)
            R = G.nodes[j]['R']
            beyond = s[-1] - R
            rr = r_pix[path][s > R]
            rc = float(np.median(rr)) if rr.size else float(r_pix[path[-1]])
            if beyond < max(aspect * 2.0 * rc, min_len):
                G.remove_edge(u, v, k)
                G.remove_node(tip)
                removed += 1
        merge_degree_two(G, protect)
        removed_total += removed
        if removed == 0:
            return removed_total


def border_nodes(G, margin_px=1):
    grid = G.graph['grid']
    rr, cc = G.graph['rr'], G.graph['cc']
    out = []
    for n, d in G.nodes(data=True):
        p = d['pix']
        if np.any((rr[p] < margin_px) | (cc[p] < margin_px) |
                  (rr[p] >= grid.nrows - margin_px) | (cc[p] >= grid.ncols - margin_px)):
            out.append(n)
    return out


# --------------------------------------------------------------------------- classification
def classify(G, borders):
    """Label edges and assign Strahler order to every tree.

    Edge attribute 'cls':
      core        in a loop (2-edge-connected to the domain edge / outside)
      tree        blind-ended creek network rooted on the core
      reticulated tree component that contains a loop (no order statistics)
      edge_cut    tree reaching the domain edge but not attached to the core
                  (truncated by the domain; excluded from statistics)
      detached    piece attached to nothing
    Also sets order, down (node towards the root), tree_id, is_root_edge.
    Returns one summary dict per non-core component.
    """
    borders = set(borders)
    H = nx.Graph()
    H.add_nodes_from(G.nodes)
    mult = Counter()
    for u, v, k in G.edges(keys=True):
        if u != v:
            key = (u, v) if u < v else (v, u)
            mult[key] += 1
            H.add_edge(u, v)
    for b in borders:
        H.add_edge(b, OUT)
    true_bridges = set()
    if H.number_of_edges():
        for a, b in nx.bridges(H):
            key = (a, b) if a < b else (b, a)
            if OUT in key or mult.get(key, 0) <= 1:
                true_bridges.add(key)
    H2 = H.copy()
    H2.remove_edges_from(true_bridges)
    core = (set(nx.node_connected_component(H2, OUT)) - {OUT}) if OUT in H2 else set()
    G.graph['core_nodes'] = core
    for u, v, k, d in G.edges(keys=True, data=True):
        d.update(cls=None, order=None, down=None, tree_id=None, is_root_edge=False)
        if u in core and v in core:
            d['cls'] = 'core'
    rest = G.subgraph([n for n in G.nodes if n not in core])
    summary = []
    for tid, comp in enumerate(nx.connected_components(rest)):
        comp = set(comp)
        roots = sorted({(min(u, v), max(u, v), k) for n in comp for u, v, k in G.edges(n, keys=True)
                        if (u in core) != (v in core)})
        internal = sorted({(min(u, v), max(u, v), k) for n in comp for u, v, k in G.edges(n, keys=True)
                           if u in comp and v in comp})
        cut = comp & borders
        if roots:
            cls = 'tree' if (len(roots) == 1 and len(internal) == len(comp) - 1 and not cut) else 'reticulated'
        elif cut:
            cls = 'edge_cut'
        else:
            cls = 'detached'
        for e in internal + roots:
            G.edges[e]['cls'] = cls
            G.edges[e]['tree_id'] = tid
        if roots:
            G.edges[roots[0]]['is_root_edge'] = True
            ru, rv, rk = roots[0]
            root = ru if ru in core else rv
            _strahler(G, comp, root, roots[0])
        elif cut:
            _strahler(G, comp, None, None, first=min(cut))
        summary.append({'tree_id': tid, 'cls': cls, 'n_nodes': len(comp), 'n_edges': len(internal) + len(roots),
                        'length_m': float(sum(G.edges[e]['length'] for e in internal + roots))})
    return summary


def _strahler(G, comp, root, root_edge, first=None):
    """Strahler order on the shortest-path spanning tree hanging from `root`.

    For a true tree the spanning tree is the tree itself. In a reticulated
    component the edges left out of the spanning tree get no order. When
    root_edge is None the tree is rooted at node `first` (an edge-cut tree).
    """
    import heapq
    if root_edge is not None:
        ru, rv, rk = root_edge
        first = rv if ru == root else ru
        dist = {first: G.edges[root_edge]['length']}
        parent_edge = {first: (ru, rv, rk, root)}
    else:
        dist = {first: 0.0}
        parent_edge = {}
    heap = [(dist[first], first)]
    while heap:
        d0, n = heapq.heappop(heap)
        if d0 > dist[n]:
            continue
        for a, b, k, data in G.edges(n, keys=True, data=True):
            m = b if a == n else a
            if m == n or m not in comp:
                continue
            nd = d0 + data['length']
            if nd < dist.get(m, math.inf):
                dist[m] = nd
                parent_edge[m] = (a, b, k, n)
                heapq.heappush(heap, (nd, m))
    children = {}
    for m, (a, b, k, n) in parent_edge.items():
        children.setdefault(n, []).append(m)
        G.edges[a, b, k]['down'] = n
    order_of_node = {}
    stack = [(first, False)]
    while stack:
        n, done = stack.pop()
        if done:
            ch = [order_of_node[m] for m in children.get(n, [])]
            if not ch:
                order_of_node[n] = 1
            else:
                mx = max(ch)
                order_of_node[n] = mx + 1 if ch.count(mx) >= 2 else mx
        else:
            stack.append((n, True))
            for m in children.get(n, []):
                stack.append((m, False))
    for m, (a, b, k, n) in parent_edge.items():
        G.edges[a, b, k]['order'] = order_of_node[m]


# --------------------------------------------------------------------------- per-edge metrics
def edge_table(G):
    """One row per edge: class, order, length, median width, mouth width.

    Width = 2 r + h/2. A raster centerline pixel sits on average h/4 off the
    true axis, so 2r underestimates width by h/2 on average (measured on
    synthetic straight channels of 1-12 m at many angles: -0.255 m at
    h = 0.5 m). The residual error is about +/- h/2.
    Median width ignores the parts of the edge inside the junction disks at
    either end (radius R). Mouth width is the median over the first 10 m
    beyond the downstream junction disk.
    """
    r_pix = G.graph['r_pix']
    rows = []
    for u, v, k, d in G.edges(keys=True, data=True):
        down = d.get('down')
        start = down if down is not None else d['u0']
        path = oriented_path(G, u, v, k, start)
        s = cumulative_length(G, path)
        Ru = G.nodes[start]['R']
        other = v if start == u else u
        Rv = G.nodes[other]['R'] if G.nodes[other]['kind'] == 'junction' else 0.0
        inner = (s > Ru) & (s < s[-1] - Rv)
        r_in = r_pix[path][inner] if inner.any() else r_pix[path]
        mouth = (s > Ru + 1.0) & (s <= Ru + 11.0)
        r_m = r_pix[path][mouth] if mouth.any() else r_in
        bias = G.graph['h'] / 2.0
        rows.append({'u': u, 'v': v, 'key': k, 'cls': d.get('cls'), 'order': d.get('order'),
                     'tree_id': d.get('tree_id'), 'is_root_edge': d.get('is_root_edge', False),
                     'length_m': d['length'], 'width_median_m': 2.0 * float(np.median(r_in)) + bias,
                     'width_min_m': 2.0 * float(np.min(r_in)) + bias, 'width_max_m': 2.0 * float(np.max(r_in)) + bias,
                     'mouth_width_m': 2.0 * float(np.median(r_m)) + bias,
                     'leaf': G.nodes[other]['kind'] == 'end' if down is not None else False})
    return rows


def streams(G):
    """Strahler streams: maximal downstream chains of equal-order tree edges."""
    parent = {}
    for u, v, k, d in G.edges(keys=True, data=True):
        if d.get('cls') == 'tree' and d.get('order') is not None and d.get('down') is not None:
            up = v if d['down'] == u else u
            parent[up] = (u, v, k)
    streams_out = []
    seen = set()
    by_down = {}
    for u, v, k, d in G.edges(keys=True, data=True):
        if d.get('cls') == 'tree' and d.get('order') is not None:
            by_down.setdefault(d['down'], []).append((u, v, k))
    for u, v, k, d in G.edges(keys=True, data=True):
        if d.get('cls') != 'tree' or d.get('order') is None:
            continue
        # a stream ends at this edge if the edge below has a different order or is not a tree edge
        below = parent.get(d['down'])
        if below is not None and G.edges[below]['order'] == d['order']:
            continue
        chain = [(u, v, k)]
        o = d['order']
        cur = (u, v, k)
        while True:
            cd = G.edges[cur]
            up = cur[1] if cd['down'] == cur[0] else cur[0]
            ups = [e for e in by_down.get(up, []) if G.edges[e]['order'] == o]
            if not ups:
                break
            cur = ups[0]
            chain.append(cur)
        key = tuple(sorted(chain))
        if key in seen:
            continue
        seen.add(key)
        streams_out.append({'order': o, 'edges': chain,
                            'length_m': float(sum(G.edges[e]['length'] for e in chain)),
                            'mouth_edge': (u, v, k)})
    return streams_out


def edge_pixel_labels(G, shape, include=None):
    """Raster of edge index (0..n-1) at centerline pixels, -1 elsewhere."""
    rr, cc = G.graph['rr'], G.graph['cc']
    lab = np.full(shape, -1, dtype=np.int64)
    keys = []
    for i, (u, v, k, d) in enumerate(G.edges(keys=True, data=True)):
        keys.append((u, v, k))
        if include is not None and not include(d):
            continue
        p = d['path']
        lab[rr[p], cc[p]] = i
    return lab, keys


def lines_for_export(G):
    grid = G.graph['grid']
    rr, cc = G.graph['rr'], G.graph['cc']
    for u, v, k, d in G.edges(keys=True, data=True):
        p = d['path']
        x, y = grid.xy(rr[p], cc[p])
        if len(p) == 1:
            x, y = np.r_[x, x], np.r_[y, y]
        yield (u, v, k), shapely.linestrings(np.c_[x, y])
