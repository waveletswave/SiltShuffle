"""Flow paths for the AGU 2026 poster: the flow-path length l in place of the straight-line distance d.

    cd ~/Desktop/NEXRAD/SiltShuffle
    python SiltShuffle_poster/flow_path_test.py --png    # about 10 minutes; results/poster_agu2026/flow_path/

First layer only (handoff of 3 December 2026): C = exp(-Lambda l / L) with the poster's L (each location's own
L = A/P_w, and the single L of the marsh) and Lambda; only d is replaced by l.

Field. -lap(u) = 1 on the platform (original and filled cells, so removed narrow creeks are platform, as in
Stage 05) of every island of the analysis domain; u = 0 on the supply banks of the 3 m network (the pieces that
give d); du/dn = 0 on every other edge (banks that are not supply, upland, road and bridge, cuts of the analysis
domain). This is the equal-stage simplification (Rinaldo et al., 1999; Marani et al., 2003). Cell-centred finite
volumes, one island at a time: a platform face is a supply face, with u = 0 on it, when the bank piece nearest to
its midpoint is a supply-bank piece within half a cell of the bank line (half a cell plus half of STEP_M from the
piece's midpoint); every other face carries no flux.

Paths. From the centre of every platform cell, along -grad(u) (central differences at the cell centres,
bilinear between them) in midpoint steps of half a cell, until a supply bank lies within half a cell (a
supply-bank piece midpoint within half a cell plus half of STEP_M); l = traced length + the straight piece to that
nearest supply-bank point. A path cannot cross a no-flux face: a step that would leave the island there slides
along the face. A path that makes no progress (stuck) or runs longer than 4 km has not reached a supply bank.

Grids. 2 m (every second cell of the record run's 1 m grid) on every island of the marsh, from every platform cell
(the statistics count the original cells, as figs 3 and 4 do); 1 m on the islands that hold Locations 1 and 2, from
their original cells, as the check. The figures use the 2 m run; figs 3 and 4 give each 1 m cell the l of the 2 m
cell of its 2 x 2 block, so that they count the same 1 m cells as figs 3 and 4 with d.

Checks (the figures are drawn only if all three hold):
  1. parallel channels (two straight supply banks 200 m apart, no-flux ends; at 0 and 30 degrees to the grid,
     at 2 m and 1 m): |l/d - 1| <= 1 % for at least 99 % of the cells at least 5 m from a bank (Song, 3 December).
     Within a few metres of a bank, l and d differ by a few centimetres because the bank is a row of points 0.25 m
     apart, which is more than 1 % of d there; the share over all cells is reported as well;
  2. l >= d for at least 99 % of the cells of Locations 1 and 2 on both grids (a path that does not reach a supply
     bank counts against it; every path that reaches one has l >= d by the triangle inequality); the share over the
     whole marsh is reported;
  3. C75/C25 (own L and single L, Locations 1 and 2) changes by less than 10 % from 2 m to 1 m.

Figures, in make_poster_figures' style and colours (figs 3 and 4 drawn by its own functions):
  fig2_method_d_and_l                  fig2 with both distances: the zoom window adds the contours of u and, for a cell
                                       40 to 60 m from a supply bank whose l/d is nearest the 90th percentile of
                                       Location 1, the flow path beside the straight line; panel c and the numbers add l
  fig3_concentration_maps_flow_path    fig3 with l: the whole marsh with the single L; Locations 1 and 2 with their own L
  fig4_locations_flow_path             fig4 with d, and in b and c the width that l adds to the C25 to C75 band of each
                                       location's own L, in green (needs draft_digitized/, like fig4)
  fig6_flow_paths                      l/d over Locations 1 and 2, with the paths from cells 100 m apart
  fig7_delta_C                         Delta C = C(l) - C(d) in the layout of fig3

Read only: the inputs of make_poster_figures.py (record run, geometry, boundaries, Stage 03 to 07 code,
remote_sensing_boxes.geojson, draft_digitized/). Writes, in --out: flow_path_stats.csv, flow_path_checks.json,
l_2m.tif (l of every original platform cell, 2 m), l_over_d_2m.tif (Locations 1 and 2) and the figures.
"""
from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from contextlib import contextmanager
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parent
sys.path.insert(0, str(HERE))
import make_poster_figures as mpf  # noqa: E402  inputs, boxes, statistics, style and figures of the poster

OUT = ROOT / 'results' / 'poster_agu2026' / 'flow_path'
NAMES = {'One': '1', 'Two': '2', 'Three': '3'}
CHECK_LOCS = ('One', 'Two')
PARALLEL_SPACING_M, PARALLEL_LENGTH_M, PARALLEL_ANGLES = 200.0, 400.0, (0.0, 30.0)
TOL_PARALLEL, SHARE_PASS, TOL_GRID = 0.01, 0.99, 0.10
NEAR_BANK_M = 5.0          # check 1 counts the cells at least this far from a supply bank (see the module notes)
LAMBDA_PARALLEL = 2.1291428571428574        # Lambda at w_s = 1e-4 m/s (record run), for C in the parallel case
SAMPLE_M = 100.0           # fig6 draws the paths from the cells on a lattice this far apart
STUCK_STEPS = 16           # a path that has moved less than half a cell in this many steps is stuck
MAX_PATH_M = 4000.0
# colours: l/d on the purple arm of PRGn and the flow paths in its dark green, clear of the red and orange of the
# locations, the viridis of C and the Blues of d (the contours of u in fig2 are white on the platform)
LD_PRGN = (0.44, 0.35, 0.26, 0.18, 0.10, 0.02)
PATH_COLOR = '#1b7837'
# Delta C = C(l) - C(d) (fig7) in six classes on the green arm of PRGn, dark for the largest decrease
DC_EDGES = [-1.0, -0.1, -0.05, -0.02, -0.01, -0.005, 1e-9]
DC_PRGN = (0.99, 0.90, 0.81, 0.73, 0.66, 0.59)
DC_LABELS = ['$-$0.1', '$-$0.05', '$-$0.02', '$-$0.01', '$-$0.005', '0']
T0 = time.time()


def log(msg):
    print(f'[{time.time() - T0:6.0f} s] {msg}', flush=True)


# ---------------------------------------------------------------- inputs

def load_state(summary):
    """make_poster_figures.load_state, plus the island of every 1 m cell and the bank pieces near the domain with
    their supply flags (facemid, facesrc), which classify the faces of the field."""
    sys.path[:0] = [str(ROOT / 'SiltShuffle_stage05'), str(ROOT / 'SiltShuffle_stage07')]
    os.chdir(ROOT)
    import shapely
    import bookkeeping as bk
    from bookkeeping import wp, H, STEP, STEP_M, MARGIN_M
    import transects as tr
    c = bk.load_common(str(mpf.GEOMETRY.relative_to(ROOT)), str(mpf.BOUNDARIES.relative_to(ROOT)))
    s = bk.prepare_width(c, mpf.W_M)
    rings = [p.exterior for p in wp.polygon_parts(c.fp.platform)]
    mid_all, tan_all, half_all = tr.bank_frames(rings, STEP_M)
    keep = shapely.contains_xy(c.domain.buffer(MARGIN_M), mid_all[:, 0], mid_all[:, 1])
    if not (np.array_equal(mid_all[keep], c.mid) and np.allclose(2 * half_all[keep], c.piece_m, rtol=0, atol=1e-12)):
        sys.exit('the bank pieces cut here are not those of Stage 05; nothing calculated.')
    src = np.asarray(s.src, bool)
    mid, tan, half = c.mid[src], tan_all[keep][src], half_all[keep][src]
    indom = np.asarray(c.in_dom[src], bool)
    frame = tr.Frame(c.T.c + 0.5 * H, c.T.f - 0.5 * H, STEP * H)
    valid = np.ascontiguousarray((s.orig | s.filled)[::STEP, ::STEP])
    orig1 = np.ascontiguousarray(s.orig[::STEP, ::STEP])
    unit1 = np.ascontiguousarray(s.unit[::STEP, ::STEP]).astype(np.int32)
    unit1[~valid] = 0
    facemid = c.mid
    del c, s
    idx, dist1 = tr.nearest_piece(valid, frame, mid)
    if len(mid) != summary['platform']['supply_bank_pieces'] or int(orig1.sum()) != summary['platform']['cells_1m']:
        sys.exit('the supply-bank pieces or the 1 m platform cells differ from the record run; nothing calculated.')
    return dict(tr=tr, frame=frame, valid=valid, orig1=orig1, unit1=unit1, idx=idx, dist1=dist1, mid=mid, tan=tan,
                half=half, piece=2 * half, indom=indom, allmid=mid_all, alltan=tan_all, allhalf=half_all,
                facemid=facemid, facesrc=src, step_m=STEP_M)


def load_boxes(names=tuple(NAMES)):
    """Locations of the draft's site map (WGS84 in the GeoJSON) in UTM 17N."""
    import shapely
    from pyproj import Transformer
    from shapely.geometry import shape
    to_utm = Transformer.from_crs('EPSG:4326', 'EPSG:32617', always_xy=True)
    out = {}
    for f in json.loads(mpf.BOXES.read_text())['features']:
        n = f['properties']['name']
        if n in names:
            out[n] = shapely.transform(shape(f['geometry']), lambda xy: np.column_stack(to_utm.transform(xy[:, 0], xy[:, 1])))
    if set(out) != set(names):
        sys.exit('locations missing in ' + str(mpf.BOXES))
    return out


# ---------------------------------------------------------------- field

def assemble(P, frame, tree_all, src_all, tol):
    """Matrix and right-hand side of -lap(u) = 1 (times g^2) on the cells P of one island (cell-centred finite
    volumes, 5-point stencil). Faces between P cells are links; every other face of a P cell is a supply face
    (u = 0 on the face) if the bank piece nearest to its midpoint is within tol and is a supply bank, else no flux."""
    from scipy import sparse
    g = frame.g
    ny, nx = P.shape
    ids = np.full(P.shape, -1, dtype=np.int64)
    rr, cc = np.nonzero(P)
    n = rr.size
    ids[rr, cc] = np.arange(n)
    diag = np.zeros(n)
    rows, cols = [], []
    links, supply = {}, {}
    for key, (dr, dc) in {'E': (0, 1), 'W': (0, -1), 'N': (-1, 0), 'S': (1, 0)}.items():
        r2, c2 = rr + dr, cc + dc
        inside = (r2 >= 0) & (r2 < ny) & (c2 >= 0) & (c2 < nx)
        nb = np.full(n, -1, dtype=np.int64)
        nb[inside] = ids[r2[inside], c2[inside]]
        lk = nb >= 0
        fx, fy = frame.xy(rr[~lk], cc[~lk])
        fx, fy = fx + 0.5 * dc * g, fy - 0.5 * dr * g
        dd, kk = tree_all.query(np.column_stack([fx, fy]), distance_upper_bound=tol)
        sup = np.zeros(n, bool)
        found = np.isfinite(dd)
        sup_b = np.zeros(found.size, bool)
        sup_b[found] = src_all[kk[found]]
        sup[np.flatnonzero(~lk)] = sup_b
        diag += lk + 2.0 * sup
        rows.append(np.flatnonzero(lk)); cols.append(nb[lk])
        links[key], supply[key] = lk, sup
    rows, cols = np.concatenate(rows), np.concatenate(cols)
    A = sparse.csr_matrix((np.r_[diag, -np.ones(rows.size)], (np.r_[np.arange(n), rows], np.r_[np.arange(n), cols])),
                          shape=(n, n))
    return A, np.full(n, g * g), (rr, cc), links, supply


def solve(A, b, supply):
    """u on every connected group of cells that has a supply face (NaN on groups without one)."""
    try:
        import pyamg
    except ImportError:
        sys.exit('flow_path_test.py needs pyamg as well: pip install "pyamg>=5.0,<6"')
    from scipy.sparse import csgraph
    n = A.shape[0]
    ncomp, lab = csgraph.connected_components(A, directed=False)
    has = np.zeros(ncomp, bool)
    anysup = np.zeros(n, bool)
    for v in supply.values():
        anysup |= v
    has[np.unique(lab[anysup])] = True
    ok = has[lab]
    u = np.full(n, np.nan)
    if ok.any():
        k = np.flatnonzero(ok)
        Ak = A[k][:, k].tocsr()
        ml = pyamg.smoothed_aggregation_solver(Ak, symmetry='symmetric', max_coarse=500)
        res = []
        u[k] = ml.solve(b[k], tol=1e-10, accel='cg', maxiter=500, residuals=res)
        rel = float(np.linalg.norm(b[k] - Ak @ u[k]) / np.linalg.norm(b[k]))
    else:
        rel, res = float('nan'), []
    return u, ok, dict(groups=int(ncomp), groups_without_supply=int((~has).sum()),
                       cells_without_supply=int((~ok).sum()), iterations=len(res), relative_residual=rel)


def gradient(u, cells, links, supply, shape, g):
    """grad(u) at the cell centres by central differences; across a supply face the ghost value is -u (u = 0 on the
    face), across a no-flux face it is u. Cells off the island take the gradient of the nearest island cell, so that
    the bilinear interpolation is defined up to the edges."""
    from scipy import ndimage
    rr, cc = cells
    ugrid = np.full(shape, np.nan)
    ugrid[rr, cc] = u

    def side(key, dr, dc):
        val = np.where(supply[key], -u, u)
        lk = links[key]
        val[lk] = ugrid[rr[lk] + dr, cc[lk] + dc]
        return val

    gx = (side('E', 0, 1) - side('W', 0, -1)) / (2 * g)
    gy = (side('N', -1, 0) - side('S', 1, 0)) / (2 * g)          # rows run southwards, y northwards
    on = np.zeros(shape, bool)
    on[rr, cc] = np.isfinite(u)
    GX, GY = np.zeros(shape), np.zeros(shape)
    GX[rr, cc], GY[rr, cc] = gx, gy
    _, (ir, ic) = ndimage.distance_transform_edt(~on, return_indices=True)
    return GX[ir, ic], GY[ir, ic], on


def bilinear(a, frame, x, y):
    ny, nx = a.shape
    fu = (x - frame.x0) / frame.g
    fv = (frame.y0 - y) / frame.g
    j0 = np.clip(np.floor(fu).astype(np.intp), 0, nx - 2)
    i0 = np.clip(np.floor(fv).astype(np.intp), 0, ny - 2)
    tu, tv = np.clip(fu - j0, 0, 1), np.clip(fv - i0, 0, 1)
    return ((1 - tu) * (1 - tv) * a[i0, j0] + tu * (1 - tv) * a[i0, j0 + 1] + (1 - tu) * tv * a[i0 + 1, j0] +
            tu * tv * a[i0 + 1, j0 + 1])


def trace(x, y, GX, GY, on, frame, tree_sup, Dnode, max_len, rstop, record=False):
    """Streamlines of -grad(u) from (x, y): midpoint steps of half a cell (advance), stopped where a supply-bank piece
    lies within rstop (half a cell from the bank line). Returns l (traced length plus the last straight piece; NaN if no
    supply bank was reached: stuck, or longer than max_len), the number of steps whose nearest cell centre is off the
    island, and the end point; with record=True also the points of every path, ending at its supply-bank point."""
    g = frame.g
    h = 0.5 * g
    n = x.size
    px, py = x.astype(np.float64).copy(), y.astype(np.float64).copy()
    ax, ay = px.copy(), py.copy()                                  # position STUCK_STEPS steps ago
    run = np.zeros(n)
    off = np.zeros(n, dtype=np.int64)
    last = np.full(n, np.nan)
    pts = [[(a, b)] for a, b in zip(px, py)] if record else None
    act = np.arange(n)
    ny, nx = on.shape
    for it in range(int(max_len / h) + 1):
        if act.size == 0:
            break
        qx, qy = px[act], py[act]
        ri = np.clip(np.rint((frame.y0 - qy) / g).astype(np.intp), 0, ny - 1)
        ci = np.clip(np.rint((qx - frame.x0) / g).astype(np.intp), 0, nx - 1)
        nxy = frame.xy(ri, ci)
        low = Dnode[ri, ci] - np.hypot(qx - nxy[0], qy - nxy[1])     # d is 1-Lipschitz: no bank nearer than this
        near = low <= rstop
        stop = np.zeros(act.size, bool)
        if near.any():
            k = np.flatnonzero(near)
            dd, kk = tree_sup.query(np.column_stack([qx[k], qy[k]]), distance_upper_bound=rstop)
            hit = np.isfinite(dd)
            stop[k[hit]] = True
            last[act[k[hit]]] = dd[hit]
            if record:
                for j, kp in zip(act[k[hit]], kk[hit]):
                    pts[j].append(tuple(tree_sup.data[kp]))
        off[act] += ~on[ri, ci]
        if it % STUCK_STEPS == 0 and it > 0:                         # no net progress: stuck (counted as not reached)
            stuck = ~stop & (np.hypot(qx - ax[act], qy - ay[act]) < h)
            stop |= stuck
        act = act[~stop]
        if it % STUCK_STEPS == 0:
            ax[act], ay[act] = px[act], py[act]
        if act.size == 0 or it == int(max_len / h):
            break
        ox, oy = px[act], py[act]
        px[act], py[act] = advance(ox, oy, GX, GY, on, frame, h, tree_sup, rstop)
        run[act] += np.hypot(px[act] - ox, py[act] - oy)
        if record:
            for j in act:
                pts[j].append((px[j], py[j]))
    l = run + last                                                 # NaN where no supply bank was reached
    if record:
        return l, off, px, py, [np.asarray(p) for p in pts]
    return l, off, px, py


def advance(qx, qy, GX, GY, on, frame, h, tree_sup, rstop):
    """One midpoint step of length h along -grad(u)/|grad(u)|. A step that would end off the island without ending
    within rstop of a supply-bank piece has crossed a no-flux face: it slides along the face instead (a step of h along
    the other axis, in the downhill sense), and the point stays where neither axis keeps it on the island."""
    vx, vy = -bilinear(GX, frame, qx, qy), -bilinear(GY, frame, qx, qy)
    m = np.hypot(vx, vy); m[m == 0] = np.inf
    mx, my = qx + 0.5 * h * vx / m, qy + 0.5 * h * vy / m
    vx, vy = -bilinear(GX, frame, mx, my), -bilinear(GY, frame, mx, my)
    m = np.hypot(vx, vy); m[m == 0] = np.inf
    ex, ey = qx + h * vx / m, qy + h * vy / m
    ny, nx = on.shape

    def onisl(x, y):
        return on[np.clip(np.rint((frame.y0 - y) / frame.g).astype(np.intp), 0, ny - 1),
                  np.clip(np.rint((x - frame.x0) / frame.g).astype(np.intp), 0, nx - 1)]

    k = np.flatnonzero(~onisl(ex, ey))
    if k.size:
        dd, _ = tree_sup.query(np.column_stack([ex[k], ey[k]]), distance_upper_bound=rstop)
        k = k[~np.isfinite(dd)]
    if k.size:
        dx, dy = ex[k] - qx[k], ey[k] - qy[k]
        xx, xy_ = qx[k] + np.sign(dx) * h, qy[k]                   # along x only
        yx, yy = qx[k], qy[k] + np.sign(dy) * h                    # along y only
        okx = (dx != 0) & onisl(xx, xy_)
        oky = (dy != 0) & onisl(yx, yy)
        use_x = okx & (~oky | (np.abs(dx) >= np.abs(dy)))
        use_y = oky & ~use_x
        ex[k] = np.where(use_x, xx, np.where(use_y, yx, qx[k]))
        ey[k] = np.where(use_x, xy_, np.where(use_y, yy, qy[k]))
    return ex, ey


def island_field(Pisl, frame_c, tree_face, src_face, tree_sup, step_m):
    """Field of one island (P cells of a cropped grid): u, its gradient filled out to the cells off the island, the
    distance of every island cell to the nearest supply-bank piece (for the stopping test) and the solver record."""
    g = frame_c.g
    rstop = 0.5 * g + 0.5 * step_m                                 # half a cell from the bank line
    A, b, cells, links, supply = assemble(Pisl, frame_c, tree_face, src_face, rstop)
    u, ok, info = solve(A, b, supply)
    GX, GY, on = gradient(u, cells, links, supply, Pisl.shape, g)
    rr, cc = cells
    U = np.full(Pisl.shape, np.nan)
    U[rr, cc] = u
    Dnode = np.zeros(Pisl.shape)
    Dnode[rr, cc] = tree_sup.query(np.column_stack(frame_c.xy(rr, cc)))[0]
    info.update(cells=int(Pisl.sum()), supply_faces=int(sum(v.sum() for v in supply.values())),
                noflux_faces=int(sum((~links[k] & ~supply[k]).sum() for k in links)))
    return dict(U=U, GX=GX, GY=GY, on=on, Dnode=Dnode, rstop=rstop, frame=frame_c, info=info)


def island_paths(Pisl, frame_c, starts, tree_face, src_face, tree_sup, step_m, max_len=MAX_PATH_M):
    """Field and paths on one island: l of every start cell (row, column of the crop)."""
    f = island_field(Pisl, frame_c, tree_face, src_face, tree_sup, step_m)
    sr, sc = starts
    sx, sy = frame_c.xy(sr, sc)
    good = f['on'][sr, sc]
    l = np.full(sr.size, np.nan)
    off = np.zeros(sr.size, dtype=np.int64)
    if good.any():
        l[good], off[good], _, _ = trace(sx[good], sy[good], f['GX'], f['GY'], f['on'], frame_c, tree_sup, f['Dnode'],
                                         max_len, f['rstop'])
    return l, off, f['info'], f


def island_crop(unit, uid, fr, tr):
    """Cells of island uid on a grid, cropped with a margin of two cells, and the frame of the crop."""
    m = unit == uid
    rr, cc = np.nonzero(m)
    r0, r1, c0, c1 = max(rr.min() - 2, 0), min(rr.max() + 3, m.shape[0]), max(cc.min() - 2, 0), min(cc.max() + 3, m.shape[1])
    return m[r0:r1, c0:c1], (r0, c0), tr.Frame(fr.x0 + c0 * fr.g, fr.y0 - r0 * fr.g, fr.g)


def run_grid(st, k, locs, boxes, tree_face, tree_sup, every_cell=False, sample_m=None, sample_locs=()):
    """l and d of the platform cells on the grid of every k-th 1 m cell. With every_cell, every island of the marsh and
    every platform cell (original and filled: the statistics use the original cells, the map of Delta C all of
    them); otherwise the islands that hold platform of the locations and the original cells inside them. The masks
    of the locations come along for the statistics. With sample_m, the paths from the original cells of sample_locs
    on a sample_m square lattice are kept as points, for drawing."""
    from rasterio import features
    tr, fr1 = st['tr'], st['frame']
    fr = tr.Frame(fr1.x0, fr1.y0, fr1.g * k)
    valid, orig, unit = st['valid'][::k, ::k], st['orig1'][::k, ::k], st['unit1'][::k, ::k]
    inbox = {n: features.rasterize([(boxes[n], 1)], out_shape=st['valid'].shape, transform=st['transform'],
                                   dtype='uint8').astype(bool)[::k, ::k] for n in locs}
    if every_cell:
        isl = sorted(set(np.unique(unit)) - {0})
        want = valid.copy()
    else:
        isl = sorted(set(np.unique(np.concatenate([unit[inbox[n] & valid] for n in locs]))) - {0})
        want = np.zeros(valid.shape, bool)
        for n in locs:
            want |= inbox[n] & orig
    l = np.full(valid.shape, np.nan, dtype=np.float32)
    off = np.zeros(valid.shape, dtype=np.int32)
    infos, paths = {}, {}
    big = []
    for uid in isl:
        Pisl, (r0, c0), frc = island_crop(unit, uid, fr, tr)
        sr, sc = np.nonzero(want[r0:r0 + Pisl.shape[0], c0:c0 + Pisl.shape[1]] & Pisl)
        if sr.size == 0:
            continue
        t = time.time()
        li, oi, info, f = island_paths(Pisl, frc, (sr, sc), tree_face, st['facesrc'], tree_sup, st['step_m'])
        l[sr + r0, sc + c0], off[sr + r0, sc + c0] = li, oi
        if sample_m:
            s = max(int(round(sample_m / fr.g)), 1)
            pick = ((sr + r0) % s == 0) & ((sc + c0) % s == 0) & f['on'][sr, sc] & orig[sr + r0, sc + c0]
            for n in sample_locs:
                inn = pick & inbox[n][sr + r0, sc + c0]
                if inn.any():
                    px_, py_ = frc.xy(sr[inn], sc[inn])
                    res = trace(px_, py_, f['GX'], f['GY'], f['on'], frc, tree_sup, f['Dnode'], MAX_PATH_M, f['rstop'],
                                record=True)
                    paths.setdefault(n, []).extend(p for p, ok_ in zip(res[4], np.isfinite(res[0])) if ok_)
        del f
        info.update(traced=int(sr.size), reached=int(np.isfinite(li).sum()), seconds=round(time.time() - t, 1))
        infos[int(uid)] = info
        if sr.size >= 50000:
            big.append(uid)
            log(f'{fr.g:g} m grid, island {uid}: {info["cells"]:,} cells, {info["supply_faces"]:,} supply faces, '
                f'{info["groups_without_supply"]} groups without supply ({info["cells_without_supply"]} cells), '
                f'{info["iterations"]} iterations (residual {info["relative_residual"]:.1e}); traced {info["traced"]:,}, '
                f'reached a supply bank {info["reached"]:,}, {info["seconds"]} s')
    small = [v for u, v in infos.items() if u not in big]
    if small:
        log(f'{fr.g:g} m grid, {len(small)} smaller islands: traced {sum(v["traced"] for v in small):,}, reached '
            f'{sum(v["reached"] for v in small):,}; groups without supply {sum(v["groups_without_supply"] for v in small)}')
    d = st['dist1'][::k, ::k]
    return dict(g=fr.g, frame=fr, l=l, d=d, off=off, inbox=inbox, orig=orig, islands=infos, paths=paths)


# ---------------------------------------------------------------- statistics

def c_stats(dist, L, lam):
    c = np.exp(-lam * dist / L)
    q = np.percentile(c, [10, 25, 50, 75, 90])
    return dict(mean=float(c.mean()), p10=q[0], p25=q[1], p50=q[2], p75=q[3], p90=q[4], p75_over_p25=q[3] / q[1])


def cell_stats(run, cells, label, L_own, L0, lam):
    """l/d and C with d and with l over the cells (own L and single L; with l over the cells whose path reached a
    supply bank; d_reached repeats d on those cells)."""
    l, d, off = run['l'][cells].astype(np.float64), run['d'][cells].astype(np.float64), run['off'][cells]
    reached = np.isfinite(l)
    r = dict(location=label, grid_m=run['g'], cells=int(cells.sum()), reached_share=float(reached.mean()),
             l_ge_d_share=float((l >= d - 1e-6).sum() / l.size), off_island_share=float((off[reached] > 2).mean()),
             d_median_m=float(np.median(d)), l_median_m=float(np.nanmedian(l)))
    ratio = l[reached] / np.maximum(d[reached], 1e-9)
    r.update(l_over_d_median=float(np.median(ratio)), l_over_d_p90=float(np.percentile(ratio, 90)),
             l_over_d_mean=float(ratio.mean()))
    lr, dr = l[reached], d[reached]
    for tag, L in (('own', L_own), ('single', L0)):
        for which, x in (('d', d), ('l', lr), ('d_reached', dr)):
            for key, v in c_stats(x, L, lam).items():
                r[f'C_{key}_{which}_{tag}'] = v
    r['L_own_m'] = L_own
    return r


def loc_stats(run, n, L_own, L0, lam):
    return cell_stats(run, run['inbox'][n] & run['orig'], NAMES[n], L_own, L0, lam)


# ---------------------------------------------------------------- check 1: parallel channels

def parallel_case(g, angle_deg, tr, step_m, spacing=PARALLEL_SPACING_M, length=PARALLEL_LENGTH_M):
    """Two straight supply banks `spacing` apart and `length` long, at angle_deg to the grid rows, with no-flux ends.
    Returns the agreement of l with d over the platform cells."""
    from scipy.spatial import cKDTree
    a = np.radians(angle_deg)
    t, nrm = np.array([np.cos(a), np.sin(a)]), np.array([-np.sin(a), np.cos(a)])
    m = int(np.ceil(length / step_m))
    s = (np.arange(m) + 0.5) * length / m - length / 2
    banks = np.vstack([s[:, None] * t + o * nrm for o in (-spacing / 2, spacing / 2)])
    half = 0.5 * np.hypot(length, spacing) + 3 * g
    nc = int(np.ceil(2 * half / g)) + 1
    fr = tr.Frame(-half + 0.123 * g, half - 0.377 * g, g)       # cell centres off any symmetry of the banks
    r, c = np.mgrid[0:nc, 0:nc]
    x, y = fr.xy(r, c)
    along, across = x * t[0] + y * t[1], x * nrm[0] + y * nrm[1]
    P = (np.abs(across) < spacing / 2) & (np.abs(along) < length / 2)
    tree = cKDTree(banks)
    starts = np.nonzero(P)
    l, off, info, _ = island_paths(P, fr, starts, tree, np.ones(len(banks), bool), tree, step_m)
    d = tree.query(np.column_stack(fr.xy(*starts)))[0]
    ratio = l / d
    dev = np.abs(ratio - 1)
    share = float(np.mean(dev <= TOL_PARALLEL))
    far = d >= NEAR_BANK_M
    share_far = float(np.mean(dev[far] <= TOL_PARALLEL))
    ok = np.isfinite(l)
    cd, cl = c_stats(d[ok], spacing / 2, LAMBDA_PARALLEL), c_stats(l[ok], spacing / 2, LAMBDA_PARALLEL)   # L = A/P_w
    return dict(grid_m=g, angle_deg=angle_deg, cells=int(P.sum()), reached_share=float(ok.mean()),
                share_within_1pct=share, share_within_1pct_beyond_5m=share_far, l_over_d_median=float(np.nanmedian(ratio)),
                l_over_d_p99=float(np.nanpercentile(ratio, 99)), abs_dev_max=float(np.nanmax(dev)),
                mean_C_change=cl['mean'] / cd['mean'] - 1, C75_over_C25_change=cl['p75_over_p25'] / cd['p75_over_p25'] - 1,
                passed_all_cells=bool(share >= SHARE_PASS), passed=bool(share_far >= SHARE_PASS),
                iterations=info['iterations'], relative_residual=info['relative_residual'])


# ---------------------------------------------------------------- outputs

def box_L(st, P):
    """L = A / P_w of a location, as make_poster_figures.box_stats computes it (for Location 3)."""
    import shapely
    from rasterio import features
    inbox = features.rasterize([(P, 1)], out_shape=st['valid'].shape, transform=st['transform'], dtype='uint8').astype(bool)
    A = float((inbox & st['orig1']).sum())
    Pw = float(st['piece'][shapely.contains_xy(P, st['mid'][:, 0], st['mid'][:, 1]) & st['indom']].sum())
    return A / Pw


def checks(par, rows2, rows1, marsh):
    c1 = all(p['passed'] for p in par)
    c2 = {f'location {r["location"]}, {r["grid_m"]:g} m': r['l_ge_d_share'] for r in rows2 + rows1
          if r['location'] in [NAMES[n] for n in CHECK_LOCS]}
    by2 = {r['location']: r for r in rows2}
    c3 = {}
    for r in rows1:
        for tag in ('own', 'single'):
            k = f'C_p75_over_p25_l_{tag}'
            c3[f'location {r["location"]}, {tag} L'] = dict(grid_2m=by2[r['location']][k], grid_1m=r[k],
                                                             change=r[k] / by2[r['location']][k] - 1)
    out = {'1_parallel_channels': dict(rule='|l/d - 1| <= 1 % for at least 99 % of the cells at least 5 m from a bank, '
                                            'every case (share over all cells reported as share_within_1pct)',
                                       cases=par, passed=c1, passed_all_cells=all(p['passed_all_cells'] for p in par)),
           '2_l_at_least_d': dict(rule='l >= d for at least 99 % of the cells of Locations 1 and 2, 2 m and 1 m',
                                  share=c2, passed=all(v >= SHARE_PASS for v in c2.values()),
                                  whole_marsh_2m=dict(l_ge_d_share=marsh['l_ge_d_share'], reached_share=marsh['reached_share'])),
           '3_grid': dict(rule='C75/C25 with l changes by less than 10 % from 2 m to 1 m (Locations 1 and 2)',
                          values=c3, passed=all(abs(v['change']) < TOL_GRID for v in c3.values()))}
    out['all_passed'] = all(out[k]['passed'] for k in ('1_parallel_channels', '2_l_at_least_d', '3_grid'))
    return out


def write_tables(rows, chk, infos, out):
    keys = list(rows[0].keys())
    with open(out / 'flow_path_stats.csv', 'w', newline='') as fh:
        w = csv.writer(fh)
        w.writerow(keys)
        for r in rows:
            w.writerow([('%.6g' % r[k]) if isinstance(r[k], float) else r[k] for k in keys])
    chk = dict(chk, islands=infos)
    (out / 'flow_path_checks.json').write_text(json.dumps(chk, indent=2, default=float))
    log(f'wrote {mpf.shown(out / "flow_path_stats.csv")} and {mpf.shown(out / "flow_path_checks.json")}')


def write_tif(a, fr, r0, c0, path):
    import rasterio
    from rasterio.transform import from_origin
    T = from_origin(fr.x0 + (c0 - 0.5) * fr.g, fr.y0 - (r0 - 0.5) * fr.g, fr.g, fr.g)
    with rasterio.open(path, 'w', driver='GTiff', width=a.shape[1], height=a.shape[0], count=1, dtype='float32',
                       crs='EPSG:32617', transform=T, nodata=np.nan, compress='deflate', predictor=3) as dst:
        dst.write(a.astype(np.float32), 1)
    log(f'wrote {mpf.shown(path)} ({path.stat().st_size / 1e6:.1f} MB)')


def write_grids(run, locs, out):
    """l of every original platform cell (2 m), and l/d of the cells of the locations, cropped to them."""
    fr = run['frame']
    l = np.where(run['orig'], run['l'], np.nan)
    rr, cc = np.nonzero(np.isfinite(l))
    r0, r1, c0, c1 = rr.min(), rr.max() + 1, cc.min(), cc.max() + 1
    write_tif(l[r0:r1, c0:c1], fr, r0, c0, out / 'l_2m.tif')
    m = np.zeros(run['l'].shape, bool)
    for n in locs:
        m |= run['inbox'][n] & run['orig']
    rr, cc = np.nonzero(m)
    r0, r1, c0, c1 = rr.min(), rr.max() + 1, cc.min(), cc.max() + 1
    a = np.where(m, run['l'] / np.maximum(run['d'], 1e-9), np.nan)[r0:r1, c0:c1]
    write_tif(a, fr, r0, c0, out / 'l_over_d_2m.tif')


# ---------------------------------------------------------------- l on the 1 m cells of figs 3 and 4

def l_on_1m(run2, st):
    """l of every 1 m platform cell: the l of the 2 m cell of its 2 x 2 block; cells whose block has none (filled
    creeks, the few paths that did not reach a bank) take the nearest value."""
    from scipy import ndimage
    ny, nx = st['valid'].shape
    l1 = np.repeat(np.repeat(run2['l'], 2, axis=0), 2, axis=1)[:ny, :nx].astype(np.float64)
    have = np.isfinite(l1)
    miss = st['valid'] & ~have
    if miss.any():
        ir, ic = ndimage.distance_transform_edt(~have, return_distances=False, return_indices=True)
        l1[miss] = l1[ir[miss], ic[miss]]
        del ir, ic
    l1[~st['valid']] = np.nan
    return l1


def box_stats_l(bs, l1, st, L0, lam):
    """make_poster_figures.box_stats with l (1 m cells) in place of d: same cells, same L."""
    out = {}
    for n, b in bs.items():
        x = l1[b['inbox'] & st['orig1']]
        r = dict(b['r'])
        r.update(d_median_m=float(np.median(x)), d_mean_m=float(x.mean()))
        for tag, L in (('own', b['r']['L_m']), ('single', L0)):
            c = np.exp(-lam * x / L)
            q = np.percentile(c, [10, 25, 50, 75, 90])
            r.update({f'mean_C_{tag}': float(c.mean()), f'C_p10_{tag}': q[0], f'C_p25_{tag}': q[1], f'C_p50_{tag}': q[2],
                      f'C_p75_{tag}': q[3], f'C_p90_{tag}': q[4], f'C_p75_over_p25_{tag}': q[3] / q[1]})
        out[n] = dict(r=r, inbox=b['inbox'], d=x)
    return out


@contextmanager
def drawn_as(suffix, edit=None):
    """make_poster_figures' figures saved under name + suffix, after `edit` has changed labels."""
    orig = mpf.save

    def save(fig, name, out, png):
        if edit is not None:
            edit(fig)
        orig(fig, name + suffix, out, png)
    mpf.save = save
    try:
        yield
    finally:
        mpf.save = orig


def relabel(fig, old, new):
    import matplotlib.text as mtext
    n = 0
    for t in fig.findobj(mtext.Text):
        if t.get_text() == old:
            t.set_text(new)
            n += 1
    if n == 0:
        log(f'note: label {old!r} not found; left as drawn')


def fig3_flow_path(st, l1, transform, boxes, bs_l, L0, lam, out, png):
    """fig3 drawn by make_poster_figures with l in place of d."""
    Cs = np.where(st['valid'], np.exp(-lam * l1 / L0), np.nan)

    def edit(fig):
        relabel(fig, r'Relative concentration $C = \Phi/\Phi_0$ at $w_s = 10^{-4}$ m s$^{-1}$',
                r'Relative concentration $C = \exp(-\Lambda\, l\, /\, L)$ at $w_s = 10^{-4}$ m s$^{-1}$')
    with drawn_as('_flow_path', edit):
        mpf.fig_concentration_maps(dict(orig1=st['orig1'], dist1=l1), dict(C_single=Cs), transform,
                                   {n: boxes[n] for n in mpf.LOC}, bs_l, L0, lam, out, png)


def fig4_flow_path(bs, bs_l, L0, lam, out, png):
    """fig4 as make_poster_figures draws it (with d), and in b and c the width that flow paths add: the C25 to C75
    band of each location's own L with l, anchored as the band with d (anchor A: both bands share their geometric
    centre on the draft's wedge, so the band with l holds the band with d), drawn as green edges with the width it
    adds filled green; the slope ratio with l in green beside the one with d."""
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch
    files = [mpf.DIGITIZED / f for f in ('draft_fig7_aorg_digitized.csv', 'draft_fig7_wedges_digitized.csv',
                                         'draft_fig5b_digitized.csv')]
    if not all(p.exists() for p in files):
        log('fig4 with l not drawn: draft_digitized/ is missing')
        return
    draft = mpf.load_draft()
    D0, R0 = mpf.F7_APEX
    dd = np.linspace(D0, 1.0, 400)

    def edges(r, g):                                     # anchor A, as make_poster_figures.fig_locations
        s_st, s_sh = g['s']
        k = np.sqrt(s_st * s_sh / (r['C_p25_own'] * r['C_p75_own']))
        return k * r['C_p25_own'], k * r['C_p75_own']

    def edit(fig):
        rend = fig.canvas.get_renderer()
        for ax, n in zip(fig.axes[1:3], mpf.LOC):
            a25, a75 = edges(bs[n]['r'], draft[n])
            b25, b75 = edges(bs_l[n]['r'], draft[n])
            for s_out, s_in in ((b75, a75), (b25, a25)):
                ax.fill_between(dd, R0 - s_out * (dd - D0), R0 - s_in * (dd - D0), color=PATH_COLOR, alpha=0.65, lw=0,
                                zorder=2.6)
                ax.plot(dd, R0 - s_out * (dd - D0), color=PATH_COLOR, lw=3.0, zorder=5.5)
            # 'own L 9.2, single L 15.8' becomes 'own L 9.2 (12.8), single L 15.8', the value with l in green
            r, rl = bs[n]['r'], bs_l[n]['r']
            old = 'own $L$ %.1f, single $L$ %.1f' % (r['C_p75_over_p25_own'], r['C_p75_over_p25_single'])
            t = [t_ for t_ in ax.texts if t_.get_text() == old]
            if not t:
                log(f'note: fig4 text {old!r} not found; the value with l is not written')
                continue
            t = t[0]
            x, y = t.get_position()
            t.set_text(', single $L$ %.1f' % r['C_p75_over_p25_single'])
            parts = [('own $L$ %.1f ' % r['C_p75_over_p25_own'], mpf.INK), ('(%.1f)' % rl['C_p75_over_p25_own'], PATH_COLOR)]
            inv = ax.transAxes.inverted()
            right = x - (inv.transform((t.get_window_extent(rend).width, 0))[0] - inv.transform((0, 0))[0])
            for s, col in reversed(parts):
                u = ax.text(right, y, s, transform=ax.transAxes, ha='right', va='top', fontsize=t.get_fontsize(), color=col)
                right -= inv.transform((u.get_window_extent(rend).width, 0))[0] - inv.transform((0, 0))[0]
        # one more legend entry, under the legend of make_poster_figures and in its style
        leg = fig.legends[0]
        tf = fig.transFigure.inverted()
        y0 = leg.get_window_extent(rend).transformed(tf).y0
        x0 = leg.get_bbox_to_anchor().transformed(tf).x0
        fs = leg.get_texts()[0].get_fontsize()
        shift = (2 * leg.borderpad - leg.labelspacing) * fs / 72.0 / fig.get_size_inches()[1]
        fig.legend(handles=[(Patch(fc=PATH_COLOR, alpha=0.65, ec='none'), Line2D([], [], color=PATH_COLOR, lw=3.0))],
                   labels=[mpf.tx('Model, own $L$ with $l$: $C_{25}$–$C_{75}$')], loc='upper left',
                   bbox_to_anchor=(x0, y0 + shift), frameon=False, fontsize=fs, handlelength=2.2, handleheight=0.9,
                   borderaxespad=0, handler_map={tuple: HandlerTuple(ndivide=1)})
    with drawn_as('_flow_path', edit):
        mpf.fig_locations(bs, L0, lam, draft, out, png, anchor='A')


# ---------------------------------------------------------------- fig7: Delta C

def fig_delta_C(st, run, transform, boxes, bs, L0, lam, out, png):
    """Change in C when the flow-path length l replaces the straight-line distance d, Delta C = C(l) - C(d), in the
    layout of fig3: a, the whole marsh with the single L; b, c, Locations 1 and 2 with their own L. Every platform
    cell of the 2 m run; a cell whose path did not reach a supply bank is left white. The means beside the maps are
    over the original cells, as in figs 3 and 4."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    INK, GREY = mpf.INK, mpf.GREY
    cols = [plt.cm.PRGn(v) for v in DC_PRGN]               # the green arm of PRGn, dark for the largest decrease
    cmap = ListedColormap(cols + [(1, 1, 1, 1)]); norm = BoundaryNorm(np.arange(-0.5, len(cols) + 1), len(cols) + 1)
    fr = run['frame']
    l2, d2 = run['l'].astype(np.float64), run['d'].astype(np.float64)
    ok = st['valid'][::2, ::2] & np.isfinite(l2)
    mo = ok & run['orig']
    ny, nx = l2.shape

    def dC(L):
        a = np.full(l2.shape, np.nan)
        a[ok] = np.exp(-lam * l2[ok] / L) - np.exp(-lam * d2[ok] / L)
        return a

    def means(L, m):
        return float(np.exp(-lam * d2[m] / L).mean()), float(np.exp(-lam * l2[m] / L).mean())
    ext = (fr.x0 - 0.5 * fr.g, fr.x0 + (nx - 0.5) * fr.g, fr.y0 - (ny - 0.5) * fr.g, fr.y0 + 0.5 * fr.g)
    cls_a = mpf.classes(dC(L0), DC_EDGES, ok)
    ca = means(L0, mo)
    bb = {n: boxes[n].bounds for n in mpf.LOC}             # one window size for both locations, as in figs 3 and 6
    WX = max(b[2] - b[0] for b in bb.values()) + 160.0; WY = max(b[3] - b[1] for b in bb.values()) + 160.0
    win = {}
    for n in mpf.LOC:
        L = bs[n]['r']['L_m']
        cx, cy = 0.5 * (bb[n][0] + bb[n][2]), 0.5 * (bb[n][1] + bb[n][3])
        c0 = max(int(np.floor((cx - WX / 2 - fr.x0) / fr.g)), 0); c1 = min(int(np.ceil((cx + WX / 2 - fr.x0) / fr.g)), nx)
        r0 = max(int(np.floor((fr.y0 - (cy + WY / 2)) / fr.g)), 0); r1 = min(int(np.ceil((fr.y0 - (cy - WY / 2)) / fr.g)), ny)
        keep = (ok & run['inbox'][n])[r0:r1, c0:c1]
        k = mpf.classes(dC(L)[r0:r1, c0:c1], DC_EDGES, keep)
        wext = (fr.x0 + (c0 - 0.5) * fr.g, fr.x0 + (c1 - 0.5) * fr.g, fr.y0 - (r1 - 0.5) * fr.g, fr.y0 - (r0 - 0.5) * fr.g)
        win[n] = (k, wext, means(L, mo & run['inbox'][n]))
    FW, FH = 15.0, 11.5                                    # the layout of fig3
    fig = plt.figure(figsize=(FW, FH))
    MB, MH = 2.3, 8.3
    MW = MH * (ext[1] - ext[0]) / (ext[3] - ext[2])
    PW = 4.2; PH = PW * WY / WX; XB = 0.3 + MW + 0.75
    axa = fig.add_axes([0.3 / FW, MB / FH, MW / FW, MH / FH])
    axb = fig.add_axes([XB / FW, (MB + PH + 0.55) / FH, PW / FW, PH / FH])
    axc = fig.add_axes([XB / FW, MB / FH, PW / FW, PH / FH])
    axa.imshow(cls_a, cmap=cmap, norm=norm, interpolation='nearest', extent=ext)
    mpf.map_axes(axa, ext)
    mpf.box_outlines(axa, {n: boxes[n] for n in mpf.LOC}, 3.5, 32)
    axa.text(-0.02, 1.0 + 1.3 / MH, mpf.pl('a'), transform=axa.transAxes, ha='left', va='top', fontsize=40, fontweight='bold',
             color=INK)
    axa.text(0.12, 1.0 + 1.3 / MH, 'Single $L$ = %.0f m' % L0, transform=axa.transAxes, ha='left', va='top', fontsize=32,
             color=INK)
    axa.text(0.12, 1.0 + 0.72 / MH, 'one $L$ for the whole marsh', transform=axa.transAxes, ha='left', va='top', fontsize=28,
             color=GREY)
    axa.text(0.5, -0.03, r'mean $\Delta C$ $-$%.3f ($C$ %.2f to %.2f)' % (ca[0] - ca[1], ca[0], ca[1]), transform=axa.transAxes,
             ha='center', va='top', fontsize=28, color=INK)
    mpf.scale_bar(axa, ext[0] + 250, ext[2] + 300, 1000, '1 km')
    mpf.north_arrow(axa, ext[1] - 400, ext[2] + 700, ext[2] + 1500)
    for ax, n, let in ((axb, 'One', 'b'), (axc, 'Two', 'c')):
        k, wext, (cd, cl) = win[n]
        num, col = mpf.LOC[n]
        ax.imshow(k, cmap=cmap, norm=norm, interpolation='nearest', extent=wext)
        ax.add_patch(mpf.geom_patch(boxes[n], fill=False, ec=col, lw=3.5, zorder=6, path_effects=mpf.cased(3.5)))
        mpf.map_axes(ax, wext)
        ax.text(-0.02, 1.0, mpf.pl(let), transform=ax.transAxes, ha='left', va='top', fontsize=40, fontweight='bold', color=INK)
        tx0 = 1.04
        ax.text(tx0, 0.96, 'Location %s' % num, transform=ax.transAxes, ha='left', va='top', fontsize=32,
                color=mpf.loc_text(n), fontweight='bold')
        ax.text(tx0, 0.80, 'own $L$ = $A/P_w$', transform=ax.transAxes, ha='left', va='top', fontsize=28, color=INK)
        ax.text(tx0, 0.67, '= %.0f m' % bs[n]['r']['L_m'], transform=ax.transAxes, ha='left', va='top', fontsize=28, color=INK)
        ax.text(tx0, 0.47, r'mean $\Delta C$ $-$%.3f' % (cd - cl), transform=ax.transAxes, ha='left', va='top', fontsize=28,
                color=INK)
        ax.text(tx0, 0.34, '$C$ %.2f to %.2f' % (cd, cl), transform=ax.transAxes, ha='left', va='top', fontsize=28, color=INK)
    k, wext, _ = win['Two']
    mpf.scale_bar(axc, wext[0] + 120, wext[2] + 140, 500, '500 m')
    cax = fig.add_axes([0.9 / FW, 0.95 / FH, (XB + PW - 1.2) / FW, 0.38 / FH])
    sm = plt.cm.ScalarMappable(cmap=ListedColormap(cols), norm=BoundaryNorm(np.arange(len(cols) + 1), len(cols)))
    cb = fig.colorbar(sm, cax=cax, orientation='horizontal', ticks=np.arange(1, len(cols) + 1))
    cb.ax.set_xticklabels(DC_LABELS)
    cb.ax.tick_params(labelsize=28, width=2, length=8)
    cb.outline.set_linewidth(1.5)
    cb.set_label(r'Change in $C$ with flow paths, $\Delta C = C(l) - C(d)$', fontsize=32, labelpad=10)
    mpf.save(fig, 'fig7_delta_C', out, png)


# ---------------------------------------------------------------- fig6

def fig_flow_paths(run, boxes, rows, bs, out, png, return_fig=False):
    """a, b: l/d over Locations 1 and 2 on the 2 m grid, one window size for both, with the paths from cells SAMPLE_M
    apart; below each map the median and 90th percentile of l/d, and C75/C25 with d (the 1 m values of figs 3 and 4,
    from make_poster_figures.box_stats) and with l (2 m run)."""
    import matplotlib.pyplot as plt
    from matplotlib.collections import LineCollection
    from matplotlib.colors import ListedColormap, BoundaryNorm
    EDGES = [1.0, 1.05, 1.1, 1.25, 1.5, 2.0, 1e9]
    LABELS = ['1', '1.05', '1.1', '1.25', '1.5', '2']
    cols = [plt.cm.PRGn(v) for v in LD_PRGN]              # the purple arm of PRGn, light to dark
    cmap = ListedColormap(cols + [(1, 1, 1, 1)])
    norm = BoundaryNorm(np.arange(-0.5, len(cols) + 1), len(cols) + 1)
    fr = run['frame']
    ratio = run['l'] / np.maximum(run['d'], 1e-9)
    by = {r['location']: r for r in rows}
    bb = {n: boxes[n].bounds for n in CHECK_LOCS}
    WX = max(b[2] - b[0] for b in bb.values()) + 160.0
    WY = max(b[3] - b[1] for b in bb.values()) + 160.0
    FW = 15.0
    PW, X0, GAP = 6.6, 0.45, 1.1
    PH = PW * WY / WX
    TB = 3.5                                              # room under the maps for the numbers and the colour bar
    FH = TB + PH + 0.9
    fig = plt.figure(figsize=(FW, FH))
    for i, (n, let) in enumerate(zip(CHECK_LOCS, 'ab')):
        num, col = mpf.LOC[n]
        r, rd = by[num], bs[n]['r']
        cx, cy = 0.5 * (bb[n][0] + bb[n][2]), 0.5 * (bb[n][1] + bb[n][3])
        c0 = int(np.floor((cx - WX / 2 - fr.x0) / fr.g)); c1 = int(np.ceil((cx + WX / 2 - fr.x0) / fr.g))
        r0 = int(np.floor((fr.y0 - (cy + WY / 2)) / fr.g)); r1 = int(np.ceil((fr.y0 - (cy - WY / 2)) / fr.g))
        sub = (run['inbox'][n] & run['orig'])[r0:r1, c0:c1]
        rat = ratio[r0:r1, c0:c1]
        k = mpf.classes(rat, EDGES, sub & np.isfinite(rat))
        wext = (fr.x0 + (c0 - 0.5) * fr.g, fr.x0 + (c1 - 0.5) * fr.g, fr.y0 - (r1 - 0.5) * fr.g, fr.y0 - (r0 - 0.5) * fr.g)
        ax = fig.add_axes([(X0 + i * (PW + GAP)) / FW, TB / FH, PW / FW, PH / FH])
        ax.imshow(k, cmap=cmap, norm=norm, interpolation='nearest', extent=wext)
        pp = run.get('paths', {}).get(n, [])
        if pp:
            ax.add_collection(LineCollection(pp, colors=PATH_COLOR, linewidths=1.4, alpha=0.9, zorder=4))
            ax.plot([p[0, 0] for p in pp], [p[0, 1] for p in pp], 'o', ms=4.0, mfc=PATH_COLOR, mec='none', zorder=5)
        ax.add_patch(mpf.geom_patch(boxes[n], fill=False, ec=col, lw=3.5, zorder=6, path_effects=mpf.cased(3.5)))
        mpf.map_axes(ax, wext)
        ax.text(0.0, 1.0 + 0.1 / PH, mpf.pl(let), transform=ax.transAxes, ha='left', va='bottom', fontsize=40, fontweight='bold',
                color=mpf.INK)
        ax.text(0.09, 1.0 + 0.1 / PH, 'Location %s' % num, transform=ax.transAxes, ha='left', va='bottom', fontsize=32,
                fontweight='bold', color=mpf.loc_text(n))
        lines = ['$l/d$: median %.2f, 90th percentile %.2f' % (r['l_over_d_median'], r['l_over_d_p90']),
                 mpf.tx('$C_{75}/C_{25}$, own $L$: %.1f with $d$, %.1f with $l$' % (rd['C_p75_over_p25_own'], r['C_p75_over_p25_l_own'])),
                 mpf.tx('single $L$: %.1f with $d$, %.1f with $l$' % (rd['C_p75_over_p25_single'], r['C_p75_over_p25_l_single']))]
        for j, s in enumerate(lines):
            ax.text(0.0, -0.035 - j * 0.5 / PH, s, transform=ax.transAxes, ha='left', va='top', fontsize=28, color=mpf.INK)
        if i == 0:
            mpf.scale_bar(ax, wext[0] + 100, wext[2] + 110, 500, '500 m')
    cax = fig.add_axes([(X0 + 1.0) / FW, 0.75 / FH, (2 * PW + GAP - 2.0) / FW, 0.38 / FH])
    sm = plt.cm.ScalarMappable(cmap=ListedColormap(cols), norm=BoundaryNorm(np.arange(len(cols) + 1), len(cols)))
    cb = fig.colorbar(sm, cax=cax, orientation='horizontal', ticks=np.arange(len(cols)))
    cb.ax.set_xticklabels(LABELS)
    cb.ax.tick_params(labelsize=28, width=2, length=8)
    cb.outline.set_linewidth(1.5)
    cb.set_label('Flow-path length over straight-line distance, $l/d$', fontsize=32, labelpad=10)
    if return_fig:
        return fig
    mpf.save(fig, 'fig6_flow_paths', out, png)


# ---------------------------------------------------------------- fig2 with both distances

def worked_candidates(st, view, boxes):
    """Cells of the zoom window that make_poster_figures.fig_method chooses its cell from: 40 to 60 m from the
    nearest supply bank, cell and foot in the middle of the window, in Location 1 (anywhere in the window if none)."""
    import shapely
    tr, frame, valid, orig1, idx, dist1 = st['tr'], st['frame'], st['valid'], st['orig1'], st['idx'], st['dist1']
    sub_o, sub_d = view.win(orig1), view.win(dist1)
    rr_, cc_ = np.nonzero(sub_o & (sub_d >= 40) & (sub_d <= 60))
    rr, cc = rr_ + view.r0, cc_ + view.c0
    fx, fy, ux, uy, _ = tr.launch(valid, frame, idx, st['mid'], st['tan'], st['half'], rr, cc)
    px, py = frame.xy(rr, cc)
    W_, H_ = view.X1 - view.X0, view.YT - view.YB
    inside = ((np.minimum(px, fx) > view.X0 + 0.15 * W_) & (np.maximum(px, fx) < view.X0 + 0.85 * W_) &
              (np.minimum(py, fy) > view.YB + 0.25 * H_) & (np.maximum(py, fy) < view.YB + 0.85 * H_) & (np.abs(uy) < 0.5))
    in_one = shapely.contains_xy(boxes['One'], px, py) & shapely.contains_xy(boxes['One'], fx, fy)
    cand = np.flatnonzero(inside & in_one)
    if cand.size == 0:
        cand = np.flatnonzero(inside)
    return dict(r=rr[cand], c=cc[cand], x=px[cand], y=py[cand], fx=fx[cand], fy=fy[cand], ux=ux[cand], uy=uy[cand],
                d=dist1[rr[cand], cc[cand]].astype(np.float64))


def worked_cell(st, view, boxes, tree_face, tree_sup, target):
    """The cell of fig2_method_d_and_l: of the candidates of fig2 on the island that holds most of them, the one whose
    path along -grad(u) (2 m field of that island, as in the main run) stays in the middle of the window and whose
    l/d is nearest to target, so that the path can be told from the straight line. Returns the cell, its l and path,
    and the field."""
    import shapely
    k = worked_candidates(st, view, boxes)
    unit = st['unit1'][k['r'], k['c']]
    uid = int(np.bincount(unit).argmax())
    k = {key: v[unit == uid] for key, v in k.items()}
    tr, fr1 = st['tr'], st['frame']
    fr = tr.Frame(fr1.x0, fr1.y0, 2 * fr1.g)
    Pisl, _, frc = island_crop(st['unit1'][::2, ::2], uid, fr, tr)
    f = island_field(Pisl, frc, tree_face, st['facesrc'], tree_sup, st['step_m'])
    l, _, _, _, paths = trace(k['x'], k['y'], f['GX'], f['GY'], f['on'], frc, tree_sup, f['Dnode'], MAX_PATH_M, f['rstop'],
                              record=True)
    W_, H_ = view.X1 - view.X0, view.YT - view.YB
    seen = np.array([bool(np.all((p[:, 0] > view.X0 + 0.08 * W_) & (p[:, 0] < view.X1 - 0.08 * W_) &
                                 (p[:, 1] > view.YB + 0.25 * H_) & (p[:, 1] < view.YT - 0.1 * H_))) for p in paths])
    ok = np.flatnonzero(np.isfinite(l) & seen)
    i = int(ok[np.argmin(np.abs(l[ok] / k['d'][ok] - target))])
    cell = {key: (int(v[i]) if key in ('r', 'c') else float(v[i])) for key, v in k.items()}
    cell['in_loc'] = [n for n in mpf.LOC if shapely.contains_xy(boxes[n], cell['x'], cell['y'])]
    return cell, float(l[i]), paths[i], f


def fig_method_both(st, grids, view, boxes, bs, L0, lam, summary, cell, l_i, path, field, out, png):
    """fig2 of make_poster_figures with both distances. a: d over the marsh; b: the zoom window with A and P_w, the
    contours of the equal-stage field u and, for one cell, the straight line to its nearest supply bank (d) and its
    flow path along -grad(u) to a supply bank (l); c: the decay law against d or l; below, the numbers."""
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm
    from matplotlib.collections import LineCollection
    from matplotlib.legend_handler import HandlerTuple
    from matplotlib.lines import Line2D
    from matplotlib.patches import Patch, Rectangle
    INK, GREY, SINGLE, MARSH, LOC = mpf.INK, mpf.GREY, mpf.SINGLE, mpf.MARSH, mpf.LOC
    valid, dist1 = st['valid'], st['dist1']
    se, pf = summary['settings'], summary['platform']
    plat = grids['ray_end'] > 0
    D_EDGES = [0, 25, 50, L0, 150, 1e9]
    DCOL = ['#deebf7', '#9ecae1', '#6baed6', '#2171b5', '#08306b', '#ffffff']
    dcls2 = np.ascontiguousarray(mpf.classes(dist1, D_EDGES, plat)[::2, ::2])
    d_i, in_loc = cell['d'], cell['in_loc']
    mpf.log('method: worked cell at (%d, %d), d %.1f m, l %.1f m, %s' % (cell['r'], cell['c'], d_i, l_i,
            ('in Location ' + LOC[in_loc[0]][0]) if in_loc else 'outside Locations 1 and 2'))
    ext = view.ext
    FW = 30.0
    TH = 9.4                                            # height of the row of panels (in)
    Y0 = 5.7                                            # top of the first row of numbers (in)
    TB = Y0 + 2.6                                       # bottom of the row of panels, above the four-row legend of b
    FH = TB + TH + 0.6
    fig = plt.figure(figsize=(FW, FH))
    MW = TH * (ext[1] - ext[0]) / (ext[3] - ext[2]); ZW = TH * view.wx / view.wy
    axa = fig.add_axes([0.4 / FW, TB / FH, MW / FW, TH / FH])
    XBZ = 0.4 + MW + 4.0
    axb = fig.add_axes([XBZ / FW, TB / FH, ZW / FW, TH / FH])
    XC = XBZ + ZW + 1.9
    axc = fig.add_axes([XC / FW, (TB + 1.25) / FH, (FW - XC - 0.35) / FW, (TH - 1.6) / FH])
    # a: distance classes over the marsh, Locations 1 and 2, the zoom window (as fig2)
    axa.imshow(dcls2, cmap=ListedColormap(DCOL), norm=BoundaryNorm(np.arange(-0.5, 6), 6), interpolation='nearest', extent=ext)
    mpf.box_outlines(axa, boxes, 3.5, 34)
    axa.add_patch(Rectangle((view.X0, view.YB), view.X1 - view.X0, view.YT - view.YB, fill=False, lw=3, ec=INK, zorder=8))
    mpf.map_axes(axa, ext)
    mpf.scale_bar(axa, ext[0] + 250, ext[2] + 300, 1000, '1 km', size=30)
    mpf.north_arrow(axa, ext[1] - 380, ext[2] + 1300, ext[2] + 2100, size=30)
    hh = [Patch(fc=c, ec='#777777', lw=0.8, label=mpf.tx(n)) for c, n in zip(DCOL[:5], ['< 25', '25–50', '50–82', '82–150', '> 150'])]
    fig.legend(handles=hh, loc='upper left', bbox_to_anchor=((0.4 + MW + 0.35) / FW, (TB + TH) / FH), frameon=False, fontsize=32,
               title='Distance to the\nnearest supply\nbank, $d$ (m)', title_fontsize=32, alignment='left', handlelength=1.4,
               handleheight=1.0, labelspacing=0.3, borderaxespad=0)
    # b: the zoom window: platform cells (A), supply banks (P_w), other edges, contours of u, the cell, d and l
    vw = view.win(valid)
    axb.imshow(np.ma.masked_where(~vw, vw), cmap=ListedColormap([MARSH]), interpolation='nearest', extent=view.wext)
    frc, U = field['frame'], field['U']
    xs = frc.x0 + np.arange(U.shape[1]) * frc.g
    ys = frc.y0 - np.arange(U.shape[0]) * frc.g
    cw = (xs > view.X0 - 10) & (xs < view.X1 + 10)
    rw = (ys > view.YB - 10) & (ys < view.YT + 10)
    Uw = U[np.ix_(rw, cw)]
    umax = float(np.nanmax(Uw))
    levels = umax * (1 - (1 - np.arange(1, 10) / 10.0) ** 2)  # evenly spaced in distance across a straight channel
    axb.contour(xs[cw], ys[rw], np.ma.masked_invalid(Uw), levels=levels, colors='white', linewidths=1.6, zorder=2)
    axb.add_patch(mpf.geom_patch(boxes['One'], fill=False, ec=LOC['One'][1], lw=4.5, zorder=4, path_effects=mpf.cased(4.5)))
    axb.add_collection(LineCollection(view.oth_seg, colors='#9b9b9b', linewidths=1.8, zorder=3))
    axb.add_collection(LineCollection(view.sup_seg, colors='#111111', linewidths=2.8, zorder=3))
    px, py, fx, fy = cell['x'], cell['y'], cell['fx'], cell['fy']
    axb.plot(path[:, 0], path[:, 1], color=PATH_COLOR, lw=5.0, solid_capstyle='round', solid_joinstyle='round', zorder=5)
    axb.plot([path[-1, 0]], [path[-1, 1]], 'o', ms=14, mfc=PATH_COLOR, mec='white', mew=1.5, zorder=6)
    axb.plot([fx, px], [fy, py], color=INK, lw=5.0, solid_capstyle='round', zorder=5)
    axb.plot([fx], [fy], 'o', ms=14, mfc=INK, mec='white', mew=1.5, zorder=6)
    axb.plot([px], [py], 'o', ms=22, mfc='white', mec=INK, mew=3.2, zorder=7)
    # the dimension line of d on the side of the straight line away from the path, l beyond the path; each label is
    # set off by about half its size (in m of the window) along the normal of the straight line
    sx_, sy_ = (px - fx) / d_i, (py - fy) / d_i
    nxp, nyp = -sy_, sx_
    off = (path[:, 0] - fx) * nxp + (path[:, 1] - fy) * nyp
    jb = int(np.argmax(np.abs(off)))
    side = np.sign(off[jb]) if abs(off[jb]) > 3.0 else (-1.0 if nyp >= 0 else 1.0)
    nxp, nyp = -side * nxp, -side * nyp                  # towards the side away from the path

    def clear(nx_, ny_, w, h):                           # distance from a label's centre to its edge along (nx_, ny_)
        return 0.5 * w * abs(nx_) + 0.5 * h * abs(ny_) + 6.0
    o = 22.0
    ax_, ay_, bx_, by_ = fx + o * nxp, fy + o * nyp, px + o * nxp, py + o * nyp
    axb.plot([ax_, bx_], [ay_, by_], color=INK, lw=3.0, zorder=8)
    for qx_, qy_ in ((ax_, ay_), (bx_, by_)):
        axb.plot([qx_ - 7 * nxp, qx_ + 7 * nxp], [qy_ - 7 * nyp, qy_ + 7 * nyp], color=INK, lw=3.0, zorder=8)
    LW, LH = 110.0, 30.0                                 # label of 40 pt, about this wide and tall in m of the window
    c = clear(nxp, nyp, LW, LH)
    axb.text(0.5 * (ax_ + bx_) + c * nxp, 0.5 * (ay_ + by_) + c * nyp, '$d$ = %.0f m' % d_i, fontsize=40, ha='center',
             va='center', zorder=9, bbox=dict(fc='white', ec='none', pad=1.0, alpha=0.9))
    along = (path[:, 0] - fx) * sx_ + (path[:, 1] - fy) * sy_
    across = -((path[:, 0] - fx) * nxp + (path[:, 1] - fy) * nyp)          # towards the path
    a_ = 0.5 * (along.min() + along.max())
    c_ = max(across.max(), 0.0) + clear(nxp, nyp, LW, LH)                  # beyond the farthest point of the path
    axb.text(fx + a_ * sx_ - c_ * nxp, fy + a_ * sy_ - c_ * nyp, '$l$ = %.0f m' % l_i, fontsize=40, color=PATH_COLOR,
             ha='center', va='center', zorder=9, bbox=dict(fc='white', ec='none', pad=1.0, alpha=0.9))
    mpf.scale_bar(axb, view.X1 - 125, view.YB + 25, 100, '100 m', size=30, box=(12, 66))
    mpf.map_axes(axb, view.wext, frame=True)
    h2 = [Patch(fc=MARSH, ec='none', label='Platform cells (area $A$)'),
          Line2D([], [], color='#9b9b9b', lw=2.2, label='Other platform edge'),
          Line2D([], [], color='none', marker='o', ms=22, mfc='white', mec=INK, mew=3.2, label='Cell'),
          (Patch(fc=MARSH, ec='none'), Line2D([], [], color='white', lw=2.2)),
          Line2D([], [], color='#111111', lw=3.0, label='Supply banks (length $P_w$)'),
          Line2D([], [], color=LOC['One'][1], lw=4.5, path_effects=mpf.cased(4.5), label='Edge of Location 1'),
          Line2D([], [], color=INK, lw=4.0, marker='o', ms=12, mfc=INK, mec='white', label='Straight line, $d$'),
          Line2D([], [], color=PATH_COLOR, lw=4.0, marker='o', ms=12, mfc=PATH_COLOR, mec='white', label='Flow path, $l$')]
    labels2 = ['Platform cells (area $A$)', 'Other platform edge', 'Cell', 'Contours of $u$ (equal stage)',
               'Supply banks (length $P_w$)', 'Edge of Location 1', 'Straight line, $d$', 'Flow path, $l$']
    fig.legend(handles=h2, labels=labels2, loc='upper left', bbox_to_anchor=(XBZ / FW, (TB - 0.25) / FH, ZW / FW, 0),
               mode='expand', ncol=2, frameon=False, fontsize=28, handlelength=1.5, labelspacing=0.3, borderpad=0,
               borderaxespad=0, handler_map={tuple: HandlerTuple(ndivide=1)})
    # c: decay law with the single L and with the own L of the two locations; the cell at d and at l
    dd = np.linspace(0, 200, 401)
    curves = [('single $L$ = %.0f m' % L0, L0, SINGLE)] + [('$L_%s$ = %.0f m' % (num, bs[n]['r']['L_m']), bs[n]['r']['L_m'], col)
                                                           for n, (num, col) in LOC.items()]
    for lab, L, col in curves:
        axc.plot(dd, np.exp(-lam * dd / L), color=col, lw=5.0, label=lab, zorder=3)
        axc.plot([d_i], [np.exp(-lam * d_i / L)], 'o', ms=16, mfc=col, mec='white', mew=1.5, zorder=4)
        axc.plot([l_i], [np.exp(-lam * l_i / L)], 'o', ms=16, mfc='white', mec=col, mew=3.0, zorder=4)
    for x, col, lab in ((d_i, '#9a9a9a', '$d$'), (l_i, PATH_COLOR, '$l$')):  # up to just above the highest curve
        top = max(np.exp(-lam * x / L) for _, L, _ in curves) + 0.07
        axc.plot([x, x], [0, top], color=col, lw=2.5, zorder=1)
        axc.text(x, top + 0.01, lab, color=GREY if lab == '$d$' else PATH_COLOR, fontsize=32, ha='center', va='bottom')
    axc.set_xlim(0, 200); axc.set_ylim(0, 1); axc.set_xticks([0, 50, 100, 150, 200]); axc.set_yticks([0, 0.25, 0.5, 0.75, 1.0])
    axc.set_xlabel('$d$ or $l$ (m)'); axc.set_ylabel('$C$')
    axc.legend(loc='upper right', frameon=False, fontsize=30, handlelength=1.0, handletextpad=0.4, labelspacing=0.3, borderaxespad=0.1)
    for ax, let, kw in ((axa, 'a', {}), (axb, 'b', dict(bbox=dict(fc='white', ec='none', pad=1.5, alpha=0.9))), (axc, 'c', {})):
        ax.text(0.02 if ax is not axc else -0.25, 0.985 if ax is not axc else 1.03, mpf.pl(let), transform=ax.transAxes, ha='left',
                va='top' if ax is not axc else 'bottom', fontsize=48, fontweight='bold', color=INK, zorder=10, **kw)
    # below: the numbers, step by step
    A_km2 = pf['platform_ha'] / 100.0
    lines = [(0.4, Y0, 'Basin length $L = A/P_w$', 36, INK),
             (0.4, Y0 - 0.9, 'Whole marsh: $A$ = %.2f km$^2$ (%d islands), $P_w$ = %.2f km, $L$ = %.0f m'
              % (A_km2, pf['islands'], pf['supply_bank_km_polyline'], L0), 32, SINGLE)]
    for k, (n, (num, col)) in enumerate(LOC.items()):
        r = bs[n]['r']
        lines.append((0.4, Y0 - 1.7 - 0.8 * k, 'Location %s: $A$ = %.2f km$^2$, $P_w$ = %.1f km, $L_%s$ = %.0f m'
                      % (num, r['platform_km2'], r['supply_bank_km'], num, r['L_m']), 32, mpf.loc_text(n)))
    lines += [(0.4, Y0 - 3.4, 'Flow path (Rinaldo et al., 1999)', 36, INK),
              (0.4, Y0 - 4.2, r'$-\nabla^2 u = 1$ on the platform, $u = 0$ on supply banks,', 30, INK),
              (0.4, Y0 - 4.85, r'no flux across other edges; $l$ runs along $-\nabla u$ to a supply bank', 30, INK)]
    X2 = 14.9
    lines += [(X2, Y0, 'Decay law (Duran Vinent et al., 2021)', 36, INK),
              (X2, Y0 - 0.8, r'$C = \Phi/\Phi_0 = \exp\!\left(-\Lambda\, x\, /\, L\right)$', 44, INK),
              (X2, Y0 - 1.95, r'$x = d$ (straight line) or $l$ (flow path)', 32, INK),
              (X2, Y0 - 2.7, r'$\Lambda = w_s T/(\beta\delta)$ = %.2f' % lam, 32, INK),
              (X2, Y0 - 3.45, r'$w_s$ = 10$^{-4}$ m s$^{-1}$, $T$ = %s s, $\beta$ = %g, $\delta$ = %g m'
               % (format(int(se['tide_s']), ','), se['beta'], se['delta_m']), 30, GREY)]
    X3 = 24.6
    where = ('in Location %s' % LOC[in_loc[0]][0]) if in_loc else 'outside Locations 1 and 2'
    lines += [(X3, Y0, 'Cell in b, %s:' % where, 36, INK),
              (X3, Y0 - 0.8, '$d$ = %.0f m, $l$ = %.0f m' % (d_i, l_i), 36, INK),
              (X3, Y0 - 1.65, '$C$', 32, INK), (X3 + 2.4, Y0 - 1.7, 'with $d$', 28, GREY), (X3 + 3.9, Y0 - 1.7, 'with $l$', 28, GREY)]
    shown_L = [('single $L$', L0, SINGLE)] + [('$L_%s$' % LOC[n][0], bs[n]['r']['L_m'], mpf.loc_text(n)) for n in LOC if n in in_loc]
    for k, (lab, L, tcol) in enumerate(shown_L):
        y = Y0 - 2.4 - 0.72 * k
        lines += [(X3, y, lab, 32, tcol), (X3 + 2.4, y, '%.2f' % np.exp(-lam * d_i / L), 32, tcol),
                  (X3 + 3.9, y, '%.2f' % np.exp(-lam * l_i / L), 32, tcol)]
    for x, y, s, size, col in lines:
        fig.text(x / FW, y / FH, s, fontsize=size, ha='left', va='top', color=col)
    mpf.save(fig, 'fig2_method_d_and_l', out, png)


# ---------------------------------------------------------------- main

def main():
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    ap.add_argument('--out', default=str(OUT), help='folder for the tables, the grids and the figures')
    ap.add_argument('--png', action='store_true', help='also write a PNG copy of each figure at 300 dpi')
    ap.add_argument('--cm', action='store_true', help="use matplotlib's own Computer Modern (cmr10) even if Latin Modern is found")
    a = ap.parse_args()
    out = Path(a.out).resolve()
    out.mkdir(parents=True, exist_ok=True)
    from scipy.spatial import cKDTree
    grids, transform, summary = mpf.load_record()
    L0, lam = float(summary['platform']['single_L_m']), float(summary['Lambda']['0.0001'])
    st = load_state(summary)
    st['transform'] = transform
    if not np.array_equal(grids['ray_end'] > 0, st['valid']):
        sys.exit('the platform cells differ from those of the record run; nothing calculated.')
    del grids['C_single']
    boxes = load_boxes()
    bs = mpf.box_stats(st, transform, st['valid'].shape, {n: boxes[n] for n in CHECK_LOCS}, L0, lam)
    L_own = {n: bs[n]['r']['L_m'] for n in CHECK_LOCS}
    L_own['Three'] = box_L(st, boxes['Three'])
    log('L of Location 3: %.1f m' % L_own['Three'])
    par = []
    for g in (2.0, 1.0):
        for ang in PARALLEL_ANGLES:
            p = parallel_case(g, ang, st['tr'], st['step_m'])
            par.append(p)
            log('parallel channels, %g m grid, %g degrees: |l/d - 1| <= 1 %% for %.2f %% of the cells at least 5 m from a bank '
                '(%.2f %% of all cells); median l/d %.5f; mean C %+.3f %%, C75/C25 %+.3f %%'
                % (g, ang, 100 * p['share_within_1pct_beyond_5m'], 100 * p['share_within_1pct'], p['l_over_d_median'],
                   100 * p['mean_C_change'], 100 * p['C75_over_C25_change']))
    tree_face, tree_sup = cKDTree(st['facemid']), cKDTree(st['mid'])
    run2 = run_grid(st, 2, tuple(NAMES), boxes, tree_face, tree_sup, every_cell=True, sample_m=SAMPLE_M, sample_locs=CHECK_LOCS)
    rows2 = [loc_stats(run2, n, L_own[n], L0, lam) for n in NAMES]
    marsh = cell_stats(run2, run2['orig'], 'marsh', L0, L0, lam)
    run1 = run_grid(st, 1, CHECK_LOCS, boxes, tree_face, tree_sup)
    rows1 = [loc_stats(run1, n, L_own[n], L0, lam) for n in CHECK_LOCS]
    for r in [marsh] + rows2 + rows1:
        log('%s, %g m: l/d median %.3f, 90th percentile %.3f; reached %.2f %%; C75/C25 own L %.2f -> %.2f, single L '
            '%.2f -> %.2f; mean C own L %.3f -> %.3f, single L %.3f -> %.3f'
            % (r['location'], r['grid_m'], r['l_over_d_median'], r['l_over_d_p90'], 100 * r['reached_share'],
               r['C_p75_over_p25_d_own'], r['C_p75_over_p25_l_own'], r['C_p75_over_p25_d_single'], r['C_p75_over_p25_l_single'],
               r['C_mean_d_own'], r['C_mean_l_own'], r['C_mean_d_single'], r['C_mean_l_single']))
    chk = checks(par, rows2, rows1, marsh)
    log('checks: parallel channels %s, l >= d %s, 2 m against 1 m %s' % tuple(
        'passed' if chk[k]['passed'] else 'NOT passed' for k in ('1_parallel_channels', '2_l_at_least_d', '3_grid')))
    write_tables([marsh] + rows2 + rows1, chk, {'2 m': run2['islands'], '1 m': run1['islands']}, out)
    write_grids(run2, CHECK_LOCS, out)
    del run1
    if not chk['all_passed']:
        log('not all checks passed: no figures (the result goes to Next steps)')
        return
    import logging
    for noisy in ('matplotlib.font_manager', 'fontTools'):
        logging.getLogger(noisy).setLevel(logging.ERROR)
    import matplotlib
    matplotlib.use('Agg')
    font, where = (None, None) if a.cm else mpf.choose_font()
    mpf.FALLBACK = font is None
    mpf.style(font)
    fig_flow_paths(run2, boxes, rows2, bs, out, a.png)
    fig_delta_C(st, run2, transform, boxes, bs, L0, lam, out, a.png)
    view = mpf.View(st, transform, grids['ray_end'].shape)
    target = next(r['l_over_d_p90'] for r in rows2 if r['location'] == NAMES['One'])
    cell, l_i, path, field = worked_cell(st, view, boxes, tree_face, tree_sup, target)
    fig_method_both(st, grids, view, boxes, bs, L0, lam, summary, cell, l_i, path, field, out, a.png)
    del field
    l1 = l_on_1m(run2, st)
    bs_l = box_stats_l(bs, l1, st, L0, lam)
    for n in CHECK_LOCS:
        log('location %s with l on the 1 m cells: mean C %.3f (own L), %.3f (single L); C75/C25 %.2f, %.2f'
            % (NAMES[n], bs_l[n]['r']['mean_C_own'], bs_l[n]['r']['mean_C_single'], bs_l[n]['r']['C_p75_over_p25_own'],
               bs_l[n]['r']['C_p75_over_p25_single']))
    fig3_flow_path(st, l1, transform, boxes, bs_l, L0, lam, out, a.png)
    fig4_flow_path(bs, bs_l, L0, lam, out, a.png)
    log('done')


if __name__ == '__main__':
    main()
