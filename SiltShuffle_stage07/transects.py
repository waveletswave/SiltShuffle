"""Stage 07 geometry: the local basin length of every platform cell, from the mapped supply banks.

In the model of Lester et al. (preprint) L is the distance from a channel to the basin divide
along a transect. Stage 06 uses one L for the marsh. Here every cell gets the L of its own
transect, measured on the mapped network:

  ray length (main)   From the nearest supply-bank point, through the cell, straight on away from
                      the bank, to the divide: the first point where another supply bank is
                      nearer than the bank the ray left by more than `tol` (0.5 m). The ray also
                      ends where it leaves the platform (a road, an upland edge, a trapped water
                      body or any other platform boundary).
  disc radius (upper) Radius of the largest disc that holds the cell and no supply bank. It is
                      never smaller than the ray length (to within `tol`), so it is reported as
                      an upper value.

Brad's measure of the same length is read from the distance grid itself: the cells that are
farther from the supply banks than all eight neighbours, and the whole divide line.

All functions work on a square grid of cell centres (`Frame`) and on the supply banks as pieces
(midpoint, unit tangent, half length). No project data and no GIS library is needed, so the
synthetic tests call them directly. Distances are in metres.
"""
from __future__ import annotations

from typing import NamedTuple

import numpy as np
from scipy import ndimage
from scipy.spatial import cKDTree

TOL_M = 0.5             # another bank must be nearer by more than this before a ray has crossed the divide
RESOLUTION_M = 0.25     # the end of a ray is bracketed to this length
JUMP_M = 5.0            # divide line: nearest bank points of two neighbouring cells farther apart than this
DISC_RATIO = 1.03       # radius classes of the disc search: 3 % apart above DISC_STEPS[-1][0] ...
DISC_STEPS = ((10.0, 0.5), (30.0, 1.0))     # ... 0.5 m apart below 10 m and 1 m apart from 10 to 30 m
DISC_ALLOW = 1.0        # cells added to the reach of a disc, for centres that lie between cell centres
DIVIDE, EDGE, UNFINISHED = 1, 2, 3      # why a ray ended


class Frame(NamedTuple):
    """Cell (r, c) has its centre at (x0 + c g, y0 - r g)."""
    x0: float
    y0: float
    g: float

    def xy(self, r, c):
        return self.x0 + np.asarray(c) * self.g, self.y0 - np.asarray(r) * self.g

    def cell(self, x, y):
        """Row and column of the cell whose centre is nearest to (x, y)."""
        return (np.rint((self.y0 - y) / self.g).astype(np.intp),
                np.rint((x - self.x0) / self.g).astype(np.intp))


# ----------------------------------------------------------------------------- banks
def bank_frames(rings, step):
    """Midpoint, unit tangent and half length of every bank piece, in the order of
    make_boundaries.ring_midpoints (every ring edge is cut into equal pieces no longer than `step`)."""
    mids, tans, halves = [], [], []
    for ring in rings:
        xy = np.asarray(ring.coords)[:, :2]
        p0, p1 = xy[:-1], xy[1:]
        L = np.hypot(*(p1 - p0).T)
        keep = L > 0
        p0, p1, L = p0[keep], p1[keep], L[keep]
        n = np.ceil(L / step).astype(int)
        e = np.repeat(np.arange(len(n)), n)
        j = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
        f = (j + 0.5) / n[e]
        mids.append(p0[e] + (p1[e] - p0[e]) * f[:, None])
        tans.append(((p1 - p0) / L[:, None])[e])
        halves.append((0.5 * L / n)[e])
    return np.concatenate(mids), np.concatenate(tans), np.concatenate(halves)


def nearest_piece(valid, frame, mid, block=1 << 21):
    """Index of the nearest bank piece (by midpoint) and the distance to it, for every platform cell.
    -1 and NaN off the platform. The distance is the d of Stages 04 to 06."""
    tree = cKDTree(mid)
    idx = np.full(valid.shape, -1, dtype=np.int32)
    dist = np.full(valid.shape, np.nan, dtype=np.float32)
    rr, cc = np.nonzero(valid)
    for i in range(0, rr.size, block):
        r, c = rr[i:i + block], cc[i:i + block]
        x, y = frame.xy(r, c)
        dd, kk = tree.query(np.column_stack([x, y]), workers=-1)
        idx[r, c] = kk
        dist[r, c] = dd
    return idx, dist


def _nearest_candidate(idx, mx, my, frame, qx, qy):
    """Distance from (qx, qy) to the nearest bank piece among those that are nearest to the four
    cell centres around the point, and the index of that piece. A point one cell or less from a
    platform cell always has a candidate."""
    nr, nc = idx.shape
    u = (qx - frame.x0) / frame.g
    v = (frame.y0 - qy) / frame.g
    j0 = np.floor(u).astype(np.intp)
    i0 = np.floor(v).astype(np.intp)
    best = np.full(qx.shape, np.inf)
    kb = np.full(qx.shape, -1, dtype=np.intp)
    for di in (0, 1):
        ii = np.clip(i0 + di, 0, nr - 1)
        for dj in (0, 1):
            k = idx[ii, np.clip(j0 + dj, 0, nc - 1)]
            dist = np.hypot(qx - mx[k], qy - my[k])          # k = -1 reads the last piece; masked next
            better = (k >= 0) & (dist < best)
            best[better] = dist[better]
            kb[better] = k[better]
    return best, kb


# ----------------------------------------------------------------------------- rays
def _foot(mid, tan, half, k, px, py):
    """Foot of (px, py) on bank piece k (the nearest point of the piece), the unit direction from
    the foot to the point, and the distance between them."""
    mx, my, tx, ty = mid[k, 0], mid[k, 1], tan[k, 0], tan[k, 1]
    s = np.clip((px - mx) * tx + (py - my) * ty, -half[k], half[k])
    fx, fy = mx + s * tx, my + s * ty
    vx, vy = px - fx, py - fy
    t0 = np.hypot(vx, vy)
    return fx, fy, vx, vy, t0


def launch(valid, frame, idx, mid, tan, half, r, c):
    """Start of the ray of every cell (r, c): the foot (the point of the nearest bank piece that
    is nearest to the cell centre), the unit direction from the foot through the centre, and the
    distance t0 between them."""
    px, py = frame.xy(r, c)
    fx, fy, vx, vy, t0 = _foot(mid, tan, half, idx[r, c], px, py)
    on_bank = t0 < 1e-6                          # a cell centre on the bank line: leave along the normal,
    if on_bank.any():                            # on the side that is platform
        k = idx[r, c][on_bank]
        vx[on_bank], vy[on_bank] = -tan[k, 1], tan[k, 0]
        ra, ca = frame.cell(px[on_bank] + frame.g * vx[on_bank], py[on_bank] + frame.g * vy[on_bank])
        inside = (ra >= 0) & (ra < valid.shape[0]) & (ca >= 0) & (ca < valid.shape[1])
        inside[inside] = valid[ra[inside], ca[inside]]
        flip = np.flatnonzero(on_bank)[~inside]
        vx[flip], vy[flip] = -vx[flip], -vy[flip]
    norm = np.where(on_bank, 1.0, t0)
    return fx, fy, vx / norm, vy / norm, t0


def _on_platform(valid, frame, x, y):
    r, c = frame.cell(x, y)
    ok = (r >= 0) & (r < valid.shape[0]) & (c >= 0) & (c < valid.shape[1])
    ok[ok] = valid[r[ok], c[ok]]
    return ok


def _leaving(valid, frame, fx, fy, nx, ny, lo, hi, resolution):
    """The ray is on the platform at lo and off it at hi: the distance at which it leaves."""
    lo, hi = lo.copy(), hi.copy()
    span = float((hi - lo).max()) if lo.size else 0.0
    for _ in range(max(int(np.ceil(np.log2(max(span, resolution) / resolution))), 0)):
        tm = 0.5 * (lo + hi)
        ok = _on_platform(valid, frame, fx + tm * nx, fy + tm * ny)
        lo, hi = np.where(ok, tm, lo), np.where(ok, hi, tm)
    return 0.5 * (lo + hi)


def _crossing(idx, mx, my, frame, fx, fy, nx, ny, t0, lo, hi, k, tol, resolution):
    """The ray has crossed the divide between lo and hi (the other bank is nearer by more than
    `tol` at hi, not at lo). Halve the bracket down to `resolution`, then return the distance at
    which the piece that is nearest at hi becomes as near as the foot of the ray, and the angle
    at which that bank is met (see `_facing`)."""
    lo, hi, k = lo.copy(), hi.copy(), k.copy()
    span = float((hi - lo).max()) if lo.size else 0.0
    for _ in range(max(int(np.ceil(np.log2(max(span, resolution) / resolution))), 0)):
        tm = 0.5 * (lo + hi)
        dh, kk = _nearest_candidate(idx, mx, my, frame, fx + tm * nx, fy + tm * ny)
        over = (tm - dh) > tol
        hi = np.where(over, tm, hi)
        k = np.where(over, kk, k)
        lo = np.where(over, lo, tm)
    ex, ey = mx[k] - fx, my[k] - fy
    along = ex * nx + ey * ny
    with np.errstate(divide='ignore', invalid='ignore'):
        cross = (ex * ex + ey * ey) / (2.0 * along)
    L = np.clip(np.where(along > 0, cross, hi), t0, hi)
    return L, _facing(L * nx - ex, L * ny - ey, nx, ny)


def _facing(vx, vy, nx, ny):
    """Angle in degrees between the direction of a ray and the direction away from the bank
    point that takes over at its end (vx, vy: from that bank point to the end of the ray).
    180: the ray runs straight at the other bank. Below 90: the other bank lies beside the ray."""
    with np.errstate(divide='ignore', invalid='ignore'):
        cos = (vx * nx + vy * ny) / np.hypot(vx, vy)
    return np.degrees(np.arccos(np.clip(np.nan_to_num(cos, nan=1.0), -1.0, 1.0)))


def ray_lengths(valid, frame, idx, mid, tan, half, tol=TOL_M, resolution=RESOLUTION_M, cells=None,
                block=1 << 20, max_m=5000.0):
    """Ray length L of every platform cell (float32, NaN elsewhere), why its ray ended (DIVIDE
    or EDGE) and, for a ray that ended at a divide, the angle at which the other bank is met
    (`_facing`; NaN elsewhere). `cells` = (rows, cols) limits the calculation to those cells.

    The ray starts at the foot of the cell on its nearest bank piece and passes through the cell
    centre; L is the distance from the foot to the end of the ray. While the bank it left is
    still the nearest (to within `tol`) the ray advances by the distance to the nearest cell that
    is not platform, less 1.5 cells, or by one cell where that is less; no step can therefore
    pass over a cell that is not platform. A step that lands off the platform ends the ray (EDGE).
    The first step at which another bank is nearer by more than `tol` brackets the divide; that
    difference never shrinks along a straight ray, so the bracket can be halved (see `_crossing`)."""
    g = frame.g
    edge = (ndimage.distance_transform_edt(np.pad(valid, 1))[1:-1, 1:-1] * g).astype(np.float32)
    mx, my = np.ascontiguousarray(mid[:, 0]), np.ascontiguousarray(mid[:, 1])
    L = np.full(valid.shape, np.nan, dtype=np.float32)
    why = np.zeros(valid.shape, dtype=np.uint8)
    angle = np.full(valid.shape, np.nan, dtype=np.float32)
    rr, cc = np.nonzero(valid) if cells is None else cells
    for i in range(0, rr.size, block):
        r, c = rr[i:i + block], cc[i:i + block]
        fx, fy, nx, ny, t0 = launch(valid, frame, idx, mid, tan, half, r, c)
        Lb = np.full(r.size, np.nan)
        ab = np.full(r.size, np.nan)
        wb = np.zeros(r.size, dtype=np.uint8)
        t = t0.copy()
        act = np.arange(r.size)
        while act.size:
            ta = t[act]
            ri, ci = frame.cell(fx[act] + ta * nx[act], fy[act] + ta * ny[act])
            tn = ta + np.maximum(g, edge[ri, ci] - 1.5 * g)
            qx, qy = fx[act] + tn * nx[act], fy[act] + tn * ny[act]
            ok = _on_platform(valid, frame, qx, qy)
            out = act[~ok]
            if out.size:
                Lb[out] = _leaving(valid, frame, fx[out], fy[out], nx[out], ny[out], ta[~ok], tn[~ok], resolution)
                wb[out] = EDGE
            act, ta, tn = act[ok], ta[ok], tn[ok]
            dh, kb = _nearest_candidate(idx, mx, my, frame, qx[ok], qy[ok])
            over = (tn - dh) > tol
            hit = act[over]
            if hit.size:
                Lb[hit], ab[hit] = _crossing(idx, mx, my, frame, fx[hit], fy[hit], nx[hit], ny[hit], t0[hit],
                                             ta[over], tn[over], kb[over], tol, resolution)
                wb[hit] = DIVIDE
            act, tn = act[~over], tn[~over]
            long = tn > max_m
            Lb[act[long]] = tn[long]
            wb[act[long]] = UNFINISHED
            act, tn = act[~long], tn[~long]
            t[act] = tn
        L[r, c] = Lb
        why[r, c] = wb
        angle[r, c] = ab
    return L, why, angle


def ray_lengths_plain(valid, frame, mid, tan, half, r, c, rule='nearer', tol=TOL_M, jump=JUMP_M, step=0.25,
                      max_m=5000.0):
    """Reference for `ray_lengths`: the rays of the cells (r, c) walked in equal steps, with the
    nearest bank piece looked up exactly at every step. rule 'nearer': the ray ends where another
    bank is nearer than the bank it left by more than `tol`. rule 'jump': it ends where the nearest
    bank piece lies more than `jump` from the foot of the ray. Returns L, why the ray ended and
    the angle at which the other bank is met (as `ray_lengths`)."""
    tree = cKDTree(mid)
    x, y = frame.xy(r, c)
    _, k0 = tree.query(np.column_stack([x, y]), workers=-1)
    idx = np.full(valid.shape, -1, dtype=np.intp)
    idx[r, c] = k0
    fx, fy, nx, ny, t0 = launch(valid, frame, idx, mid, tan, half, r, c)
    L = np.full(r.size, np.nan)
    angle = np.full(r.size, np.nan)
    why = np.zeros(r.size, dtype=np.uint8)
    t = t0.copy()
    act = np.arange(r.size)
    while act.size:
        tn = t[act] + step
        qx, qy = fx[act] + tn * nx[act], fy[act] + tn * ny[act]
        ok = _on_platform(valid, frame, qx, qy)
        L[act[~ok]] = tn[~ok] - 0.5 * step
        why[act[~ok]] = EDGE
        act, tn, qx, qy = act[ok], tn[ok], qx[ok], qy[ok]
        dh, kk = tree.query(np.column_stack([qx, qy]), workers=-1)
        ex, ey = mid[kk, 0] - fx[act], mid[kk, 1] - fy[act]
        over = ((tn - dh) > tol) if rule == 'nearer' else (np.hypot(ex, ey) > jump)
        along = ex * nx[act] + ey * ny[act]
        with np.errstate(divide='ignore', invalid='ignore'):
            cross = (ex * ex + ey * ey) / (2.0 * along)
        cross = np.clip(np.where(along > 0, cross, tn), t0[act], tn)
        L[act[over]] = cross[over]
        angle[act[over]] = _facing(cross * nx[act] - ex, cross * ny[act] - ey, nx[act], ny[act])[over]
        why[act[over]] = DIVIDE
        act, tn = act[~over], tn[~over]
        long = tn > max_m
        L[act[long]] = tn[long]
        why[act[long]] = UNFINISHED
        act, tn = act[~long], tn[~long]
        t[act] = tn
    return L, why, angle


# ----------------------------------------------------------------------------- discs
def disc_levels(dmax, ratio=DISC_RATIO, steps=DISC_STEPS):
    """Radius classes, largest first: from an edge above dmax in steps of `ratio` down to
    steps[-1][0], then in the fixed steps of `steps` (limit, step) down to the first step."""
    low, start = [], 0.0
    for limit, step in steps:
        low.append(np.arange(start + step, limit + step / 2, step))
        start = limit
    low = np.concatenate(low)[::-1]
    high = [low[0]]
    while high[-1] <= dmax:
        high.append(high[-1] * ratio)
    return np.concatenate([np.array(high[:0:-1]), low])


def _disc_window(dw, g, ratio, steps, allow):
    """Disc radius of the cells of one island (dw: distance to the supply banks, NaN off the island).

    A disc of radius r that holds no supply bank has its centre where d >= r. On the grid, the
    cells within r + `allow` cells of a cell with d >= r, and joined to those centres through
    cells that are also within reach, are taken as the cells that such a disc can hold (the
    allowance is for a centre between cell centres; without it the cells beside a bank are
    missed). A disc does not reach across cells that are not platform. The radii are tried from
    the largest class down, and a cell first reached at the edge r_lo is given the next edge up,
    r_hi. The result is an upper value: on the test shapes it is never more than 0.75 m below
    the largest disc radius, and it overstates it by up to one class, and by a few metres in
    corners, where the allowance counts most."""
    inside = np.isfinite(dw)
    dmax = float(np.nanmax(dw))
    out = np.full(dw.shape, np.nan, dtype=np.float32)
    todo = inside.copy()
    edges = disc_levels(dmax, ratio, steps)
    eight = np.ones((3, 3), dtype=bool)
    with np.errstate(invalid='ignore'):
        for r_hi, r_lo in zip(edges[:-1], edges[1:]):
            if r_lo > dmax:
                continue
            S = dw >= r_lo
            rows, cols = np.flatnonzero(S.any(axis=1)), np.flatnonzero(S.any(axis=0))
            reach_m = r_lo + allow * g
            pad = int(np.ceil(reach_m / g)) + 1
            i0, i1 = max(rows[0] - pad, 0), min(rows[-1] + pad + 1, dw.shape[0])
            j0, j1 = max(cols[0] - pad, 0), min(cols[-1] + pad + 1, dw.shape[1])
            tw = todo[i0:i1, j0:j1]
            if not tw.any():
                continue
            Sw = S[i0:i1, j0:j1]
            reach = (ndimage.distance_transform_edt(~Sw) * g <= reach_m) & inside[i0:i1, j0:j1]
            lab, n = ndimage.label(reach, structure=eight)
            if n > 1:
                good = np.zeros(n + 1, dtype=bool)
                good[np.unique(lab[Sw])] = True
                reach = good[lab]
            new = reach & tw
            out[i0:i1, j0:j1][new] = min(r_hi, dmax)
            tw[new] = False
            if not todo.any():
                break
    out[todo] = dw[todo]                         # below the smallest class: the cell's own distance
    return np.fmax(out, dw.astype(np.float32))


def disc_lengths(d, unit, boxes, g, ratio=DISC_RATIO, steps=DISC_STEPS, allow=DISC_ALLOW):
    """Disc radius of every platform cell, island by island (boxes: island id -> r0, r1, c0, c1)."""
    out = np.full(d.shape, np.nan, dtype=np.float32)
    for uid, (r0, r1, c0, c1) in boxes.items():
        m = (unit[r0:r1, c0:c1] == uid) & np.isfinite(d[r0:r1, c0:c1])
        if m.any():
            out[r0:r1, c0:c1][m] = _disc_window(np.where(m, d[r0:r1, c0:c1], np.nan), g, ratio, steps, allow)[m]
    return out


# ----------------------------------------------------------------------------- divide
def strict_peaks(d):
    """Cells farther from the supply banks than all eight neighbours (neighbours off the platform
    are ignored). Returns the peaks and, of these, the interior ones: all eight neighbours on the platform."""
    on = np.isfinite(d)
    f = np.where(on, d, -np.inf)
    ring = np.ones((3, 3), dtype=bool)
    ring[1, 1] = False
    peak = on & (f > ndimage.maximum_filter(f, footprint=ring, mode='constant', cval=-np.inf))
    eight = ndimage.convolve(on.astype(np.uint8), ring.astype(np.uint8), mode='constant', cval=0) == 8
    return peak, peak & eight


def divide_pairs(d, idx, mid, frame, jump=JUMP_M, rows=1000):
    """The divide line between the supply banks, from pairs of neighbouring cells.

    Two cells that share a side lie on either side of the divide where their nearest bank pieces
    are more than `jump` apart. The divide there is the perpendicular bisector of the two bank
    points. It crosses the line between the two cell centres at the point that is equally far
    from both bank points; that distance is the value of the pair. A pair side by side carries
    |ex| / |e| cell lengths of divide and a pair one above the other |ey| / |e|, with e the vector
    between the two bank points, so that a straight divide has its true length whatever its
    direction. Returns, for every pair, the distance on the divide, the length in metres and
    the angle in degrees under which the two bank points are seen from the divide (180: the
    banks face each other across it); and the cells that belong to a pair."""
    g = frame.g
    mx, my = np.ascontiguousarray(mid[:, 0]), np.ascontiguousarray(mid[:, 1])
    values, lengths, angles = [], [], []
    on = np.zeros(d.shape, dtype=bool)
    nr, nc = d.shape
    for r0 in range(0, nr, rows):
        r1 = min(r0 + rows, nr)
        for side_by_side in (True, False):
            if side_by_side:
                a, b = (slice(r0, r1), slice(0, nc - 1)), (slice(r0, r1), slice(1, nc))
            else:
                a, b = (slice(r0, min(r1, nr - 1)), slice(0, nc)), (slice(r0 + 1, min(r1 + 1, nr)), slice(0, nc))
            ka, kb = idx[a], idx[b]
            ok = (ka >= 0) & (kb >= 0)
            ra, ca = np.nonzero(ok)
            ka, kb = ka[ok], kb[ok]
            ex, ey = mx[kb] - mx[ka], my[kb] - my[ka]
            sep = np.hypot(ex, ey)
            hit = sep > jump
            ra, ca, ka, kb, ex, ey, sep = ra[hit], ca[hit], ka[hit], kb[hit], ex[hit], ey[hit], sep[hit]
            px, py = frame.xy(ra + a[0].start, ca + a[1].start)          # centre of the first cell of the pair
            ux, uy = (g, 0.0) if side_by_side else (0.0, -g)             # to the second cell
            da2 = (px - mx[ka]) ** 2 + (py - my[ka]) ** 2
            db2 = (px - mx[kb]) ** 2 + (py - my[kb]) ** 2
            along = 2.0 * (ux * ex + uy * ey)
            with np.errstate(divide='ignore', invalid='ignore'):
                s = np.where(along != 0, (db2 - da2) / along, 0.5)
            s = np.clip(s, 0.0, 1.0)
            ax_, ay_ = px + s * ux - mx[ka], py + s * uy - my[ka]             # from the first bank point to the divide
            values.append(np.hypot(ax_, ay_))
            lengths.append(g * np.abs(ex if side_by_side else ey) / sep)
            with np.errstate(divide='ignore', invalid='ignore'):
                cos = (ax_ * (ax_ - ex) + ay_ * (ay_ - ey)) / (values[-1] * np.hypot(ax_ - ex, ay_ - ey))
            angles.append(np.degrees(np.arccos(np.clip(np.nan_to_num(cos, nan=1.0), -1.0, 1.0))))
            on[ra + a[0].start, ca + a[1].start] = True
            on[ra + b[0].start, ca + b[1].start] = True
    return np.concatenate(values), np.concatenate(lengths), np.concatenate(angles), on


def weighted_quantiles(values, weights, q):
    """Values below which the shares q of the summed weight lie."""
    order = np.argsort(values, kind='stable')
    v, w = values[order], np.cumsum(weights[order])
    return v[np.minimum(np.searchsorted(w, np.asarray(q) * w[-1], side='left'), v.size - 1)]


# ----------------------------------------------------------------------------- to the fine grid
def fill_nearest(a, valid):
    """Copy of `a` in which every cell off the platform takes the value of the nearest platform cell."""
    ii = ndimage.distance_transform_edt(~valid, return_distances=False, return_indices=True)
    return a[ii[0], ii[1]]


def upsample(a, r0, r1, c0, c1, k):
    """Rows r0:r1 and columns c0:c1 of the grid that is k times finer than `a`: every fine cell
    takes the value of the coarse cell (r // k, c // k), the sampled cell of its k x k block."""
    return a[np.arange(r0, r1)[:, None] // k, np.arange(c0, c1)[None, :] // k]
