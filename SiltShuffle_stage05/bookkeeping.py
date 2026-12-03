"""Stage 05: grid, islands, supply banks and distances on the Stage 04 domain.

Stage 04 builds these inside closure_per_island.main, which is not a function. This
module restates that setup so that Stage 05 can reuse it. Stage 03 and Stage 04 files are
imported and never modified. check_stage04.py verifies that the restated setup reproduces
the committed Stage 04 tables and the 1 m grids of the Stage 04 run before anything new
is calculated.

Bank length. Banks are cut into pieces no longer than STEP_M = 0.25 m (mean 0.236 m).
Stage 04 reports bank length as the number of pieces times 0.25 m (`banks`, kept here so
that its tables can be reproduced); this nominal length is about 5.5 % longer than the
polyline. `bank_polyline_km` sums the actual piece lengths.
"""
from __future__ import annotations

import hashlib
import platform
import sys
from dataclasses import dataclass
from importlib import metadata
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parent
STAGE03 = REPO / 'SiltShuffle_stage03'
STAGE04 = REPO / 'SiltShuffle_stage04'
for _p in (STAGE04, STAGE03):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))

import closure_per_island as s4  # noqa: E402  (drops a Homebrew PROJ_LIB/PROJ_DATA on import)
import width_pruning as wp  # noqa: E402
from make_boundaries import ring_midpoints, STEP_M, MARGIN_M  # noqa: E402

import numpy as np  # noqa: E402
import shapely  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

H = s4.H                                  # 0.5 m cells
STEP = s4.STEP                            # 1 m subsample of the 0.5 m grid for the GeoTIFFs
LAYER = 'full_union'
# Stage 05 runs only if these files are unchanged since check_stage04.py passed.
GUARDED_CODE = (HERE / 'bookkeeping.py', STAGE03 / 'width_pruning.py',
                STAGE04 / 'closure_per_island.py', STAGE04 / 'make_boundaries.py')
PACKAGES = ('numpy', 'scipy', 'shapely', 'rasterio', 'fiona', 'pyproj', 'matplotlib')

log = s4.log


# ----------------------------------------------------------------------------- records
def sha256(path):
    h = hashlib.sha256()
    with open(path, 'rb') as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b''):
            h.update(chunk)
    return h.hexdigest()


def rel(path):
    path = Path(path).resolve()
    try:
        return path.relative_to(REPO.resolve()).as_posix()
    except ValueError:
        return str(path)


def file_record(path, **extra):
    path = Path(path)
    return {'path': rel(path), 'bytes': path.stat().st_size, 'sha256': sha256(path), **extra}


def guard_records(geometry, boundaries, layer=LAYER):
    """SHA-256 of the two inputs and of the code that builds the grid, islands and banks."""
    return {'inputs': {'geometry': file_record(geometry, layer=layer),
                       'boundaries': file_record(boundaries)},
            'code': [file_record(p) for p in GUARDED_CODE]}


def environment():
    env = {'python': platform.python_version(), 'platform': platform.platform()}
    for name in PACKAGES:
        try:
            env[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            env[name] = None
    return env


# ----------------------------------------------------------------------------- setup
@dataclass
class Common:
    """Everything that does not depend on the width w."""
    fp: object                 # cleaned footprint (width_pruning.Footprint)
    domain: object             # analysis domain (complete islands of the 5 m network)
    T: object                  # affine transform of the 0.5 m grid
    shape: tuple
    orig_all: np.ndarray       # mapped platform cells
    dmask: np.ndarray          # cells inside the domain
    mid: np.ndarray            # midpoints of the bank pieces within MARGIN_M of the domain
    piece_m: np.ndarray        # length of each piece (<= STEP_M)
    ns: np.ndarray             # piece is a non-source bank
    in_dom: np.ndarray         # piece lies on a domain island


@dataclass
class WidthState:
    """Islands, cells and bank roles at one width."""
    w: float
    n_islands: int
    unit: np.ndarray           # island id of every cell (0 outside the domain islands)
    orig: np.ndarray           # original platform cells of the domain islands
    filled: np.ndarray         # removed creeks and filled remnants (connect patches, no area)
    boxes: dict                # island id -> (r0, r1, c0, c1)
    src: np.ndarray            # piece is a supply bank at this width
    extra: np.ndarray          # piece borders a trapped wide water body (comparison only)
    banks: tuple               # nominal km: supply banks on domain islands, within the margin
    banks_wide: tuple          # the same with the trapped wide water bodies as sources
    bank_polyline_km: float    # supply banks on domain islands, summed piece lengths
    n_orig: int
    n_filled: int
    slivers_reassigned: int
    slivers_left: int


def ring_piece_lengths(rings, step=STEP_M):
    """Length of every piece of make_boundaries.ring_midpoints, in the same order."""
    out = []
    for ring in rings:
        xy = np.asarray(ring.coords)[:, :2]
        L = np.hypot(*(xy[1:] - xy[:-1]).T)
        L = L[L > 0]
        n = np.ceil(L / step).astype(int)
        out.append(np.repeat(L / n, n))
    return np.concatenate(out)


def load_common(geometry, boundaries, layer=LAYER):
    union, _ = wp.load_recovered_footprint(geometry, layer)
    fp = wp.clean_footprint(union)
    domain = shapely.union_all([g for g, _ in s4.read_layer(boundaries, 'analysis_domain')])
    non_source = shapely.union_all([g for g, _ in s4.read_layer(boundaries, 'non_source')])
    T, shape = s4.make_grid(domain)
    log(f'grid {shape[0]} x {shape[1]} cells at {H} m')
    orig_all = s4.burn([(fp.platform, 1)], T, shape).astype(bool)
    dmask = s4.burn([(domain, 1)], T, shape).astype(bool)          # same cells for every width
    rings = [p.exterior for p in wp.polygon_parts(fp.platform)]
    mid, piece = ring_midpoints(rings), ring_piece_lengths(rings)
    if len(mid) != len(piece):
        raise RuntimeError('bank pieces and piece lengths are not aligned')
    keep = shapely.contains_xy(domain.buffer(MARGIN_M), mid[:, 0], mid[:, 1])
    mid, piece = mid[keep], piece[keep]
    ns = shapely.contains_xy(non_source, mid[:, 0], mid[:, 1])
    in_dom = shapely.contains_xy(domain.buffer(1.0), mid[:, 0], mid[:, 1])
    log(f'bank pieces within {MARGIN_M:g} m of the domain: {len(mid):,}; '
        f'non-source {ns.sum() * STEP_M / 1e3:.1f} km')
    return Common(fp, domain, T, shape, orig_all, dmask, mid, piece, ns, in_dom)


def prepare_width(c, w):
    """Islands, cells and bank roles at width w (the per-width setup of Stage 04)."""
    T, shape = c.T, c.shape
    pn = wp.width_prune(c.fp, w, fill_factor=s4.FILL_FACTOR)
    islands = [p for p in wp.polygon_parts(pn.platform)
               if shapely.contains_xy(c.domain, *p.representative_point().coords[0])]
    # bank roles first (geometry-heavy), before the large grids
    src = s4.near(c.mid, [p.exterior for p in wp.polygon_parts(pn.platform)]) & ~c.ns
    kept_rings = [g.exterior for g in pn.trapped_kept]
    extra = (s4.near(c.mid, kept_rings) & ~c.ns & ~src) if kept_rings else np.zeros(len(c.mid), bool)
    banks = (float((src & c.in_dom).sum() * STEP_M / 1e3), float(src.sum() * STEP_M / 1e3))
    banks_wide = (float(((src | extra) & c.in_dom).sum() * STEP_M / 1e3),
                  float((src | extra).sum() * STEP_M / 1e3))
    polyline_km = float(c.piece_m[src & c.in_dom].sum() / 1e3)

    unit = s4.burn([(p, i) for i, p in enumerate(islands, 1)], T, shape,
                   dtype='int16' if len(islands) < 32000 else 'int32')
    lost_rc = np.argwhere(c.orig_all & c.dmask & (unit == 0))
    for r, col in lost_rc:                     # cell centres in sub-cm slivers the pruned outline misses
        win = unit[max(r - 3, 0):r + 4, max(col - 3, 0):col + 4]
        nz = np.argwhere(win > 0)
        if nz.size:
            k = np.argmin(((nz - [min(r, 3), min(col, 3)]) ** 2).sum(axis=1))
            unit[r, col] = win[tuple(nz[k])]
    inu = (unit > 0) & c.dmask
    orig = c.orig_all & inu
    filled = inu & ~c.orig_all
    del inu
    lost = int(np.count_nonzero(c.orig_all & c.dmask & (unit == 0)))
    n_orig = int(orig.sum())
    boxes = {}
    for i, p in enumerate(islands, 1):
        c0, r1 = ~T * (p.bounds[0], p.bounds[1])
        c1, r0 = ~T * (p.bounds[2], p.bounds[3])
        boxes[i] = (max(int(r0) - 1, 0), min(int(r1) + 2, shape[0]),
                    max(int(c0) - 1, 0), min(int(c1) + 2, shape[1]))
    n_filled = int(filled.sum())
    log(f'{len(islands)} islands; original cells {n_orig:,} ({n_orig * H * H / 1e4:.1f} ha); '
        f'filled cells {n_filled:,}; sliver cells reassigned {len(lost_rc) - lost}, left out {lost}')
    return WidthState(float(w), len(islands), unit, orig, filled, boxes, src, extra, banks, banks_wide,
                      polyline_km, n_orig, n_filled, len(lost_rc) - lost, lost)


def supply_distance(c, s):
    """Straight-line distance from every original or filled cell to the nearest supply bank
    (float32 on the 0.5 m grid, NaN elsewhere)."""
    d = s4.cell_distances(cKDTree(c.mid[s.src]), s.orig, s.filled, c.T)
    dmax = float(np.nanmax(d))
    log(f'supply banks {s.banks[0]:.1f} km on domain islands as pieces x {STEP_M:g} m '
        f'({s.bank_polyline_km:.1f} km along the polyline); max distance {dmax:.1f} m')
    if dmax > MARGIN_M:
        log('WARNING: max distance exceeds the bank margin; widen MARGIN_M in make_boundaries.py')
    return d


def write_base_grids(out, c, s, d):
    """1 m distance and island grids, written exactly as Stage 04 writes them."""
    out = Path(out)
    s4.write_tif(out / f'grid_w{s.w:g}_distance_m.tif', d[::STEP, ::STEP].copy(), c.T, np.nan)
    s4.write_tif(out / f'grid_w{s.w:g}_island.tif', s.unit[::STEP, ::STEP].astype(np.int16), c.T, 0)


def read_grid(path):
    import rasterio
    with rasterio.open(path) as src:
        return src.read(1), src.transform, src.crs


def compare_grid(new, ref):
    """Cell-by-cell comparison of two single-band GeoTIFFs (NaN equals NaN)."""
    a, Ta, ca = read_grid(new)
    b, Tb, cb = read_grid(ref)
    res = {'file': Path(new).name, 'reference': rel(ref), 'cells': int(a.size),
           'same_frame': bool(a.shape == b.shape and a.dtype == b.dtype and Ta == Tb and ca == cb)}
    if not res['same_frame']:
        res.update({'differing_cells': None, 'max_abs_difference': None})
        return res
    if a.dtype.kind == 'f':
        both_nan = np.isnan(a) & np.isnan(b)
        diff = ~((a == b) | both_nan)
    else:
        diff = a != b
    n = int(np.count_nonzero(diff))
    res['differing_cells'] = n
    delta = np.abs(a[diff].astype(np.float64) - b[diff].astype(np.float64))
    delta = delta[np.isfinite(delta)]              # a cell that is NaN in one grid only has no difference
    res['max_abs_difference'] = float(delta.max()) if delta.size else (0.0 if n == 0 else None)
    return res
