"""Grids for Stage 02: exact boundary distances on a mapped polygon and on
equal-area parallel-channel controls.

The polygon grid deliberately reuses the Stage 01 convention and functions:
origins at integer multiples of the resolution in EPSG:32617, pixel centres
strictly inside the polygon (holes and boundary centres excluded), and exact
GEOS point-to-segment distances to every ring of the polygon.
"""
from __future__ import annotations

import math
from pathlib import Path
import sys

import numpy as np
import shapely

_STAGE01 = Path(__file__).resolve().parent.parent / 'SiltShuffle_stage01'
if str(_STAGE01) not in sys.path:
    sys.path.insert(0, str(_STAGE01))
from distance_pilot import (  # noqa: E402  (Stage 01 definitions are the reference)
    MAX_GRID_CELLS, boundary_segments, exact_boundary_distances)


def grid_frame(bounds, h):
    """Stage 01 grid frame: (left, top, width, height) anchored at multiples of h."""
    xmin, ymin, xmax, ymax = bounds
    left, top = math.floor(xmin / h) * h, math.ceil(ymax / h) * h
    width, height = math.ceil((xmax - left) / h), math.ceil((top - ymin) / h)
    if width * height > MAX_GRID_CELLS:
        raise ValueError(f'{h:g} m grid has {width * height:,} cells; choose a coarser grid.')
    return left, top, width, height


def sample_polygon_distances(polygon, h, with_nearest=False):
    """Distances (m) at strictly interior cell centres; NaN elsewhere.

    Returns a dict with boolean 'valid', float64 'distance', the grid frame and,
    if requested, the index of the nearest boundary segment for every valid cell.
    """
    if polygon.geom_type != 'Polygon' or not polygon.is_valid or polygon.is_empty:
        raise ValueError('A valid, nonempty Polygon is required.')
    h = float(h)
    left, top, width, height = grid_frame(polygon.bounds, h)
    segments = boundary_segments(polygon)
    tree = shapely.STRtree(segments)
    working = shapely.from_wkb(polygon.wkb)
    shapely.prepare(working)
    valid = np.zeros((height, width), dtype=bool)
    distance = np.full((height, width), np.nan, dtype=np.float64)
    nearest = np.full((height, width), -1, dtype=np.int64) if with_nearest else None
    x = left + (np.arange(width, dtype=np.float64) + 0.5) * h
    chunk = max(1, min(128, 100_000 // max(1, width)))
    for start in range(0, height, chunk):
        stop = min(height, start + chunk)
        y = top - (np.arange(start, stop, dtype=np.float64) + 0.5) * h
        xx, yy = np.meshgrid(x, y)
        inside = shapely.contains_xy(working, xx, yy)
        valid[start:stop] = inside
        if inside.any():
            block = distance[start:stop]
            block[inside] = exact_boundary_distances(xx[inside], yy[inside], tree)
            distance[start:stop] = block
            if with_nearest:
                idx = tree.query_nearest(shapely.points(xx[inside], yy[inside]), all_matches=False)
                nb = nearest[start:stop]
                order = np.full(inside.sum(), -1, dtype=np.int64)
                order[idx[0]] = idx[1]
                nb[inside] = order
                nearest[start:stop] = nb
    out = {'valid': valid, 'distance': distance, 'resolution_m': h,
           'left': left, 'top': top, 'width': width, 'height': height,
           'segments': segments}
    if with_nearest:
        out['nearest_segment'] = nearest
    return out


# ---------------------------------------------------------------- controls

def strip_exceedance(d, width_m):
    """Analytic S(d) for a marsh strip of bank-to-bank width W with both banks as sources."""
    d = np.asarray(d, dtype=np.float64)
    return np.clip(1.0 - 2.0 * d / width_m, 0.0, 1.0)


def disk_exceedance(d, radius_m):
    """Analytic S(d) for a disk bounded by a source on its whole perimeter."""
    d = np.asarray(d, dtype=np.float64)
    return np.clip(1.0 - d / radius_m, 0.0, 1.0) ** 2


def strip_threshold_distance(width_m, s_star):
    """Distance from the nearest bank where S falls to s* in a parallel strip."""
    return 0.5 * width_m * (1.0 - s_star)


def parallel_layout(area_m2, width_m, n_strips=None):
    """Equal-area layout: n strips of width W and common length L = A / (n W).

    By default n = max(1, round(sqrt(A) / W)), a near-square platform. Patch
    count and effective mesh of a parallel control scale with this layout choice;
    S(d), threshold distances and depth do not.
    """
    if n_strips is None:
        n_strips = max(1, int(round(math.sqrt(area_m2) / width_m)))
    length = area_m2 / (n_strips * width_m)
    return int(n_strips), float(length)


def parallel_strip_grid(width_m, n_strips, length_m, h):
    """Exact distances for parallel strips separated by zero-width channel lines.

    Strip long sides are channel banks (sources); strip ends are divides (no
    source). Cells whose centres fall exactly on a channel line are excluded,
    matching the strict-interior rule used for mapped polygons.
    """
    h = float(h)
    width_cells = math.ceil(length_m / h)
    height_cells = math.ceil(n_strips * width_m / h)
    if width_cells * height_cells > MAX_GRID_CELLS:
        raise ValueError('Control grid too large; use a coarser resolution.')
    top = height_cells * h
    x = (np.arange(width_cells) + 0.5) * h
    y = top - (np.arange(height_cells) + 0.5) * h      # row 0 is the top row
    xx, yy = np.meshgrid(x, y)
    across = np.mod(yy, width_m)
    valid = (xx < length_m) & (yy < n_strips * width_m) & (across > 0)
    distance = np.where(valid, np.minimum(across, width_m - across), np.nan)
    valid &= distance > 0
    distance[~valid] = np.nan
    return {'valid': valid, 'distance': distance, 'resolution_m': h,
            'left': 0.0, 'top': top, 'width': width_cells,
            'height': height_cells, 'strip_width_m': float(width_m),
            'n_strips': int(n_strips), 'strip_length_m': float(length_m)}
