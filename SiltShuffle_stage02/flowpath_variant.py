"""Exploratory closure-structure check: flow-path (streamtube) normalization.

The Stage 02 closure normalizes S on the whole platform, so every cell at the
same distance receives the same S. That is equivalent to a contour-averaged
mass balance (concentration uniform along each iso-distance line).

This module computes an alternative for comparison only. Cells are grouped by
the bank station (fixed arc length along each ring) that holds their nearest
boundary segment; each group is a straight-ray streamtube from the bank to the
medial axis. S is then normalized within each tube:

    S_tube(d) = A_tube(distance > d) / A_tube

For parallel strips both normalizations coincide. For branching geometry they
differ, so the comparison shows how much the planned result depends on the
closure structure. It is not a replacement for the planned closure.
"""
from __future__ import annotations

import numpy as np

from supply_closure import exceedance_fraction


def segment_ring_ids(polygon):
    """Ring index (0 = exterior) for each nonzero segment, in boundary_segments order."""
    ids = []
    for ring_id, ring in enumerate([polygon.exterior, *polygon.interiors]):
        xy = np.asarray(ring.coords, dtype=np.float64)[:, :2]
        keep = np.any(xy[:-1] != xy[1:], axis=1)
        ids.extend([ring_id] * int(keep.sum()))
    return np.asarray(ids, dtype=np.int64)


def bank_stations(polygon, segments, station_length_m):
    """Station id per segment from cumulative arc length of its midpoint along its ring."""
    rings = segment_ring_ids(polygon)
    if rings.size != len(segments):
        raise RuntimeError('Segment/ring bookkeeping mismatch with Stage 01 boundary_segments.')
    lengths = np.array([s.length for s in segments])
    stations = np.empty(len(segments), dtype=np.int64)
    offset = 0
    for ring_id in np.unique(rings):
        idx = np.flatnonzero(rings == ring_id)
        cum = np.cumsum(lengths[idx]) - 0.5 * lengths[idx]
        local = np.floor(cum / station_length_m).astype(np.int64)
        stations[idx] = offset + local
        offset += int(local.max()) + 1
    return stations


def flowpath_exceedance(distance, valid, nearest_segment, stations):
    """S normalized within each bank-station streamtube; NaN outside the platform."""
    s = np.full(distance.shape, np.nan, dtype=np.float64)
    cell_station = stations[nearest_segment[valid]]
    d = distance[valid]
    out = np.empty(d.size, dtype=np.float64)
    order = np.argsort(cell_station, kind='stable')
    bounds = np.flatnonzero(np.diff(cell_station[order])) + 1
    for group in np.split(order, bounds):
        out[group] = exceedance_fraction(d[group])
    s[valid] = out
    tube_cells = np.bincount(cell_station)
    return s, {'n_tubes': int(np.count_nonzero(tube_cells)),
               'median_tube_cells': float(np.median(tube_cells[tube_cells > 0])),
               'min_tube_cells': int(tube_cells[tube_cells > 0].min())}
