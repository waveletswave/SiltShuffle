"""Stage 02 sediment-supply closure on one fixed platform.

    S(d) = A(distance > d) / A_platform      strict exceedance; equal d share S
    q    = S(d) ** Lambda                     normalized suspended concentration

Areas are equal-cell, centre-sampled approximations on a regular grid, so
A_platform is the sampled support area (valid cells x cell area). S is
normalized on the same platform on which low-supply patches are evaluated.

Two consequences of this closure do not depend on platform geometry:
    area fraction with q < q*  = q* ** (1 / Lambda)   (to within one cell / ties)
    platform-mean q            = 1 / (Lambda + 1)      (to within O(1/N))
They are reported as numerical checks, not as findings. Geometry enters
through the distances at which thresholds are crossed and through the
spatial arrangement (connectivity, size, depth) of low-supply cells.

q is a model index under stated assumptions. It is not measured deposition,
accretion or suspended-sediment concentration.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import ndimage

STRUCTURES = {
    4: ndimage.generate_binary_structure(2, 1),
    8: np.ones((3, 3), dtype=bool),
}


def exceedance_fraction(values):
    """Return S_i = #(v > v_i) / N for a 1-D array of finite values.

    Strict inequality: equal values receive identical S. The largest value
    has S = 0; the smallest value has S = 1 - (ties at the minimum) / N.
    """
    v = np.asarray(values, dtype=np.float64)
    if v.ndim != 1:
        raise ValueError('values must be one-dimensional')
    if not np.all(np.isfinite(v)):
        raise ValueError('values must be finite')
    n = v.size
    if n == 0:
        return np.empty(0, dtype=np.float64)
    ordered = np.sort(v)
    return (n - np.searchsorted(ordered, v, side='right')) / n


def exceedance_grid(distance, valid):
    """S on a grid; NaN outside the valid platform mask."""
    distance = np.asarray(distance, dtype=np.float64)
    valid = np.asarray(valid, dtype=bool)
    if distance.shape != valid.shape:
        raise ValueError('distance and valid must share a shape')
    s = np.full(distance.shape, np.nan, dtype=np.float64)
    s[valid] = exceedance_fraction(distance[valid])
    return s


def exceedance_curve(distances, d_grid):
    """Fraction of sampled platform area with distance strictly greater than d."""
    v = np.sort(np.asarray(distances, dtype=np.float64))
    d_grid = np.asarray(d_grid, dtype=np.float64)
    return (v.size - np.searchsorted(v, d_grid, side='right')) / v.size


def supply_index(s, lam):
    """q = S ** Lambda for Lambda > 0; NaN is preserved."""
    if not (isinstance(lam, (int, float)) and math.isfinite(lam) and lam > 0):
        raise ValueError('Lambda must be a finite positive number')
    return np.power(s, float(lam))


def threshold_exceedance(q_star, lam):
    """S value below which q < q*:  s* = q* ** (1 / Lambda)."""
    if not 0 < q_star < 1:
        raise ValueError('q* must lie strictly between 0 and 1')
    return q_star ** (1.0 / lam)


def patch_labels(mask, connectivity):
    if connectivity not in STRUCTURES:
        raise ValueError('connectivity must be 4 or 8')
    return ndimage.label(np.asarray(mask, dtype=bool), structure=STRUCTURES[connectivity])


def patch_metrics(mask, resolution, connectivity, min_area_m2=100.0):
    """Connected-patch summary of a boolean low-supply mask.

    effective_mesh_m2 is sum(a_i^2) / sum(a_i): the expected area of the patch
    containing a randomly chosen low-supply cell (Jaeger 2000 effective mesh,
    normalized by the low-supply area instead of the reporting area).
    """
    labels, count = patch_labels(mask, connectivity)
    cell = float(resolution) ** 2
    areas = np.sort(np.bincount(labels.ravel())[1:] * cell)[::-1] if count else np.empty(0)
    total = float(areas.sum())
    return labels, {
        'connectivity': connectivity,
        'n_patches': int(count),
        f'n_patches_ge_{min_area_m2:g}m2': int(np.count_nonzero(areas >= min_area_m2)),
        'largest_patch_m2': float(areas[0]) if count else 0.0,
        'second_patch_m2': float(areas[1]) if count > 1 else 0.0,
        'largest_patch_fraction': float(areas[0] / total) if count else None,
        'effective_mesh_m2': float((areas ** 2).sum() / total) if count else 0.0,
    }


def low_supply_metrics(distance, valid, resolution, lam, q_star, connectivity, s=None):
    """All closure metrics for one grid, Lambda, threshold and connectivity.

    d_star_m is the smallest sampled distance among low-supply cells; every
    sampled cell with q >= q* is closer than that. depth = d - d_star is the
    distance from a low-supply cell to the q = q* contour (exact for a
    Euclidean distance field, approximated here at cell centres).
    """
    valid = np.asarray(valid, dtype=bool)
    if s is None:
        s = exceedance_grid(distance, valid)
    q = supply_index(s, lam)
    s_star = threshold_exceedance(q_star, lam)
    low = valid & (q < q_star)
    n = int(np.count_nonzero(valid))
    d_valid = distance[valid]
    d_low = distance[low]
    labels, patches = patch_metrics(low, resolution, connectivity)
    cell = float(resolution) ** 2
    row = {
        'resolution_m': float(resolution),
        'lambda': float(lam),
        'q_star': float(q_star),
        's_star': s_star,
        'valid_cells': n,
        'platform_area_m2': n * cell,
        'low_cells': int(d_low.size),
        'low_area_m2': d_low.size * cell,
        'low_fraction': d_low.size / n if n else None,
        'low_fraction_expected': s_star,
        'mean_q': float(np.nanmean(q[valid])) if n else None,
        'mean_q_expected': 1.0 / (lam + 1.0),
        'mean_distance_m': float(d_valid.mean()) if n else None,
        'd_star_m': float(d_low.min()) if d_low.size else None,
        'd_supplied_max_m': float(distance[valid & ~low].max()) if n > d_low.size else None,
        'd_max_m': float(d_valid.max()) if n else None,
    }
    if d_low.size:
        row['depth_max_m'] = row['d_max_m'] - row['d_star_m']
        row['depth_mean_m'] = float(d_low.mean()) - row['d_star_m']
    else:
        row['depth_max_m'] = row['depth_mean_m'] = None
    row.update(patches)
    return row, q, low, labels
