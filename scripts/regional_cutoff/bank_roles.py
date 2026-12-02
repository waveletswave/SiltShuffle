"""Classify mapped exterior banks under the three North Inlet channel-width rules."""
from pathlib import Path
import sys

import numpy as np
import shapely
from shapely.geometry import box


WIDTH_BITS = {3: 4, 4: 2, 5: 1}
SOUTH_LIMIT = 3683800.0


def _repo_modules(repo):
    repo = Path(repo).resolve()
    for path in (repo / "scripts/north_inlet_3m_5m/fixed", repo / "SiltShuffle_stage03"):
        if str(path) not in sys.path:
            sys.path.insert(0, str(path))
    import fixed_pair
    import width_pruning
    return fixed_pair, width_pruning


def prepare_network(repo):
    """Prune at regional scale; keep the archived 5 m result for direct comparison."""
    fixed, pruning = _repo_modules(repo)
    repo = Path(repo)
    original = fixed.read_one(repo / fixed.F_GEOM, "full_union")
    footprint = pruning.clean_footprint(original)
    scenarios = {w: pruning.width_prune(footprint, w, fill_factor=3.0).platform for w in (3, 4)}
    scenarios[5] = fixed.read_one(repo / fixed.F_STAGE, "pruned_platform_w5m")
    return original, scenarios


def classify_banks(repo, original, scenarios, bounds):
    """Return original shoreline fragments and a per-fragment 3/4/5 membership bitmask.

    Bounds are xmin, ymin, xmax, ymax in EPSG:32617. The original bank population
    matches the fixed-platform analysis: cleaned, exterior-connected water edges
    only. A fragment (at most 0.25 m) matches a scenario when its midpoint lies
    within 0.5 m of a scenario exterior edge. Both original and scenario edges
    are extracted at full extent, before either is clipped to the reporting area.
    """
    fixed, pruning = _repo_modules(repo)
    left, bottom, right, top = bounds
    bottom = max(bottom, SOUTH_LIMIT)
    if not (np.all(np.isfinite(bounds)) and left < right and bottom < top):
        raise ValueError("The reporting bounds must contain area north of the South cutoff.")
    region = box(left, bottom, right, top)
    # The cleaned footprint excludes digitizing slivers, as in fixed_pair.run.
    original_edges = fixed.outer_edges(pruning.clean_footprint(original).platform)
    fragments = fixed.segments(original_edges.intersection(region), step=fixed.SEGMENT)
    midpoints = fragments.mean(axis=1)
    codes = np.zeros(len(fragments), dtype=np.uint8)
    if len(codes):
        # Edges just outside the reporting bounds can match an original bank.
        search = region.buffer(2 * fixed.MATCH)
        for width, bit in WIDTH_BITS.items():
            edges = fixed.outer_edges(scenarios[width])
            hits = fixed.bank_hits(midpoints, edges, search)
            codes[hits] |= bit
    return fragments, codes


def merged_paths(fragments, codes):
    """Group touching equal-role fragments into paths for vector PDF rendering.

    Codes may include a separate no-data value assigned by the caller. Equal
    endpoints are required to join two fragments; masking must never bridge
    shoreline gaps. Simplification at 1e-8 m removes roundoff-scale deviations
    along segmentized straight edges while preserving mapped bends and endpoints.
    """
    codes = np.asarray(codes)
    if len(fragments) != len(codes):
        raise ValueError("Each shoreline fragment requires one class.")
    grouped = {}
    if not len(fragments):
        return grouped
    touching = np.all(fragments[:-1, 1] == fragments[1:, 0], axis=1)
    breaks = np.flatnonzero(~touching | (codes[:-1] != codes[1:])) + 1
    starts = np.r_[0, breaks]
    stops = np.r_[breaks, len(codes)]
    for start, stop in zip(starts, stops):
        xy = np.vstack((fragments[start:stop, 0], fragments[stop - 1, 1]))
        if len(xy) > 2:
            line = shapely.simplify(shapely.LineString(xy), 1e-8, preserve_topology=False)
            xy = shapely.get_coordinates(line)
        grouped.setdefault(int(codes[start]), []).append(xy)
    return grouped
