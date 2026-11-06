"""Read-only comparisons of source linework with a validated polygon union.

All coordinates must already use a metric projected CRS. Rectangle detection and
coordinate precision changes are diagnostics, not physical bank classification.
"""
from collections import defaultdict

from shapely import normalize, set_precision, union_all
from shapely.geometry import Polygon


PRECISION_GRIDS_M = (0.001, 0.01, 0.1)


def _fraction(numerator, denominator):
    return float(numerator / denominator) if denominator else None


def audit_lines(pairs, full_union):
    """Return JSON-safe diagnostics for ``[(source_fid, LineString), ...]``.

    ``full_union`` must be a nonempty, valid Polygon or MultiPolygon. Source
    geometries are never changed. A frame candidate is a five-coordinate,
    closed, simple, axis-aligned rectangle that strictly surrounds the complete
    polygon union, with no contact between its boundary and the polygon union.
    Excluding candidates is a comparison scenario; geometry alone cannot prove
    that a candidate is artificial or that other lines are channel banks.

    Exact duplicate counts use normalized WKB, so reversal is ignored but extra
    vertices and numerically different coordinates remain distinct. Noded union
    length also removes partial overlaps and repeated segments.
    """
    if (full_union is None or full_union.is_empty or not full_union.is_valid
            or full_union.geom_type not in {"Polygon", "MultiPolygon"}):
        raise ValueError("full_union must be a nonempty valid Polygon or MultiPolygon")
    pairs = [(int(fid), geom) for fid, geom in pairs]
    if len({fid for fid, _ in pairs}) != len(pairs):
        raise ValueError("Source feature IDs must be unique")
    if any(g is None or g.geom_type != "LineString" or g.is_empty or not g.is_valid
           for _, g in pairs):
        raise ValueError("Each source geometry must be a nonempty valid LineString")

    lines = [geom for _, geom in pairs]
    duplicates = defaultdict(list)
    rectangles, frames = [], []
    for fid, geom in pairs:
        duplicates[normalize(geom).wkb].append(fid)
        if geom.is_ring and len(geom.coords) == 5:
            enclosed = Polygon(geom)
            if enclosed.equals(enclosed.envelope):
                surrounds = bool(enclosed.covers(full_union)
                                 and enclosed.boundary.disjoint(full_union))
                rec = {
                    "fid": fid,
                    "bounds": [float(v) for v in geom.bounds],
                    "coordinates": [list(c) for c in geom.coords],
                    "length_m": float(geom.length),
                    "enclosed_area_m2": float(enclosed.area),
                    "strictly_surrounds_full_union": surrounds,
                    "physical_role": "unverified",
                }
                rectangles.append(rec)
                if surrounds:
                    frames.append(rec)
    excluded = {frame["fid"] for frame in frames}
    retained = [g for fid, g in pairs if fid not in excluded]
    unique = union_all(retained)
    boundary = full_union.boundary
    total_retained = float(sum(g.length for g in retained))
    duplicate_groups = [fids for fids in duplicates.values() if len(fids) > 1]
    result = {
        "coordinate_units_assumed": "metres; caller supplies a metric projected CRS",
        "feature_count": len(lines),
        "valid_count": sum(bool(g.is_valid) for g in lines),
        "closed_count": sum(bool(g.is_closed) for g in lines),
        "open_count": sum(not g.is_closed for g in lines),
        "ring_count": sum(bool(g.is_ring) for g in lines),
        "simple_count": sum(bool(g.is_simple) for g in lines),
        "non_simple_count": sum(not g.is_simple for g in lines),
        "vertex_count": sum(len(g.coords) for g in lines),
        "two_vertex_feature_count": sum(len(g.coords) == 2 for g in lines),
        "exact_duplicate_feature_count": sum(len(ids) - 1 for ids in duplicate_groups),
        "exact_duplicate_groups": duplicate_groups,
        "duplicate_definition": "Extra features beyond one representative per normalized-WKB group; direction ignored.",
        "axis_aligned_rectangle_features": rectangles,
        "frame_candidates": frames,
        "excluded_frame_candidate_fids": sorted(excluded),
        "frame_note": "Candidates strictly surround the polygon union. Their exclusion is diagnostic only; artificial origin is not proved by geometry.",
        "sum_length_m": float(sum(g.length for g in lines)),
        "excluded_frame_sum_length_m": float(sum(f["length_m"] for f in frames)),
        "retained_sum_length_m": total_retained,
        "retained_unique_noded_length_m": float(unique.length),
        "retained_sum_minus_unique_length_m": total_retained - float(unique.length),
        "full_union_boundary_length_m": float(boundary.length),
        "exact_coordinate_common_length_m": float(unique.intersection(boundary).length),
        "precision_comparisons": [],
        "precision_note": "Diagnostic only: line and polygon coordinates are separately snapped to each common metric precision grid before overlay. Source geometries are unchanged; snapping is not a bank repair or a positional-accuracy estimate.",
        "interpretation": "Overlap identifies shared boundary linework. It does not establish channel-centerline length, bank identity, hydraulic connectivity, or drainage density.",
    }
    for grid in PRECISION_GRIDS_M:
        snapped_lines = union_all([set_precision(g, grid) for g in retained])
        snapped_boundary = set_precision(full_union, grid).boundary
        common = float(snapped_lines.intersection(snapped_boundary).length)
        result["precision_comparisons"].append({
            "precision_grid_m": grid,
            "retained_unique_line_length_m": float(snapped_lines.length),
            "polygon_union_boundary_length_m": float(snapped_boundary.length),
            "common_length_m": common,
            "line_common_fraction": _fraction(common, snapped_lines.length),
            "boundary_common_fraction": _fraction(common, snapped_boundary.length),
        })
    return result
