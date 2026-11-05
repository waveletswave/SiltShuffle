"""Read vector metadata and geometry without changing source data or semantics."""

from collections import Counter
import math
from pathlib import Path

import fiona
from pyproj import CRS
from shapely.geometry import shape
from shapely.ops import transform
from shapely.validation import explain_validity


def _safe(value):
    if value is None or isinstance(value, (str, bool, int)):
        return value
    if isinstance(value, float):
        return value if math.isfinite(value) else None
    if isinstance(value, dict) or hasattr(value, "items"):
        return {str(k): _safe(v) for k, v in value.items()}
    if isinstance(value, (tuple, list)):
        return [_safe(v) for v in value]
    return str(value)


def _parts_and_holes(geom):
    if geom.is_empty:
        return 0, 0
    if hasattr(geom, "geoms"):
        totals = [_parts_and_holes(g) for g in geom.geoms]
        return sum(p for p, _ in totals), sum(h for _, h in totals)
    return 1, len(geom.interiors) if geom.geom_type == "Polygon" else 0


def audit_vector(path, root):
    """Return JSON-safe audit record and unchanged Shapely geometries in native CRS.

    Areas and lengths are sums over successfully measured features, not union
    measurements. Length includes polygon perimeters; it is not channel length.
    Invalid geometries are reported and excluded from metric sums.
    """
    path, root = Path(path), Path(root)
    try:
        relative = str(path.relative_to(root))
    except ValueError:
        relative = str(path)
    files = {p.name.lower(): p.name for p in path.parent.iterdir() if p.is_file()}
    sidecars = {
        ext: files.get((path.stem + ext).lower())
        for ext in (".shp", ".shx", ".dbf", ".prj")
    }
    rec = {
        "path": relative, "sidecars": sidecars,
        "missing_sidecars": [ext for ext, name in sidecars.items() if name is None],
        "feature_count": 0, "null_count": 0, "empty_count": 0,
        "invalid_count": 0, "feature_error_count": 0,
        "metric_error_count": 0, "metric_feature_count": 0,
        "part_count": 0, "hole_count": 0, "geometry_types": {},
        "attribute_examples": [], "invalid_examples": [], "error_examples": [],
        "crs": None, "crs_wkt": None, "epsg": None, "axis_units": [],
        "sum_feature_area_m2": None, "sum_feature_length_m": None,
        "metric_note": "Sums may double-count overlaps; length includes polygon perimeters. "
                       "Invalid and failed geometries are excluded. No channel/platform role assigned.",
    }
    geoms, kinds = [], Counter()
    with fiona.open(path, "r") as src:
        rec["driver"], rec["schema"] = src.driver, _safe(dict(src.schema))
        try:
            rec["declared_feature_count"] = len(src)
            rec["bounds"] = _safe(list(src.bounds))
        except Exception as exc:
            rec["metadata_warning"] = str(exc)
        scales = None
        if src.crs_wkt or src.crs:
            try:
                crs = CRS.from_user_input(src.crs_wkt or src.crs)
                rec.update(crs=crs.to_string(), crs_wkt=crs.to_wkt(), epsg=crs.to_epsg())
                rec["axis_units"] = [{"name": a.name, "unit": a.unit_name,
                                      "to_si": a.unit_conversion_factor}
                                     for a in crs.axis_info]
                axes = crs.axis_info[:2]
                if crs.is_projected and len(axes) == 2 and all(
                    a.unit_name and a.unit_name.lower() not in ("unknown", "degree", "radian")
                    and math.isfinite(a.unit_conversion_factor) and a.unit_conversion_factor > 0
                    for a in axes
                ):
                    scales = [a.unit_conversion_factor for a in axes]
                    rec["sum_feature_area_m2"] = rec["sum_feature_length_m"] = 0.0
                else:
                    rec["metric_unavailable_reason"] = "Requires a projected CRS with known linear axis units."
            except Exception as exc:
                rec["crs_error"] = str(exc)
        else:
            rec["metric_unavailable_reason"] = "Source CRS is missing; no CRS assumed."
        for index, feat in enumerate(src):
            rec["feature_count"] += 1
            try:
                if len(rec["attribute_examples"]) < 3:
                    rec["attribute_examples"].append(_safe(dict(feat["properties"])))
                if feat["geometry"] is None:
                    rec["null_count"] += 1
                    continue
                geom = shape(feat["geometry"])
                kinds[geom.geom_type] += 1
                if geom.is_empty:
                    rec["empty_count"] += 1
                    continue
                geoms.append(geom)
                parts, holes = _parts_and_holes(geom)
                rec["part_count"] += parts
                rec["hole_count"] += holes
                if not geom.is_valid:
                    rec["invalid_count"] += 1
                    if len(rec["invalid_examples"]) < 5:
                        rec["invalid_examples"].append({"index": index, "reason": explain_validity(geom)})
                    continue
                if scales:
                    try:
                        sx, sy = scales
                        metric = transform(lambda x, y, z=None: (x * sx, y * sy), geom)
                        area, length = metric.area, metric.length
                        if not (math.isfinite(area) and math.isfinite(length)):
                            raise ValueError("Non-finite geometry metric")
                        rec["sum_feature_area_m2"] += area
                        rec["sum_feature_length_m"] += length
                        rec["metric_feature_count"] += 1
                    except Exception as exc:
                        rec["metric_error_count"] += 1
                        if len(rec["error_examples"]) < 5:
                            rec["error_examples"].append({"index": index, "metric_error": str(exc)})
            except Exception as exc:
                rec["feature_error_count"] += 1
                if len(rec["error_examples"]) < 5:
                    rec["error_examples"].append({"index": index, "error": str(exc)})
    rec["geometry_types"] = dict(kinds)
    return _safe(rec), geoms
