"""Stage 03, part 1: remove channels narrower than a width threshold w.

The mapped marsh platform is a set of polygons (islands); channels are the gaps
between and inside them. "Removing channels narrower than w" is a
morphological closing of the platform with a disk of diameter w:

    closed_w = platform.buffer(+w/2).buffer(-w/2)

Closing fills every gap that a disk of diameter w cannot pass through. When a
creek narrows below w somewhere, the wider water upstream of that constriction
is left as an enclosed hole ("trapped remnant"). The rule used here:

* trapped remnants whose maximum inscribed width is < fill_factor * w are
  creek parts that only fluctuate around the threshold: they are filled and
  become platform, as in creek-filling experiments (Sullivan et al. 2019);
* wider trapped water bodies (>= fill_factor * w) are kept as water and listed
  for review; they are usually wide channel reaches behind a narrower reach,
  or features whose role (pond, upland) must be classified separately.

Mapped holes of the original footprint (ponds or upland hammocks inside the
marsh) are never sources and never platform: they are excluded throughout.
Channel roles at the outer footprint edge (open water vs upland) are not
classified here.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import Polygon, MultiPolygon, shape

DEFAULT_QUAD_SEGS = 8
SLIVER_AREA_M2 = 1.0
VALID_EPSG = 32617


def polygon_parts(g):
    """Flatten a geometry into its Polygon parts."""
    if g is None or g.is_empty:
        return []
    if g.geom_type == 'Polygon':
        return [g]
    return [p for child in getattr(g, 'geoms', []) for p in polygon_parts(child)]


def as_multipolygon(parts):
    parts = [p for p in parts if not p.is_empty]
    return MultiPolygon(parts) if parts else MultiPolygon()


# --------------------------------------------------------------------------- loading
def load_source_footprint(source_dir, dataset='marshAreaPolygon'):
    """Read one source shapefile, repair invalid features as Stage 01 does, union.

    Repair: shapely.make_valid(method='linework', keep_collapsed=True), polygon
    parts only. The source directory is opened read-only.
    """
    import fiona
    from pyproj import CRS
    path = Path(source_dir).expanduser() / f'{dataset}.shp'
    with fiona.open(path) as ds:
        crs = CRS.from_user_input(ds.crs_wkt or ds.crs)
        if crs.to_epsg() != VALID_EPSG:
            raise ValueError(f'{path.name}: expected EPSG:{VALID_EPSG}, got {crs.to_string()}')
        geoms = [shape(f.geometry) for f in ds if f.geometry is not None]
    repaired = []
    n_invalid = 0
    for g in geoms:
        if not g.is_valid:
            n_invalid += 1
            g = shapely.make_valid(g, method='linework', keep_collapsed=True)
        repaired.extend(polygon_parts(g))
    union = shapely.union_all(repaired)
    return union, {'mode': 'source_shapefile', 'path': f'{Path(source_dir).name}/{dataset}.shp',
                   'features': len(geoms), 'invalid_repaired': n_invalid}


def load_recovered_footprint(gpkg, layer='full_union'):
    """Read the footprint recovered from the Stage 01 PDF (stand-in data)."""
    import fiona
    from pyproj import CRS
    with fiona.open(gpkg, layer=layer) as ds:
        crs = CRS.from_user_input(ds.crs_wkt or ds.crs)
        if crs.to_epsg() != VALID_EPSG:
            raise ValueError(f'{layer}: expected EPSG:{VALID_EPSG}, got {crs.to_string()}')
        geoms = [shape(f.geometry) for f in ds]
    return shapely.union_all(geoms), {'mode': 'recovered_geometry', 'path': f'{Path(gpkg).name}:{layer}',
                                      'note': 'Recovered from Stage 01 geometry_versions.pdf; '
                                              're-run on the source shapefiles for authoritative numbers.'}


# --------------------------------------------------------------------------- footprint
@dataclass
class Footprint:
    """Cleaned mapped platform.

    platform : islands as mapped (with their holes)
    filled   : islands with holes filled (closing operates on this)
    excluded : mapped holes minus any islands inside them (ponds / hammocks);
               never platform, never a sediment source
    """
    platform: MultiPolygon
    filled: MultiPolygon
    excluded: MultiPolygon
    n_islands: int
    sliver_parts_dropped: int
    sliver_area_dropped_m2: float
    hole_areas_m2: list = field(default_factory=list)


def clean_footprint(union, sliver_area=SLIVER_AREA_M2):
    """Drop sub-square-metre digitizing slivers and separate holes from islands.

    In the North Inlet footprint 34 of the 191 union parts are slivers below
    1 m2 (0.5 m2 in total) that touch real islands; they are not islands.
    """
    parts = polygon_parts(union)
    keep = [p for p in parts if p.area >= sliver_area]
    dropped = [p for p in parts if p.area < sliver_area]
    platform = as_multipolygon(keep)
    filled = as_multipolygon(polygon_parts(shapely.union_all([Polygon(p.exterior) for p in keep])))
    holes = [Polygon(r) for p in keep for r in p.interiors]
    holes = [h for h in holes if h.area > 0]
    excluded = shapely.union_all(holes).difference(platform) if holes else MultiPolygon()
    return Footprint(platform=platform, filled=filled,
                     excluded=as_multipolygon(polygon_parts(excluded)),
                     n_islands=len(keep), sliver_parts_dropped=len(dropped),
                     sliver_area_dropped_m2=float(sum(p.area for p in dropped)),
                     hole_areas_m2=sorted((float(h.area) for h in holes), reverse=True))


# --------------------------------------------------------------------------- pruning
@dataclass
class PrunedNetwork:
    w: float
    platform: MultiPolygon          # pruned platform (excluded areas removed)
    trapped_filled: list            # remnants turned into platform
    trapped_kept: list              # wide trapped water bodies kept as water
    trapped_kept_width_m: list
    fill_factor: float


def inscribed_widths(polys, tolerance=0.05):
    """Diameter of the maximum inscribed circle of each polygon (m)."""
    if not len(polys):
        return np.empty(0)
    arr = np.asarray(polys, dtype=object)
    return 2.0 * shapely.length(shapely.maximum_inscribed_circle(arr, tolerance=tolerance))


def width_prune(fp, w, fill_factor=3.0, quad_segs=DEFAULT_QUAD_SEGS):
    """Platform after removing channels narrower than w (see module docstring)."""
    if w < 0:
        raise ValueError('w must be >= 0')
    if w == 0:
        return PrunedNetwork(0.0, fp.platform, [], [], [], fill_factor)
    closed = fp.filled.buffer(w / 2.0, quad_segs=quad_segs).buffer(-w / 2.0, quad_segs=quad_segs)
    cparts = polygon_parts(closed)
    trapped = [Polygon(r) for p in cparts for r in p.interiors]
    widths = inscribed_widths(trapped)
    narrow = widths < fill_factor * w
    filled_parts = [Polygon(p.exterior) for p in cparts]
    result = shapely.union_all(filled_parts)
    kept = [t for t, n in zip(trapped, narrow) if not n]
    if kept:
        kept_u = shapely.union_all(kept)
        # restore any closed-platform parts lying inside a kept water body
        result = result.difference(kept_u).union(closed.intersection(kept_u))
    if not fp.excluded.is_empty:
        result = result.difference(fp.excluded)
    return PrunedNetwork(float(w), as_multipolygon(polygon_parts(result)),
                         [t for t, n in zip(trapped, narrow) if n], kept,
                         [float(x) for x, n in zip(widths, narrow) if not n], fill_factor)


def count_islands(platform, min_area=100.0):
    return int(sum(1 for p in polygon_parts(platform) if p.area >= min_area))


def network_summary(fp, widths=(0, 2, 5, 10, 20), fill_factor=3.0, island_min_area=100.0):
    """Network-wide effect of each threshold. Returns (rows, pruned dict)."""
    rows, pruned = [], {}
    base_len = fp.platform.length
    base_area = fp.platform.area
    for w in widths:
        pn = width_prune(fp, w, fill_factor=fill_factor)
        pruned[w] = pn
        g = pn.platform
        rows.append({
            'w_m': w,
            'platform_area_km2': g.area / 1e6,
            'area_added_km2': (g.area - base_area) / 1e6,
            'boundary_length_km': g.length / 1e3,
            'boundary_length_pct_of_mapped': 100.0 * g.length / base_len,
            'islands_ge_100m2': count_islands(g, island_min_area),
            'equivalent_density_km_1': g.length / (2.0 * g.area) * 1e3,
            'equivalent_spacing_m': 2.0 * g.area / g.length,
            'trapped_filled_n': len(pn.trapped_filled),
            'trapped_filled_m2': float(sum(t.area for t in pn.trapped_filled)),
            'trapped_kept_n': len(pn.trapped_kept),
            'trapped_kept_m2': float(sum(t.area for t in pn.trapped_kept)),
        })
    return rows, pruned


def removal_classes(fp, pruned):
    """Areas newly removed at each threshold: list of (w_prev, w, geometry)."""
    ws = sorted(pruned)
    out = []
    prev = fp.platform
    for w_prev, w in zip(ws[:-1], ws[1:]):
        new = pruned[w].platform.difference(pruned[w_prev].platform if w_prev else prev)
        out.append((w_prev, w, new))
    return out
