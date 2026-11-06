"""Exact centre-to-vector-boundary distances for a complete mapped polygon.

The output is a geometric diagnostic. A mapped polygon boundary is not
necessarily a tidal-channel bank, and these distances are not deposition.
"""
from __future__ import annotations

from pathlib import Path
import math

import numpy as np
import rasterio
from rasterio.transform import from_origin
from rasterio.windows import Window
from scipy.ndimage import label
import shapely
from pyproj import CRS

NODATA = -9999.0
MAX_GRID_CELLS = 25_000_000


def boundary_segments(polygon):
    """Return nonzero straight segments of every exterior and interior ring."""
    if polygon.geom_type != 'Polygon' or polygon.is_empty or not polygon.is_valid:
        raise ValueError('A nonempty valid Polygon is required; repair/select it explicitly first.')
    pieces = []
    for ring in [polygon.exterior, *polygon.interiors]:
        xy = np.asarray(ring.coords, dtype=np.float64)[:, :2]
        edges = np.stack([xy[:-1], xy[1:]], axis=1)
        edges = edges[np.any(edges[:, 0] != edges[:, 1], axis=1)]
        if len(edges):
            pieces.append(edges)
    if not pieces:
        raise ValueError('Polygon has no nonzero boundary segments.')
    return shapely.linestrings(np.concatenate(pieces, axis=0))


def exact_boundary_distances(x, y, tree):
    """Query exact Euclidean point-to-segment distances, preserving point order."""
    x, y = np.asarray(x, dtype=np.float64), np.asarray(y, dtype=np.float64)
    if x.shape != y.shape:
        raise ValueError('x and y must have identical shapes.')
    if x.ndim != 1:
        raise ValueError('x and y must be one-dimensional arrays.')
    if not np.all(np.isfinite(x)) or not np.all(np.isfinite(y)):
        raise ValueError('Point coordinates must be finite.')
    if not x.size:
        return np.empty(0, dtype=np.float64)
    points = shapely.points(x, y)
    indices, distances = tree.query_nearest(points, all_matches=False, return_distance=True)
    result = np.full(len(points), np.nan, dtype=np.float64)
    result[indices[0]] = distances
    if not np.all(np.isfinite(result)):
        raise RuntimeError('A nearest-boundary query failed to return one finite distance per point.')
    return result


def _component_metrics(mask, resolution):
    metrics = {}
    valid_cells = int(np.count_nonzero(mask))
    for neighbours, structure in [(4, np.array([[0, 1, 0], [1, 1, 1], [0, 1, 0]], dtype=np.uint8)),
                                  (8, np.ones((3, 3), dtype=np.uint8))]:
        labels, count = label(mask, structure=structure)
        metrics[f'components_{neighbours}'] = int(count)
        if neighbours == 4:
            counts = np.bincount(labels.ravel())[1:]
            metrics['smallest_component_4_m2'] = float(counts.min() * resolution ** 2) if counts.size else None
            metrics['largest_4_fraction'] = float(counts.max() / valid_cells) if counts.size else None
    return metrics


def _metric_crs(crs):
    c = CRS.from_user_input(crs)
    if not c.is_projected or len(c.axis_info) < 2:
        raise ValueError('A projected CRS with metre axes is required.')
    if not all(math.isclose(axis.unit_conversion_factor, 1.0, abs_tol=1e-12, rel_tol=0)
               and axis.unit_name.lower() in {'metre', 'meter', 'metres', 'meters'}
               for axis in c.axis_info[:2]):
        raise ValueError('Coordinates must already be in metres; this module does not reproject.')
    return c


def analyze_pilot(polygon, resolutions=(0.5, 1, 2, 5), out_dir=Path('.'), crs='EPSG:32617'):
    """Write diagnostic distance GeoTIFFs and return one metrics row per grid.

    Grids are anchored to integer multiples of resolution in the supplied
    projected metre CRS. Only pixel centres strictly inside the polygon are
    sampled; centres on its boundary and centres in holes are excluded.
    Distances use every source-vector boundary segment without simplification.
    Raster values are float32, while numerical summaries are calculated from
    float64 distances. The reported maximum is a sampled maximum, not the
    continuous-domain maximum. Polygon area is exact to GEOS arithmetic;
    centre-sampled area and distance summaries are numerical approximations.

    Coordinate/nearest queries use bounded row chunks. A whole-grid boolean
    mask is retained for component analysis, with an explicit cell-count guard.
    """
    c = _metric_crs(crs)
    segments = boundary_segments(polygon)
    tree = shapely.STRtree(segments)
    # Prepare a separate geometry to avoid changing even the source object's cache.
    working_polygon = shapely.from_wkb(polygon.wkb)
    shapely.prepare(working_polygon)
    resolutions = [float(h) for h in resolutions]
    if not resolutions or any(not math.isfinite(h) or h <= 0 for h in resolutions):
        raise ValueError('Resolutions must be finite positive values.')
    if len(resolutions) != len(set(resolutions)):
        raise ValueError('Duplicate resolutions would overwrite output files.')
    out_dir = Path(out_dir)
    outputs = [out_dir / f'pilot_boundary_distance_{h:g}m.tif' for h in resolutions]
    if any(p.exists() for p in outputs):
        raise FileExistsError('A requested output already exists; choose a new output directory.')
    xmin, ymin, xmax, ymax = polygon.bounds
    grids = []
    for h in resolutions:
        left, top = math.floor(xmin / h) * h, math.ceil(ymax / h) * h
        width, height = math.ceil((xmax - left) / h), math.ceil((top - ymin) / h)
        if width * height > MAX_GRID_CELLS:
            raise ValueError(f'{h:g} m pilot grid has {width * height:,} cells; select a smaller pilot or coarser grid.')
        grids.append((h, left, top, width, height))
    out_dir.mkdir(parents=True, exist_ok=True)
    rows = []
    for (h, left, top, width, height), output in zip(grids, outputs):
        transform = from_origin(left, top, h, h)
        mask = np.zeros((height, width), dtype=bool)
        sample_chunks = []
        chunk_rows = max(1, min(128, 100_000 // max(1, width)))
        with rasterio.open(output, 'w', driver='GTiff', width=width, height=height,
                           count=1, dtype='float32', crs=c.to_wkt(), transform=transform,
                           nodata=NODATA, compress='deflate', predictor=3, tiled=True,
                           blockxsize=256, blockysize=256) as dst:
            dst.set_band_description(1, 'Distance to mapped polygon boundary at pixel centres')
            dst.set_band_unit(1, 'm')
            dst.update_tags(
                quantity='Euclidean distance to mapped polygon boundary',
                interpretation='Geometric diagnostic; tidal-channel bank meaning unverified; not deposition',
                sampling='Pixel centres strictly inside complete selected Polygon; holes excluded',
                boundary='All exterior and interior vector-ring segments; no simplification',
                distance_method='Exact Shapely STRtree nearest line-segment query',
                grid_anchor='Origin coordinates are integer multiples of resolution in the projected CRS',
                source_geometry_modified='false',
                summary_precision='float64; stored raster values float32',
                maximum_caveat='Maximum among sampled centres; not the continuous-domain maximum',
            )
            x = left + (np.arange(width, dtype=np.float64) + 0.5) * h
            for start in range(0, height, chunk_rows):
                stop = min(height, start + chunk_rows)
                y = top - (np.arange(start, stop, dtype=np.float64) + 0.5) * h
                xx, yy = np.meshgrid(x, y)
                selected = shapely.contains_xy(working_polygon, xx, yy)
                mask[start:stop] = selected
                values = exact_boundary_distances(xx[selected], yy[selected], tree)
                if values.size:
                    sample_chunks.append(values)
                block = np.full(selected.shape, NODATA, dtype=np.float32)
                block[selected] = values.astype(np.float32)
                dst.write(block, 1, window=Window(0, start, width, stop - start))
        distances = np.concatenate(sample_chunks) if sample_chunks else np.empty(0, dtype=np.float64)
        count = int(distances.size)
        area = count * h * h
        metrics = {
            'resolution_m': h,
            'valid_cells': count,
            'raster_area_m2': float(area),
            'vector_area_m2': float(polygon.area),
            'area_error_percent': float(100 * (area / polygon.area - 1)),
            'mean_m': float(distances.mean()) if count else None,
            'p50_m': float(np.quantile(distances, .50)) if count else None,
            'p90_m': float(np.quantile(distances, .90)) if count else None,
            'p95_m': float(np.quantile(distances, .95)) if count else None,
            'max_sampled_m': float(distances.max()) if count else None,
            'output_file': output.name,
            'grid_width': width,
            'grid_height': height,
            'grid_left': left,
            'grid_top': top,
            'quantity': 'distance_to_mapped_polygon_boundary',
            'maximum_is_sampled': True,
        }
        metrics.update(_component_metrics(mask, h))
        rows.append(metrics)
    return rows
