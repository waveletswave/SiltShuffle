"""Independently check the distance grids at C and throughout the northern DEM coverage."""
import argparse
from pathlib import Path
import sys

import numpy as np
import rasterio
from rasterio.features import rasterize
from rasterio.windows import Window, from_bounds
from scipy.spatial import cKDTree
import shapely
from shapely.geometry import box
from shapely.strtree import STRtree

DEM = 'results/regional_levees/north_inlet_platform_relief.tif'
WIDTHS = (3, 4, 5)
MIDPOINT_TOL_M = .00006  # float32 rounding of metre distances
PIXEL = .5
SUBSEGMENT = .25


def sampling_windows(ds, edge):
    for r in range(0, ds.height, edge):
        for c in range(0, ds.width, edge):
            yield Window(c, r, min(edge, ds.width-c), min(edge, ds.height-r))


def checked_pixels(path, dem, original, regional):
    """Check the mask and arithmetic everywhere; save spatially stratified sites and extrema."""
    rng = np.random.default_rng(112426 + int(regional))
    probes = {}
    extrema = [None] * 4
    negative = np.zeros(2, np.int64)
    positive = np.zeros(2, np.int64)
    total = 0
    with rasterio.open(path) as ds:
        if (ds.count != 5 or ds.crs.to_epsg() != 32617 or ds.res != (PIXEL, PIXEL)
                or ds.nodata != -9999 or ds.dtypes != ('float32',) * 5):
            raise ValueError(f'Unexpected raster schema: {path}')
        if regional:
            if ds.shape != dem.shape or ds.transform != dem.transform:
                raise ValueError('Regional grid does not match the native DEM grid')
        else:
            if (ds.shape != (3200, 3200) or ds.transform !=
                    rasterio.transform.from_origin(668382, 3687455.5, PIXEL, PIXEL)):
                raise ValueError('Test C grid is misregistered')
            expected_land = rasterize([(original, 1)], out_shape=ds.shape, transform=ds.transform).astype(bool)
        for window in sampling_windows(ds, 1024 if regional else 320):
            data = ds.read(window=window)
            if regional:
                surface = dem.read(1, window=window, masked=True)
                keep = ~np.ma.getmaskarray(surface) & np.isfinite(surface.data)
            else:
                keep = expected_land[window.toslices()]
            if not np.array_equal(data != ds.nodata, np.broadcast_to(keep, data.shape)):
                raise ValueError(f'Platform mask mismatch at {window} in {path.name}')
            ids = np.flatnonzero(keep)
            if not ids.size:
                continue
            z = data.reshape(5, -1)[:,ids]
            if np.any(~np.isfinite(z)) or np.any(z[:3] < 0):
                raise ValueError(f'Invalid distance at {window}')
            if not np.allclose(z[3:], np.diff(z[:3],axis=0), atol=MIDPOINT_TOL_M, rtol=0):
                raise ValueError(f'Paired differences inconsistent at {window}')
            total += ids.size
            negative += (z[3:] < -1).sum(axis=1)
            positive += (z[3:] > 1).sum(axis=1)

            def point(i):
                rr, cc = divmod(int(ids[i]), int(window.width))
                x, y = ds.transform * (window.col_off+cc+.5, window.row_off+rr+.5)
                return ((x, y), z[:,i].copy())

            # Uniform conditional on valid cells in each occupied spatial stratum.
            xy, fields = point(int(rng.integers(ids.size)))
            probes[xy] = fields
            for idx, (band, maximum) in enumerate(((3,False),(3,True),(4,False),(4,True))):
                i = int(z[band].argmax() if maximum else z[band].argmin())
                value = float(z[band,i])
                old = extrema[idx]
                if old is None or (value > old[0] if maximum else value < old[0]):
                    extrema[idx] = (value, point(i))
        for _, (xy, fields) in extrema:
            probes[xy] = fields
        if total != (63442205 if regional else 7960147):
            raise ValueError(f'Unexpected original pixel count in {path}: {total}')
        print(f'{path.name}: {total:,} verified cells, {len(probes)} stratified/extreme probes; '
              f'increases >1 m {positive.tolist()}, decreases >1 m {negative.tolist()}', flush=True)
    return probes


def exterior_water_banks(geometry, frame):
    """Boundary touching external water, found through an independent complement operation."""
    water = [p for p in shapely.get_parts(frame.difference(geometry)) if p.exterior.intersects(frame.boundary)]
    if len(water) != 1:
        raise ValueError('Could not identify a unique external water component')
    return shapely.get_rings(water[0])[1:]


def original_segments(rings):
    line = shapely.segmentize(rings, SUBSEGMENT)
    coords, ids = shapely.get_coordinates(line, return_index=True)
    valid = (ids[1:] == ids[:-1]) & np.any(coords[1:] != coords[:-1], axis=1)
    return coords[:-1][valid], coords[1:][valid]


def wet_tree(rings):
    # Partition long edges to keep the spatial queries local.
    chunks = []
    for ring in rings:
        xy = shapely.get_coordinates(ring)
        for i in range(0, len(xy)-1, 32):
            chunks.append(shapely.LineString(xy[i:i+33]))
    return STRtree(chunks)


def check_nearest(probes, clean, scenarios, frame):
    xy = np.array(list(probes))
    values = np.array(list(probes.values()))
    a, b = original_segments(exterior_water_banks(clean,frame))
    mid = (a+b)*.5
    tree = cKDTree(mid, leafsize=48)
    radius = values[:,:3].max(axis=1).astype(float) + 2
    near = tree.query_ball_point(xy, radius, return_sorted=False)
    # An alleged distance that is too small fails if the disk lacks any eligible site.
    # The extra 2 m exceeds the 0.125 m distance bound between each point and its segment midpoint.
    indices = np.unique(np.concatenate(near)).astype(np.int64)
    if not len(indices):
        raise ValueError('No source segments around the regional probes')
    points = shapely.points(mid[indices])
    for band, (w, surface) in enumerate(scenarios.items()):
        eligible = np.zeros(len(mid), dtype=bool)
        wet = wet_tree(exterior_water_banks(surface, frame))
        for i in range(0, len(points), 40_000):
            pair = wet.query(points[i:i+40_000], predicate='dwithin', distance=.5)
            eligible[indices[i+np.unique(pair[0])]] = True
        midpoint_error = 0.
        continuous_gap = 0.
        for sample, nearby, obs in zip(xy, near, values, strict=True):
            local = np.asarray(nearby, dtype=np.int64)
            selected = local[eligible[local]]
            if not len(selected):
                raise ValueError(f'No eligible {w} m source near {sample}')
            midpoint_dist = np.linalg.norm(mid[selected] - sample,axis=1).min()
            error = float(abs(midpoint_dist - obs[band]))
            # Independent direct projection onto every nearby retained segment.
            vec = b[selected]-a[selected]
            frac = np.clip(np.einsum('ij,ij->i',sample-a[selected],vec)/np.einsum('ij,ij->i',vec,vec),0.,1.)
            vector_dist = np.linalg.norm((sample-a[selected])-vec*frac[:,None],axis=1).min()
            gap = float(obs[band] - vector_dist)
            if error > MIDPOINT_TOL_M or gap < -MIDPOINT_TOL_M or gap > SUBSEGMENT/2+MIDPOINT_TOL_M:
                raise ValueError(f'{w} m at {sample}: stored {obs[band]}, independent midpoint {midpoint_dist}, segment {vector_dist}')
            midpoint_error = max(midpoint_error,error)
            continuous_gap = max(continuous_gap,gap)
        print(f'{w} m: max independent midpoint error {midpoint_error:.6f} m; '
              f'max difference from continuous retained lines {continuous_gap:.5f} m', flush=True)


def check_overlap(central, regional):
    # Source geometry and the platform mask differ in scope. Compare corresponding locations
    # in the shared footprint, not unrelated row/column indices from the two rasters.
    total = 0
    maxdiff = np.zeros(3)
    with rasterio.open(central) as close, rasterio.open(regional) as wide:
        win = from_bounds(*close.bounds, transform=wide.transform)
        if any(int(v) != v for v in (win.col_off,win.row_off,win.width,win.height)):
            raise ValueError('C and regional grids are not aligned')
        for tile in sampling_windows(close, 640):
            reg = Window(int(win.col_off+tile.col_off), int(win.row_off+tile.row_off),
                         tile.width,tile.height)
            a = close.read((1,2,3),window=tile)
            b = wide.read((1,2,3),window=reg)
            keep = b[0] != wide.nodata
            if np.any(keep & (a[0] == close.nodata)):
                raise ValueError('Valid regional pixel in C falls outside its original platform')
            if keep.any():
                total += keep.sum()
                maxdiff = np.maximum(maxdiff, np.max(np.abs(a[:,keep]-b[:,keep]),axis=1))
    if total != 7838576 or maxdiff.max() > MIDPOINT_TOL_M:
        raise ValueError(f'C/regional overlap mismatch: {total} pixels, maximum differences {maxdiff}')
    print(f'C/regional overlap: {int(total):,} shared cells; maximum absolute difference '
          f'for 3/4/5 m = {maxdiff.tolist()} m', flush=True)


def verify(repo, central=None, regional=None):
    repo = Path(repo)
    sys.path.insert(0, str(repo / 'scripts/north_inlet_3m_5m/fixed'))
    sys.path.insert(0, str(repo / 'SiltShuffle_stage03'))
    from fixed_pair import read_one, F_GEOM, F_STAGE
    from width_pruning import clean_footprint, width_prune
    original = read_one(repo/F_GEOM,'full_union')
    clean = clean_footprint(original)
    probes = {}
    with rasterio.open(repo/DEM) as dem:
        for path, region in ((central,False),(regional,True)):
            if path:
                checked = checked_pixels(Path(path),dem,original,region)
                for key,value in checked.items():
                    if key in probes and not np.allclose(value, probes[key], rtol=0, atol=MIDPOINT_TOL_M):
                        raise ValueError(f'Overlapping C/regional probe mismatch: {key}')
                    probes[key] = value
    if central and regional:
        check_overlap(central,regional)
    scenarios = {w: width_prune(clean,w,fill_factor=3).platform for w in (3,4)}
    scenarios[5] = read_one(repo/F_STAGE,'pruned_platform_w5m')
    bounds = np.array(original.bounds) + [-20,-20,20,20]
    check_nearest(probes, clean.platform, scenarios, box(*bounds))
    print(f'PASS: independent nearest-bank and whole-grid checks at {len(probes)} unique locations.')


if __name__ == '__main__':
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--repo', required=True, type=Path)
    ap.add_argument('--central', type=Path)
    ap.add_argument('--regional', type=Path)
    args = ap.parse_args()
    if not (args.central or args.regional):
        ap.error('Provide --central, --regional, or both.')
    verify(args.repo, args.central, args.regional)
