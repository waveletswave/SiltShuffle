"""Rebuild the North Inlet C/N reach sample and its paired 3 m and 5 m bank measurements."""
import argparse
import csv
import sys
from pathlib import Path

import fiona
import numpy as np
import rasterio
import shapely
from rasterio.windows import Window
from shapely.geometry import LineString, Polygon, shape
from shapely.strtree import STRtree


WINDOW_CENTRES = {'C': (669181.8, 3686655.5), 'N': (668900.0, 3690300.0)}
ILLUSTRATED_BANKS = np.array([[668785.90015294, 3687181.48418834],
                              [669040.27512892, 3686559.66351482]])
# Selection order matters for a spatially separated sample. Width bounds are [lo, hi).
WIDTH_QUOTAS = [(4, 6, 5), (0, 3, 2), (3, 4, 2), (6, 10, 2), (10, 20, 2)]
OFFSETS = np.arange(-15, 15.1, 5)
INLAND = np.arange(1.0, 20.01, 0.5)
ACROSS = np.arange(0.5, 41.0, 0.5)
ARC_MIDPOINTS = np.arange(-14.95, 15.0, 0.1)
WIDTHS = (3, 5)


def read_features(path, layer):
    with fiona.open(path, layer=layer) as source:
        if source.crs.to_epsg() != 32617:
            raise ValueError(f'{path.name} / {layer} has unexpected CRS {source.crs}')
        return [(int(f.id), shape(f.geometry), dict(f.properties)) for f in source]


def single_geometry(path, layer):
    features = read_features(path, layer)
    if len(features) != 1:
        raise ValueError(f'Expected one full-footprint feature in {layer}')
    return features[0][1]


def bank_index(rings):
    segments, parents = [], []
    for i, ring in enumerate(rings):
        coords = np.asarray(ring.coords)
        for start in range(0, len(coords)-1, 40):
            segments.append(LineString(coords[start:start+41]))
            parents.append(i)
    return STRtree(segments), np.array(parents)


def ring_xy(ring, distances):
    along = np.mod(distances, ring.length)
    return shapely.get_coordinates(shapely.line_interpolate_point(ring, along))


def examine_bank(edge, edge_index, edge_tree, rings, tree, parents, platform):
    mid = edge.interpolate(0.5, normalized=True)
    ring = rings[parents[tree.nearest(mid)]]
    if ring.length < 100:
        return None
    centre = ring.project(mid)
    stations = centre + OFFSETS
    xy = ring_xy(ring, stations)
    chord = ring_xy(ring, stations+2) - ring_xy(ring, stations-2)
    lengths = np.linalg.norm(chord, axis=1)
    if np.any(lengths < 0.2):
        return None
    normals = np.column_stack((-chord[:, 1], chord[:, 0])) / lengths[:, None]
    plus = xy + normals
    minus = xy - normals
    plus_land = shapely.contains_xy(platform, plus[:, 0], plus[:, 1])
    minus_land = shapely.contains_xy(platform, minus[:, 0], minus[:, 1])
    if not np.all(plus_land != minus_land):
        return None
    normals[~plus_land] *= -1
    inland_xy = xy[:, None, :] + normals[:, None, :]*INLAND[None, :, None]
    if not shapely.contains_xy(platform, inland_xy[:, :, 0], inland_xy[:, :, 1]).all():
        return None
    # Prevent turns around tips and junctions from switching the selected segment.
    if np.any(edge_tree.nearest(shapely.points(xy)) != edge_index):
        return None
    across_xy = xy[:, None, :] - normals[:, None, :]*ACROSS[None, :, None]
    hits = shapely.contains_xy(platform, across_xy[:, :, 0], across_xy[:, :, 1])
    first_hits = hits.argmax(axis=1)
    if not hits.any(axis=1).all() or np.any(first_hits < 2):
        return None
    for profile, first in zip(hits, first_hits):
        if first + 3 > len(ACROSS) or not profile[first:first+3].all():
            return None
    return {
        'centre': xy[3],
        'gap': ACROSS[first_hits[3]] - 0.25,
        'inland': inland_xy,
        'bank': ring_xy(ring, centre + ARC_MIDPOINTS),
    }


def near_illustration(xy, limit):
    return np.min(np.linalg.norm(ILLUSTRATED_BANKS-xy, axis=1)) < limit


def select_reaches(gpkg, platform):
    rings = [p.exterior for p in platform.geoms]
    bank_tree, parents = bank_index(rings)
    rng = np.random.default_rng(20261123)
    selected = []
    for area, window_centre in WINDOW_CENTRES.items():
        features = sorted(read_features(gpkg, 'centerlines_'+area), key=lambda f: f[0])
        edge_tree = STRtree([f[1] for f in features])
        eligible = []
        for idx, (fid, line, props) in enumerate(features):
            width = props['width_median_m']
            if not props['in_window'] or line.length < 40 or width is None or not 0 < width < 20:
                continue
            mid = np.asarray(line.interpolate(0.5, normalized=True).coords)[0]
            if np.any(np.abs(mid-window_centre) > 775) or near_illustration(mid, 210):
                continue
            eligible.append((idx, fid, line, width))
        order = rng.permutation(len(eligible))
        for lo, hi, quota in WIDTH_QUOTAS:
            count = 0
            for pos in order:
                edge_id, fid, line, width = eligible[pos]
                if not lo <= width < hi:
                    continue
                bank = examine_bank(line, edge_id, edge_tree, rings, bank_tree, parents, platform)
                if bank is None or near_illustration(bank['centre'], 200):
                    continue
                endpoints = {line.coords[0], line.coords[-1]}
                if any(np.linalg.norm(bank['centre']-r['centre']) < 200
                       or (area == r['area'] and endpoints & r['endpoints'])
                       for r in selected):
                    continue
                bank.update(reach=f'{area}{fid:03}', area=area, width=width, endpoints=endpoints)
                selected.append(bank)
                count += 1
                if count == quota:
                    break
    return sorted(selected, key=lambda r: (r['area'], r['width']))


def profile_counts(dem, platform, xy):
    # Recreate the original platform mask on the *native* raw DEM at sampled cell centres.
    rows, cols = rasterio.transform.rowcol(dem.transform, xy[:, :, 0].ravel(), xy[:, :, 1].ravel())
    rows, cols = np.asarray(rows), np.asarray(cols)
    window = Window(cols.min(), rows.min(), np.ptp(cols)+1, np.ptp(rows)+1)
    raw = dem.read(1, window=window, masked=True).filled(np.nan)
    elevations = raw[rows-rows.min(), cols-cols.min()]
    xs, ys = rasterio.transform.xy(dem.transform, rows, cols)
    elevations[~shapely.contains_xy(platform, xs, ys)] = np.nan
    elevations = elevations.reshape(len(OFFSETS), len(INLAND))
    complete = np.isfinite(elevations).all(axis=1)
    valid = elevations[complete]
    contrasts = np.median(valid[:, INLAND <= 5], axis=1) - np.median(valid[:, INLAND >= 10], axis=1)
    return int(complete.sum()), int(np.count_nonzero(contrasts > 0))


def morphology(observations_path):
    allowed = {'no clear ridge', 'clear candidate ridge', 'indeterminate'}
    result = {}
    with observations_path.open(newline='') as f:
        for r in csv.DictReader(f):
            first, second = r['classification'], r['second_classification']
            if r['reach'] in result or not {first, second} <= allowed:
                raise ValueError(f'Invalid or repeated terrain observation at {r["reach"]}')
            result[r['reach']] = first if first == second else 'readings differ'
    return result


def retained_fractions(platform, reaches):
    # A shell inside a larger shell's hole cannot supply exterior-connected water.
    filled = shapely.union_all([Polygon(p.exterior) for p in shapely.get_parts(platform)])
    tree, _ = bank_index([p.exterior for p in shapely.get_parts(filled)])
    fractions = []
    for reach in reaches:
        _, distances = tree.query_nearest(shapely.points(reach['bank']), return_distance=True,
                                          all_matches=False)
        if distances.size != 300:
            raise ValueError(f'Incomplete arc sampling for {reach["reach"]}')
        fractions.append(float(np.mean(distances <= 0.5)))
    return fractions


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--repo', required=True, type=Path)
    parser.add_argument('--out', required=True, type=Path)
    args = parser.parse_args()
    repo = args.repo.resolve()
    sys.path.insert(0, str(repo / 'SiltShuffle_stage03'))
    import width_pruning

    original = single_geometry(repo / 'results/01_geometry_review/derived_geometry.gpkg', 'full_union')
    stage03 = repo / 'results/03_width_vs_order_20261120/stage03_network_definition.gpkg'
    footprint = width_pruning.clean_footprint(original)
    shapely.prepare(footprint.platform)
    reaches = select_reaches(stage03, footprint.platform)
    readings = morphology(Path(__file__).with_name('frozen_terrain_readings.csv'))
    if {r['reach'] for r in reaches} != set(readings):
        raise ValueError('Re-selected bank IDs differ from the historical width-blinded sample.')
    rows = []
    with rasterio.open(repo / 'data/raw/SC_DEM_2022_0_5m_TB.tif') as dem:
        if dem.crs.to_epsg() != 32617 or dem.res != (0.5, 0.5):
            raise ValueError('Bank profiles require the native 0.5 m EPSG:32617 DEM.')
        for r in reaches:
            complete, positive = profile_counts(dem, original, r['inland'])
            rows.append(dict(reach=r['reach'], area=r['area'], central_bank_e_m=r['centre'][0],
                             central_bank_n_m=r['centre'][1], segment_median_width_m=r['width'],
                             central_normal_gap_m=r['gap'], morphology=readings[r['reach']],
                             complete_DEM_profiles=complete, positive_profiles=positive))
    for width in WIDTHS:
        pruned = width_pruning.width_prune(footprint, width, fill_factor=3).platform
        if width == 5:
            stored = single_geometry(stage03, 'pruned_platform_w5m')
            if not shapely.equals_exact(pruned, stored, 0, normalize=True) and not pruned.equals(stored):
                raise ValueError('Rebuilt 5 m geometry differs from the saved Stage 03 layer.')
            pruned = stored
        fractions = retained_fractions(pruned, reaches)
        for row, fraction in zip(rows, fractions):
            row[f'candidate_bank_fraction_w{width}'] = fraction

    args.out.mkdir(parents=True, exist_ok=True)
    out_file = args.out / 'independent_reaches_3m_5m.csv'
    with out_file.open('w', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)
    for width in WIDTHS:
        retained = [r for r in rows if r[f'candidate_bank_fraction_w{width}'] >= 0.5]
        ridge = [r for r in rows if r['morphology'] == 'clear candidate ridge']
        count_ridge = sum(r['morphology'] == 'clear candidate ridge' for r in retained)
        print(f'{width} m: {len(retained)}/{len(rows)} majority retained; '
              f'{count_ridge}/{len(ridge)} agreed candidate ridges majority retained.')
    print(out_file)


if __name__ == '__main__':
    main()
