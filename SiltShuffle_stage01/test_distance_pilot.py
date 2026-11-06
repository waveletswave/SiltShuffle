"""Analytic and geometry-based checks for the distance diagnostic."""
import tempfile
from pathlib import Path
import unittest

import numpy as np
import rasterio
import shapely
from shapely.geometry import Polygon, box

from distance_pilot import analyze_pilot, boundary_segments, exact_boundary_distances, NODATA


class DistancePilotTests(unittest.TestCase):
    def test_square_analytic_centres_and_area(self):
        polygon = box(0, 0, 10, 10)
        source_wkb = polygon.wkb
        with tempfile.TemporaryDirectory() as d:
            metrics = analyze_pilot(polygon, resolutions=(1,), out_dir=Path(d))[0]
            with rasterio.open(Path(d) / metrics['output_file']) as src:
                values = src.read(1)
                x, y = np.meshgrid(np.arange(.5, 10, 1), np.arange(9.5, 0, -1))
                expected = np.minimum.reduce([x, y, 10-x, 10-y])
                np.testing.assert_allclose(values, expected, rtol=0, atol=0)
                self.assertEqual(src.units, ('m',))
                self.assertIn('unverified', src.tags()['interpretation'])
            self.assertEqual(metrics['valid_cells'], 100)
            self.assertEqual(metrics['raster_area_m2'], 100)
            self.assertEqual(metrics['vector_area_m2'], 100)
            self.assertEqual(metrics['area_error_percent'], 0)
            self.assertEqual(metrics['components_4'], 1)
            self.assertEqual(metrics['components_8'], 1)
            self.assertEqual(metrics['max_sampled_m'], 4.5)
            self.assertLess(metrics['max_sampled_m'], 5.)  # Continuous square maximum.
            self.assertTrue(metrics['maximum_is_sampled'])
        self.assertEqual(polygon.wkb, source_wkb)

    def test_hole_excluded_but_its_boundary_used(self):
        polygon = Polygon([(0,0),(10,0),(10,10),(0,10)],
                          holes=[[(4,4),(6,4),(6,6),(4,6)]])
        with tempfile.TemporaryDirectory() as d:
            metrics = analyze_pilot(polygon, resolutions=(1,), out_dir=Path(d))[0]
            with rasterio.open(Path(d) / metrics['output_file']) as src:
                values = src.read(1)
                self.assertTrue(np.all(values[4:6,4:6] == NODATA))
                self.assertEqual(values[4,3], .5)  # x=3.5, y=5.5 next to hole.
            self.assertEqual(metrics['valid_cells'], 96)
            self.assertEqual(metrics['raster_area_m2'], 96.)
            self.assertEqual(metrics['vector_area_m2'], 96.)

    def test_tree_matches_independent_full_boundary_distance(self):
        polygon = Polygon([(0,0),(11,0),(10,7),(6,3),(3,9),(0,5)],
                          holes=[[(1,1),(2,1),(2,2),(1,2)]])
        self.assertTrue(polygon.is_valid)
        rng = np.random.default_rng(24)
        xy = rng.uniform([-2,-2], [13,11], size=(150,2))
        tree = shapely.STRtree(boundary_segments(polygon))
        actual = exact_boundary_distances(xy[:,0], xy[:,1], tree)
        reference = shapely.distance(shapely.points(xy), polygon.boundary)
        np.testing.assert_allclose(actual, reference, rtol=1e-13, atol=1e-13)
        self.assertEqual(exact_boundary_distances([], [], tree).size, 0)

    def test_invalid_geometry_and_wrong_units_rejected(self):
        invalid = Polygon([(0,0),(2,2),(0,2),(2,0),(0,0)])
        with tempfile.TemporaryDirectory() as d:
            with self.assertRaises(ValueError):
                analyze_pilot(invalid, out_dir=Path(d))
            with self.assertRaises(ValueError):
                analyze_pilot(box(0,0,10,10), out_dir=Path(d), crs='EPSG:4326')
            with self.assertRaises(ValueError):
                analyze_pilot(box(0,0,10,10), out_dir=Path(d), crs='EPSG:2264')
            self.assertEqual(list(Path(d).iterdir()), [])

    def test_nonempty_polygon_can_have_no_sampled_centres(self):
        polygon = box(.01,.01,.1,.1)
        with tempfile.TemporaryDirectory() as d:
            metrics = analyze_pilot(polygon, resolutions=(1,), out_dir=Path(d))[0]
            self.assertEqual(metrics['valid_cells'], 0)
            self.assertEqual(metrics['components_4'], 0)
            self.assertIsNone(metrics['mean_m'])
            self.assertIsNone(metrics['max_sampled_m'])
            self.assertEqual(metrics['area_error_percent'], -100.)


if __name__ == '__main__':
    unittest.main(verbosity=2)
