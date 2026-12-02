"""Synthetic checks for the Stage 02 closure, controls and flow-path variant."""
import math
import unittest

import numpy as np
import shapely
from shapely.geometry import Point, box

from supply_closure import (exceedance_fraction, exceedance_grid, exceedance_curve, supply_index,
                            threshold_exceedance, patch_metrics, low_supply_metrics)
from geometry_grid import (sample_polygon_distances, parallel_layout, parallel_strip_grid,
                           strip_exceedance, disk_exceedance, strip_threshold_distance)
from flowpath_variant import bank_stations, flowpath_exceedance


class ExceedanceTests(unittest.TestCase):
    def test_strict_exceedance_gives_ties_equal_values(self):
        s = exceedance_fraction([1.0, 1.0, 2.0, 3.0])
        np.testing.assert_array_equal(s, [0.5, 0.5, 0.25, 0.0])

    def test_geometry_free_invariants_hold_for_any_distances(self):
        rng = np.random.default_rng(7)
        for sample in (rng.exponential(20, 20_000), rng.uniform(0, 5, 20_000) ** 3):
            s = exceedance_fraction(sample)
            n = s.size
            for lam in (1, 2, 3, 5):
                q = supply_index(s, lam)
                self.assertAlmostEqual(q.mean(), 1 / (lam + 1), delta=2 / n + 1e-4)
                for q_star in (0.05, 0.1, 0.2):
                    frac = np.count_nonzero(q < q_star) / n
                    self.assertAlmostEqual(frac, threshold_exceedance(q_star, lam), delta=1.5 / n)

    def test_curve_matches_pointwise_exceedance(self):
        v = np.array([0.5, 1.5, 1.5, 4.0])
        np.testing.assert_allclose(exceedance_curve(v, [0, 1.5, 4.0]), [1.0, 0.25, 0.0])

    def test_parameter_validation(self):
        with self.assertRaises(ValueError):
            supply_index(np.array([0.5]), 0)
        with self.assertRaises(ValueError):
            threshold_exceedance(1.0, 3)
        with self.assertRaises(ValueError):
            exceedance_fraction([1.0, np.nan])


class PatchTests(unittest.TestCase):
    def test_diagonal_cells_split_under_four_neighbour_rule(self):
        mask = np.array([[1, 0], [0, 1]], dtype=bool)
        _, four = patch_metrics(mask, 1.0, 4)
        _, eight = patch_metrics(mask, 1.0, 8)
        self.assertEqual(four['n_patches'], 2)
        self.assertEqual(eight['n_patches'], 1)
        self.assertEqual(four['effective_mesh_m2'], 1.0)
        self.assertEqual(eight['effective_mesh_m2'], 2.0)
        self.assertEqual(eight['largest_patch_fraction'], 1.0)


class GridTests(unittest.TestCase):
    def test_square_sampling_matches_stage01_convention(self):
        g = sample_polygon_distances(box(0, 0, 10, 10), 1.0)
        self.assertEqual(int(g['valid'].sum()), 100)
        x, y = np.meshgrid(np.arange(.5, 10, 1), np.arange(9.5, 0, -1))
        np.testing.assert_allclose(g['distance'], np.minimum.reduce([x, y, 10 - x, 10 - y]), atol=0)

    def test_parallel_strips_reproduce_analytic_closure(self):
        W, h, lam, q_star = 40.0, 0.5, 3.0, 0.1
        self.assertEqual(parallel_layout(3 * 40.0 * 200.0, W)[0], 4)   # near-square default: sqrt(A)/W = 3.87
        n, length = parallel_layout(3 * 40.0 * 200.0, W, n_strips=3)
        self.assertEqual((n, length), (3, 200.0))
        cg = parallel_strip_grid(W, n, length, h)
        d = cg['distance'][cg['valid']]
        grid_d = np.linspace(0, W / 2, 41)
        np.testing.assert_allclose(exceedance_curve(d, grid_d), strip_exceedance(grid_d, W), atol=2 * h / W)
        row, *_ = low_supply_metrics(cg['distance'], cg['valid'], h, lam, q_star, 8)
        s_star = threshold_exceedance(q_star, lam)
        self.assertAlmostEqual(row['d_star_m'], strip_threshold_distance(W, s_star), delta=h)
        self.assertEqual(row['n_patches'], 3)
        self.assertAlmostEqual(row['largest_patch_fraction'], 1 / 3, places=6)
        self.assertAlmostEqual(row['d_max_m'], W / 2 - h / 2, delta=1e-9)

    def test_disk_matches_quadratic_exceedance(self):
        R = 60.0
        disk = Point(0, 0).buffer(R, quad_segs=256)
        g = sample_polygon_distances(disk, 0.5)
        d = g['distance'][g['valid']]
        grid_d = np.linspace(0, R, 31)
        np.testing.assert_allclose(exceedance_curve(d, grid_d), disk_exceedance(grid_d, R), atol=0.01)


class FlowpathTests(unittest.TestCase):
    def test_stations_partition_the_boundary(self):
        poly = box(0, 0, 100, 20)
        g = sample_polygon_distances(poly, 1.0, with_nearest=True)
        st = bank_stations(poly, g['segments'], 5.0)
        self.assertEqual(st.size, len(g['segments']))
        self.assertTrue(np.all(np.diff(st) >= 0))

    def test_flowpath_and_platform_agree_away_from_strip_ends(self):
        poly = box(0, 0, 400, 20)
        poly = shapely.segmentize(poly, 1.0)
        g = sample_polygon_distances(poly, 0.5, with_nearest=True)
        st = bank_stations(poly, g['segments'], 5.0)
        s_flow, info = flowpath_exceedance(g['distance'], g['valid'], g['nearest_segment'], st)
        s_plat = exceedance_grid(g['distance'], g['valid'])
        x = g['left'] + (np.arange(g['width']) + 0.5) * 0.5
        middle = g['valid'] & ((x > 60) & (x < 340))[None, :]
        self.assertLess(np.mean(np.abs(s_flow[middle] - s_plat[middle])), 0.03)
        self.assertGreater(info['n_tubes'], 100)


if __name__ == '__main__':
    unittest.main(verbosity=2)
