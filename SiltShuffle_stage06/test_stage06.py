"""Synthetic tests for Stage 06 (code checks only; no project data).

The parallel strip is a check of the code. It is not a control for North Inlet.

Run from the repository root:
    python -m unittest discover -s SiltShuffle_stage06 -p 'test_*.py' -v
"""
import sys
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
STAGE05 = HERE.parent / 'SiltShuffle_stage05'
for _p in (STAGE05, HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import concentration as cn  # noqa: E402
import deposition_length as dl  # noqa: E402
from test_stage05 import strip  # noqa: E402  platform strip between two parallel supply banks

import numpy as np  # noqa: E402

L, L_D = 50.0, 20.0                      # half-width of the strip and a deposition length, m
D = 0.25 + 0.5 * np.arange(100)          # the 100 distances of the strip; each on 1,600 cells
C = np.exp(-D / L_D)


class Strip(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c, cls.s, cls.d = strip(L, 400.0)
        cls.ds = np.sort(cls.d[cls.s.orig])
        cls.cum = cn.cumulative_C(cls.ds, L_D)

    def test_the_strip_is_what_the_tests_assume(self):
        values, counts = np.unique(self.ds, return_counts=True)
        np.testing.assert_allclose(values, D, atol=1e-6)
        self.assertTrue((counts == 1600).all())

    def test_share_below_counts_the_cells(self):
        levels = (0.001, 0.01, 0.05, 0.1, 0.2, 0.5, 0.9, 1.0)
        got = cn.share_below(self.ds, L_D, levels)
        for x, f in zip(levels, got):
            self.assertAlmostEqual(f, np.count_nonzero(C < x) / 100, places=12, msg=f'C < {x}')
        self.assertAlmostEqual(got[3], 0.08, places=12)                 # C < 0.1 beyond 46.05 m: 8 of 100 distances
        self.assertEqual(float(cn.share_below(self.ds, L_D, 0.1)), got[3])    # scalar and array agree

    def test_percentiles_are_order_statistics(self):
        # p % of the cells lie at or beyond the returned distance: 5 % -> 47.75 m, 50 % -> 25.25 m, 95 % -> 2.75 m
        for p, dist in ((5, 47.75), (50, 25.25), (95, 2.75), (100, 0.25)):
            self.assertAlmostEqual(cn.percentile_distance(self.ds, p), dist, places=6)

    def test_mean_has_its_closed_form(self):
        r = np.exp(-0.5 / L_D)                                          # geometric series over the 100 distances
        closed = np.exp(-0.25 / L_D) * (1 - r ** 100) / (1 - r) / 100
        self.assertAlmostEqual(float(dl.mean_q(self.ds, L_D)[0]), closed, places=12)
        self.assertAlmostEqual(self.cum[-1] / self.ds.size, closed, places=12)

    def test_deposition_within_a_distance(self):
        r = np.exp(-0.5 / L_D)
        for x, k in ((0.1, 0), (10.0, 20), (25.0, 50), (49.75, 100), (80.0, 100)):   # k distances are <= x
            area, held = cn.within(self.ds, self.cum, x)
            self.assertAlmostEqual(area[0], k / 100, places=12)
            self.assertAlmostEqual(held[0], (1 - r ** k) / (1 - r ** 100), places=12)
        area, held = cn.within(self.ds, self.cum, cn.D_GRID)
        self.assertEqual((area.shape, held.shape), (cn.D_GRID.shape, cn.D_GRID.shape))
        self.assertTrue((np.diff(held) >= 0).all() and held[0] == 0.0 and abs(held[-1] - 1.0) < 1e-12)

    def test_distance_holding_a_share_of_the_deposition(self):
        r = np.exp(-0.5 / L_D)
        for share in (0.5, 0.9):
            k = int(np.ceil(np.log(1 - share * (1 - r ** 100)) / np.log(r)))      # first k with (1 - r^k) / (1 - r^100) >= share
            self.assertAlmostEqual(cn.distance_holding(self.ds, self.cum, share), D[k - 1], places=6)
        self.assertAlmostEqual(cn.distance_holding(self.ds, self.cum, 1.0), D[-1], places=6)

    def test_islands_and_size_classes(self):
        isl = cn.island_distances(self.d, self.s)
        self.assertEqual([uid for uid, _ in isl], [1])
        rows = cn.island_rows(isl, L_D, {'w_m': 3.0})
        self.assertEqual(rows[0]['cells'], 160000)
        self.assertAlmostEqual(rows[0]['area_ha'], 4.0, places=12)
        self.assertAlmostEqual(rows[0]['mean_C'], C.mean(), places=12)
        self.assertAlmostEqual(rows[0]['median_C'], np.exp(-25.0 / L_D), places=6)      # median distance of the strip
        sizes = cn.size_rows(rows, 160000, {'w_m': 3.0})
        self.assertEqual([r['size_class'] for r in sizes], ['< 10 ha', '10 to 100 ha', '>= 100 ha'])
        self.assertEqual([r['islands'] for r in sizes], [1, 0, 0])
        self.assertAlmostEqual(sizes[0]['mean_C'], C.mean(), places=12)
        self.assertAlmostEqual(sizes[0]['platform_share'], 1.0, places=12)
        self.assertTrue(np.isnan(sizes[1]['mean_C']))

    def test_case_tables_agree_with_the_parts(self):
        ws, L_w = cn.W_S_MAIN, L                                        # on the strip A / P = L
        row, dist, depo, islands, sizes = cn.case_tables(self.ds, cn.island_distances(self.d, self.s), 3.0, 'b', ws, L_w, L_w)
        ld = L_w / dl.lam(ws)
        self.assertEqual((row['main'], len(dist), len(depo), len(islands), len(sizes)), (1, len(cn.C_GRID), len(cn.D_GRID), 1, 3))
        self.assertAlmostEqual(row['L_D_m'], ld, places=12)
        self.assertAlmostEqual(row['mean_C'], np.exp(-D / ld).mean(), places=12)
        self.assertAlmostEqual(row['C_p50'], np.exp(-25.25 / ld), places=6)
        self.assertAlmostEqual(row['share_C_lt_0.1'], np.count_nonzero(np.exp(-D / ld) < 0.1) / 100, places=12)
        self.assertAlmostEqual(row['share_C_lt_0.1_exponential_d'], 0.1 ** (1 / dl.lam(ws)), places=12)
        self.assertAlmostEqual(row['mean_C_exponential_d'], 1 / (1 + dl.lam(ws)), places=12)
        half = row['d_holding_50pct_of_deposition_m']
        self.assertAlmostEqual(row['area_share_holding_50pct_of_deposition'], np.count_nonzero(D <= half + 1e-6) / 100, places=12)
        self.assertGreaterEqual(cn.within(self.ds, cn.cumulative_C(self.ds, ld), half)[1][0], 0.5)
        self.assertAlmostEqual(row['area_share_holding_50pct_of_deposition_exponential_d'],
                               1 - 0.5 ** (1 / (1 + dl.lam(ws))), places=12)
        self.assertAlmostEqual(dist[-1]['share_below'], 1.0, places=12)            # every cell has C < 1


class Stage05Regression(unittest.TestCase):
    def rows(self, low, mean):
        metrics = [{'w_m': 3.0, 'option': 'b', 'w_s_m_per_s': 100 * 1e-6, 'mean_C': 0.31796,
                    'share_C_lt_0.05': 0.25, 'share_C_lt_0.1': 0.339706, 'share_C_lt_0.2': 0.46}]
        table = [{'w_m': '3', 'option': 'b', 'w_s_m_per_s': '0.0001', 'q_star': q, 'low_share': v, 'mean_q': mean}
                 for q, v in (('0.05', '0.25'), ('0.1', low), ('0.2', '0.46'))]
        return metrics, table

    def test_same_values_pass(self):
        n, bad = cn.stage05_differences(*self.rows('0.339706', '0.31796'))
        self.assertEqual((n, bad), (6, []))

    def test_a_difference_is_reported(self):
        n, bad = cn.stage05_differences(*self.rows('0.339806', '0.31796'))
        self.assertEqual(len(bad), 1)
        self.assertIn('low_share', bad[0])

    def test_a_missing_row_is_reported(self):
        metrics, table = self.rows('0.339706', '0.31796')
        n, bad = cn.stage05_differences(metrics, table[:2])
        self.assertEqual(len(bad), 1)
        self.assertIn('not in the Stage 05 table', bad[0])


if __name__ == '__main__':
    unittest.main()
