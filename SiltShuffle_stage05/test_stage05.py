"""Synthetic tests for Stage 05 (code checks only; no project data).

The parallel strip is a check of the code. It is not a control for North Inlet.

Run from the repository root:
    python -m unittest discover -s SiltShuffle_stage05 -p 'test_*.py' -v
"""
import json
import sys
import tempfile
import unittest
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import bookkeeping as bk  # noqa: E402
import deposition_length as dl  # noqa: E402
from bookkeeping import s4  # noqa: E402

import numpy as np  # noqa: E402
import shapely  # noqa: E402
from rasterio.transform import from_origin  # noqa: E402
from scipy.spatial import cKDTree  # noqa: E402

H = bk.H


def strip(half_width=50.0, length=400.0, creek_cells=0):
    """Platform strip between two parallel supply banks (the long sides). With creek_cells > 0 a
    removed creek of that width runs along the middle of the strip (filled cells)."""
    ny, nx = int(round(2 * half_width / H)), int(round(length / H))
    T = from_origin(0.0, 2 * half_width + 5.0, H, H)                # 10 rows of margin above the strip
    shape = (ny + 20, nx)
    orig = np.zeros(shape, bool)
    orig[10:10 + ny] = True
    filled = np.zeros(shape, bool)
    if creek_cells:
        r0 = 10 + ny // 2 - creek_cells // 2
        orig[r0:r0 + creek_cells] = False
        filled[r0:r0 + creek_cells] = True
    x = np.arange(0.25, length, 0.25)                               # bank points every 0.25 m, one facing every cell centre
    banks = np.concatenate([np.c_[x, np.zeros_like(x)], np.c_[x, np.full_like(x, 2 * half_width)]])
    d = s4.cell_distances(cKDTree(banks), orig, filled, T)
    unit = (orig | filled).astype(np.int16)
    state = bk.WidthState(w=3.0, n_islands=1, unit=unit, orig=orig, filled=filled,
                          boxes={1: (0, shape[0], 0, shape[1])}, src=None, extra=None,
                          banks=(2 * length / 1e3, 2 * length / 1e3), banks_wide=(0.0, 0.0),
                          bank_polyline_km=2 * length / 1e3, n_orig=int(orig.sum()), n_filled=int(filled.sum()),
                          slivers_reassigned=0, slivers_left=0)
    common = bk.Common(fp=None, domain=None, T=T, shape=shape, orig_all=orig, dmask=orig | filled,
                       mid=banks, piece_m=np.full(len(banks), 0.25), ns=None, in_dom=None)
    return common, state, d


class BankPieces(unittest.TestCase):
    def test_piece_lengths_follow_the_midpoints(self):
        rng = np.random.default_rng(1)
        ang = np.sort(rng.uniform(0, 2 * np.pi, 60))
        r = rng.uniform(5, 9, 60)
        ring = shapely.Polygon(np.c_[r * np.cos(ang), r * np.sin(ang)]).exterior
        mid, piece = bk.ring_midpoints([ring]), bk.ring_piece_lengths([ring])
        self.assertEqual(len(mid), len(piece))
        self.assertAlmostEqual(piece.sum(), ring.length, places=9)
        self.assertLessEqual(piece.max(), bk.STEP_M + 1e-12)
        xy = np.asarray(ring.coords)
        seg = np.hypot(*(xy[1:] - xy[:-1]).T)
        i0 = 0
        for length, k in zip(seg, np.ceil(seg / bk.STEP_M).astype(int)):
            np.testing.assert_allclose(piece[i0:i0 + k], length / k)
            if k > 1:                                              # consecutive midpoints are one piece apart
                np.testing.assert_allclose(np.hypot(*(mid[i0 + 1:i0 + k] - mid[i0:i0 + k - 1]).T), length / k)
            i0 += k

    def test_pieces_times_step_overstates_the_polyline(self):
        ring = shapely.Polygon([(0, 0), (10.1, 0), (10.1, 3.3), (0, 3.3)]).exterior
        piece = bk.ring_piece_lengths([ring])
        self.assertGreater(len(piece) * bk.STEP_M, ring.length)
        self.assertAlmostEqual(piece.sum(), ring.length, places=12)


class Thresholds(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(7)
        self.d = np.sort(rng.uniform(0, 300, 200_000).astype(np.float32))

    def test_count_far_is_the_double_precision_comparison(self):
        d64 = self.d.astype(np.float64)
        rng = np.random.default_rng(8)
        xs = np.concatenate([rng.uniform(-1, 310, 300), d64[::20001], d64[::30011] + 1e-9, d64[::30011] - 1e-9,
                             [0.0, 50.0, 100.0, 200.0]])
        n = dl.count_far(self.d, xs)
        np.testing.assert_array_equal(n, [(d64 > x).sum() for x in xs])
        self.assertEqual(dl.count_far(self.d, 50.0), int((d64 > 50.0).sum()))

    def test_low_mask_matches_count_far(self):
        grid = self.d[:160_000].reshape(400, 400).copy()
        grid[::7, ::5] = np.nan
        vals = np.sort(grid[np.isfinite(grid)])
        for x in (12.3456789, float(vals[1000]), float(vals[1000]) + 1e-10, 250.0):
            m = dl.low_mask(grid, x)
            self.assertEqual(int(m.sum()), dl.count_far(vals, x))
            self.assertFalse(m[np.isnan(grid)].any())

    def test_mean_q(self):
        d64 = self.d.astype(np.float64)
        got = dl.mean_q(self.d, [18.3, 26.1, 36.5], chunk=4096)
        np.testing.assert_allclose(got, [np.exp(-d64 / L).mean() for L in (18.3, 26.1, 36.5)], rtol=1e-12)


class Parameters(unittest.TestCase):
    def test_lambda(self):
        np.testing.assert_allclose([dl.lam(w) for w in dl.W_S], [2.129143, 2.980800, 4.258286], rtol=1e-6)
        self.assertEqual(len(dl.W_S_SWEEP), 51)
        self.assertTrue(all(w in dl.W_S_SWEEP for w in dl.W_S))

    def test_options_a_and_b(self):
        L3, L5 = 80.0, 100.0
        c3 = dl.make_cases(3.0, L3, L3, 'full')
        self.assertTrue(all(c.option != 'a' for c in c3))           # at the main width (a) is (b)
        c5 = {c.name: c for c in dl.make_cases(5.0, L5, L3, 'central')}
        self.assertEqual(sorted(c5), ['a_ws1.4_q0.1', 'b_ws1.4_q0.1'])
        self.assertAlmostEqual(c5['b_ws1.4_q0.1'].L_D, L5 / dl.lam(dl.W_S_MAIN))
        self.assertAlmostEqual(c5['a_ws1.4_q0.1'].L_D, L3 / dl.lam(dl.W_S_MAIN))
        self.assertAlmostEqual(c5['a_ws1.4_q0.1'].d_q, L3 / dl.lam(dl.W_S_MAIN) * np.log(10))
        # exponentially distributed distances of scale L: under (b) the low share is q*^(1/Lambda) at any L
        for c in (c5['b_ws1.4_q0.1'], [x for x in c3 if x.name == 'b_ws1.4_q0.1'][0]):
            self.assertAlmostEqual(np.exp(-c.d_q / c.L_w), 0.1 ** (1 / dl.lam(dl.W_S_MAIN)), places=12)
        self.assertEqual(c5['a_ws1.4_q0.1'].L_w, L5)                # (a) keeps the width's own L for that reference
        full = dl.make_cases(5.0, L5, L3, 'full')
        self.assertEqual(sum(c.named for c in full), 6)             # three settling velocities x (b, a)
        self.assertEqual(sum(c.name.startswith('dq') for c in full), 14)
        self.assertEqual(sum(not c.bridged for c in full), 2)


class ParallelStrip(unittest.TestCase):
    """Strip of half-width L between two supply banks: d is uniform on (0, L)."""
    L, length = 50.0, 400.0

    def setUp(self):
        self.c, self.s, self.d = strip(self.L, self.length)
        self.ds = np.sort(self.d[self.s.orig])

    def test_distances(self):
        col = self.d[10:10 + int(self.L / H), 400]                  # one column, from a bank to the middle
        np.testing.assert_allclose(col[:5], [0.25, 0.75, 1.25, 1.75, 2.25], atol=1e-6)
        self.assertAlmostEqual(float(self.ds[-1]), self.L - H / 2, places=4)

    def test_low_share_is_one_minus_dq_over_L(self):
        for d_q in (10.0, 20.5, 37.0):
            self.assertAlmostEqual(dl.count_far(self.ds, d_q) / self.ds.size, 1 - d_q / self.L, places=12)
        self.assertEqual(dl.count_far(self.ds, self.L), 0)

    def test_option_b_low_share_does_not_depend_on_the_strip_width(self):
        A, P = self.s.n_orig * H * H, 2 * self.length
        self.assertAlmostEqual(A / P, self.L, places=9)             # L = A / P is the half-width
        lam, q = 4.0, 0.1
        d_q = (A / P) / lam * np.log(1 / q)
        self.assertAlmostEqual(dl.count_far(self.ds, d_q) / self.ds.size, 1 - np.log(1 / q) / lam, delta=H / self.L)

    def test_mean_q(self):
        L_D = 20.0
        k = np.arange(int(self.L / H))
        exact = np.exp(-(k + 0.5) * H / L_D).mean()                 # cell centres at (k + 1/2) h
        self.assertAlmostEqual(float(dl.mean_q(self.ds, L_D)[0]), exact, places=6)
        self.assertAlmostEqual(exact, L_D / self.L * (1 - np.exp(-self.L / L_D)), places=4)

    def test_one_patch(self):
        with tempfile.TemporaryDirectory() as tmp:
            L_D = 20.0
            case = dl.Case('strip', 'b', dl.W_S_MAIN, 0.1, self.L, L_D, 30.0)
            row, islands, patches = dl.run_case(self.c, self.d, self.ds, self.s, case, Path(tmp))
        self.assertEqual(row['n_patches'], 1)
        self.assertAlmostEqual(row['low_ha'] * 1e4, 2 * (self.L - 30.0) * self.length, places=6)
        self.assertAlmostEqual(row['low_share'], 1 - 30.0 / self.L, places=12)
        self.assertAlmostEqual(row['largest_patch_share_of_low'], 1.0)
        self.assertAlmostEqual(row['largest_patch_share_of_platform'], row['low_share'], places=12)
        self.assertEqual(row['low_share_exponential_d'], '')        # no L_w given for this case
        self.assertEqual(len(islands), 1)
        self.assertAlmostEqual(islands[0]['low_share'], row['low_share'], places=12)
        self.assertEqual(islands[0]['patches_in_island'], 1)
        self.assertEqual(len(patches), 1)


class Bridging(unittest.TestCase):
    """A removed creek along the middle of the strip: its cells connect the two sides and add no area."""

    def setUp(self):
        self.c, self.s, self.d = strip(50.0, 400.0, creek_cells=6)
        self.ds = np.sort(self.d[self.s.orig])

    def test_filled_cells_connect_but_add_no_area(self):
        with tempfile.TemporaryDirectory() as tmp:
            bridged = dl.Case('x', 'b', dl.W_S_MAIN, 0.1, 50.0, 20.0, 30.0)
            unbridged = dl.Case('x_unbridged', 'b', dl.W_S_MAIN, 0.1, 50.0, 20.0, 30.0, bridged=False, named=False)
            rb, _, _ = dl.run_case(self.c, self.d, self.ds, self.s, bridged, Path(tmp))
            ru, _, _ = dl.run_case(self.c, self.d, self.ds, self.s, unbridged, Path(tmp))
        low_orig = int(((self.d > 30.0) & self.s.orig).sum())
        self.assertEqual(rb['n_patches'], 1)
        self.assertEqual(ru['n_patches'], 2)
        for r in (rb, ru):
            self.assertAlmostEqual(r['low_ha'] * 1e4, low_orig * H * H, places=6)
        self.assertAlmostEqual(ru['largest_patch_share_of_low'], 0.5, places=12)


class Stage04Comparison(unittest.TestCase):
    """Strip of half-width 50 m: 100 distances (0.25 + k/2 m, k = 0 ... 99), each on the same number
    of cells. Per island, S = (99 - k)/100 and q = S^3: strong for k < 20, moderate to 52, low to 77,
    very low from 78."""

    def setUp(self):
        self.c, self.s, self.d = strip(50.0, 400.0)

    def compare(self, L_D):
        case = dl.Case('strip', 'b', dl.W_S_MAIN, dl.Q_STAR, 50.0, L_D, L_D * np.log(1 / dl.Q_STAR), grid=True)
        with tempfile.TemporaryDirectory() as tmp:
            row, sizes = dl.compare_with_stage04(self.c, self.d, self.s, case, dl.stage04_classes(self.d, self.s),
                                                 Path(tmp))
            code, _, _ = bk.read_grid(Path(tmp) / 'grid_w3_b_agreement.tif')
        return row, sizes, code

    def check(self, L_D, shares, one_L_D, code_of_k):
        row, sizes, code = self.compare(L_D)
        for name, share in zip(dl.CLASS_NAMES, (0.20, 0.33, 0.25, 0.22)):
            self.assertAlmostEqual(row[f'per_island_{name}'], share, places=12)
        for name, share in zip(dl.CLASS_NAMES, one_L_D):
            self.assertAlmostEqual(row[f'one_L_D_{name}'], share, places=12)
        for name, share in shares.items():
            self.assertAlmostEqual(row[name], share, places=12)
        # one island of 4 ha: it is the whole first size class, and the other classes are empty
        self.assertEqual([r['size_class'] for r in sizes], ['< 10 ha', '10 to 100 ha', '>= 100 ha'])
        self.assertEqual([r['islands'] for r in sizes], [1, 0, 0])
        small, low5 = sizes[0], shares['low_in_both'] + shares['low_only_one_L_D']
        self.assertAlmostEqual(small['platform_share'], 1.0, places=12)
        self.assertAlmostEqual(small['low_share_per_island'], 0.47, places=12)
        for col in ('low_share_one_L_D', 'island_low_share_one_L_D_min', 'island_low_share_one_L_D_max'):
            self.assertAlmostEqual(small[col], low5, places=12)
        self.assertEqual(small['islands_with_low_supply_one_L_D'], 1)
        self.assertTrue(np.isnan(sizes[1]['low_share_one_L_D']) and sizes[2]['platform_share'] == 0.0)
        # 1 m grid: 5 rows of margin, 50 rows with k = 0, 2, ..., 98, 50 rows with k = 99, 97, ..., 1, 5 rows of margin
        k = np.r_[np.arange(0, 100, 2), np.arange(99, 0, -2)]
        expected = np.r_[np.zeros(5), [code_of_k(x) for x in k], np.zeros(5)]
        for col in (0, 123, code.shape[1] - 1):
            np.testing.assert_array_equal(code[:, col], expected)

    def test_long_deposition_length(self):
        # L_D = 20 m: moderate beyond 13.86 m (k >= 28), low beyond 46.05 m (k >= 92), never very low
        self.check(20.0, {'low_in_both': 0.08, 'low_only_per_island': 0.39, 'low_only_one_L_D': 0.0,
                          'supplied_in_both': 0.53, 'same_label': 0.61, 'same_class': 0.45},
                   (0.28, 0.64, 0.08, 0.0), lambda k: 1 if k <= 52 else 3 if k <= 91 else 2)

    def test_short_deposition_length(self):
        # L_D = 8 m: moderate beyond 5.55 m (k >= 11), low beyond 18.42 m (k >= 37), very low beyond 36.84 m (k >= 74)
        self.check(8.0, {'low_in_both': 0.47, 'low_only_per_island': 0.0, 'low_only_one_L_D': 0.16,
                         'supplied_in_both': 0.37, 'same_label': 0.84, 'same_class': 0.71},
                   (0.11, 0.26, 0.37, 0.26), lambda k: 1 if k <= 36 else 4 if k <= 52 else 2)


class Grids(unittest.TestCase):
    def test_compare_grid(self):
        T = from_origin(0.0, 100.0, H, H)
        a = np.full((40, 60), np.nan, np.float32)
        a[5:30, 5:50] = np.linspace(0, 80, 25 * 45, dtype=np.float32).reshape(25, 45)
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            s4.write_tif(tmp / 'a.tif', a[::2, ::2].copy(), T, np.nan)
            s4.write_tif(tmp / 'b.tif', a[::2, ::2].copy(), T, np.nan)
            b = a.copy()
            b[10, 10] += 0.5
            b[12, 12] = np.nan
            s4.write_tif(tmp / 'c.tif', b[::2, ::2].copy(), T, np.nan)
            same = bk.compare_grid(tmp / 'a.tif', tmp / 'b.tif')
            diff = bk.compare_grid(tmp / 'a.tif', tmp / 'c.tif')
        self.assertTrue(same['same_frame'])
        self.assertEqual(same['differing_cells'], 0)
        self.assertEqual(diff['differing_cells'], 2)
        self.assertAlmostEqual(diff['max_abs_difference'], 0.5, places=5)


class Guard(unittest.TestCase):
    def test_refuses_without_a_matching_passing_check(self):
        with tempfile.TemporaryDirectory() as tmp:
            tmp = Path(tmp)
            geom, bnd = tmp / 'g.gpkg', tmp / 'b.gpkg'
            geom.write_bytes(b'geometry'); bnd.write_bytes(b'boundaries')
            with self.assertRaises(SystemExit):                    # no check in the run folder
                dl.require_check(tmp, geom, bnd, bk.LAYER)
            record = {'status': 'PASS', 'created_utc': 'x', 'guard': bk.guard_records(geom, bnd)}
            (tmp / dl.CHECK_NAME).write_text(json.dumps(record))
            self.assertEqual(dl.require_check(tmp, geom, bnd, bk.LAYER)['status'], 'PASS')
            bnd.write_bytes(b'other boundaries')                   # an input changed after the check
            with self.assertRaises(SystemExit):
                dl.require_check(tmp, geom, bnd, bk.LAYER)
            bnd.write_bytes(b'boundaries')
            record['guard']['code'][0]['sha256'] = '0' * 64        # bookkeeping.py changed after the check
            (tmp / dl.CHECK_NAME).write_text(json.dumps(record))
            with self.assertRaises(SystemExit):
                dl.require_check(tmp, geom, bnd, bk.LAYER)
            record = {'status': 'FAIL', 'created_utc': 'x', 'guard': bk.guard_records(geom, bnd)}
            (tmp / dl.CHECK_NAME).write_text(json.dumps(record))
            with self.assertRaises(SystemExit):
                dl.require_check(tmp, geom, bnd, bk.LAYER)


if __name__ == '__main__':
    unittest.main()
