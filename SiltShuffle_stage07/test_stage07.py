"""Synthetic tests for Stage 07 (code checks only; no project data).

The strip, the circle and the rectangle have closed forms for the distance from a bank to the
divide. They check the code. They are not controls for North Inlet.

Run from the repository root:
    python -m unittest discover -s SiltShuffle_stage07 -p 'test_*.py' -v
"""
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

HERE = Path(__file__).resolve().parent
STAGE05 = HERE.parent / 'SiltShuffle_stage05'
STAGE06 = HERE.parent / 'SiltShuffle_stage06'
for _p in (STAGE06, STAGE05, HERE):
    if str(_p) not in sys.path:
        sys.path.insert(0, str(_p))
import local_basin_length as lb  # noqa: E402
import compare_stage07 as c7  # noqa: E402
import transects as tr  # noqa: E402
import bookkeeping as bk  # noqa: E402
import concentration as c6  # noqa: E402
import deposition_length as dl  # noqa: E402
from test_stage05 import strip  # noqa: E402  platform strip between two parallel supply banks

import numpy as np  # noqa: E402

G = 1.0


def scene(inside, lines, shape=(300, 460), x0=-20.0, y0=180.0):
    """Platform cells (inside(x, y) on a 1 m grid) and supply banks along the polylines `lines`."""
    frame = tr.Frame(x0, y0, G)
    r, c = np.mgrid[0:shape[0], 0:shape[1]]
    x, y = frame.xy(r, c)
    valid = inside(x, y)
    mid, tan, half = tr.bank_frames([SimpleNamespace(coords=line) for line in lines], bk.STEP_M)
    idx, d = tr.nearest_piece(valid, frame, mid)
    return SimpleNamespace(frame=frame, x=x, y=y, valid=valid, mid=mid, tan=tan, half=half, idx=idx, d=d)


def rays(sc, **kw):
    return tr.ray_lengths(sc.valid, sc.frame, sc.idx, sc.mid, sc.tan, sc.half, **kw)[:2]


def walk(sc, r, c, **kw):
    return tr.ray_lengths_plain(sc.valid, sc.frame, sc.mid, sc.tan, sc.half, r, c, **kw)[:2]


def discs(sc, unit=None):
    unit = sc.valid.astype(np.int16) if unit is None else unit
    return tr.disc_lengths(sc.d, unit, {1: (0, sc.valid.shape[0], 0, sc.valid.shape[1])}, G)


def rectangle(a, b, angle_deg, origin=(100.0, 60.0), centre=(200.0, 90.0)):
    """Rectangle a x b (a < b) with supply banks all round, turned by angle_deg about `centre`.
    Returns the scene and, for every cell, its distances to the nearer short and long side."""
    ang = np.radians(angle_deg)
    ca, sa = np.cos(ang), np.sin(ang)

    def turn(px, py, sign=1.0):
        dx, dy = px - centre[0], py - centre[1]
        return centre[0] + dx * ca - sign * dy * sa, centre[1] + sign * dx * sa + dy * ca

    corners = [(origin[0], origin[1]), (origin[0] + b, origin[1]), (origin[0] + b, origin[1] + a),
               (origin[0], origin[1] + a), (origin[0], origin[1])]
    ring = [turn(px, py) for px, py in corners]
    back = lambda x, y: turn(x, y, -1.0)                                  # noqa: E731

    def inside(x, y):
        X, Y = back(x, y)
        return (X > origin[0]) & (X < origin[0] + b) & (Y > origin[1]) & (Y < origin[1] + a)

    sc = scene(inside, [ring])
    X, Y = back(sc.x, sc.y)
    X, Y = X - origin[0], Y - origin[1]
    return sc, np.minimum(X, b - X), np.minimum(Y, a - Y)


class BankPieces(unittest.TestCase):
    def test_pieces_are_those_of_stage_04_and_05(self):
        import shapely
        rng = np.random.default_rng(1)
        ang = np.sort(rng.uniform(0, 2 * np.pi, 60))
        r = rng.uniform(5, 9, 60)
        ring = shapely.Polygon(np.c_[r * np.cos(ang), r * np.sin(ang)]).exterior
        mid, tan, half = tr.bank_frames([ring], bk.STEP_M)
        np.testing.assert_array_equal(mid, bk.ring_midpoints([ring]))
        np.testing.assert_allclose(2 * half, bk.ring_piece_lengths([ring]), rtol=0, atol=1e-12)
        np.testing.assert_allclose(np.hypot(tan[:, 0], tan[:, 1]), 1.0, atol=1e-12)
        ends = np.r_[mid[1:] - mid[:-1]]                                   # neighbours on one edge lie along the tangent
        same_edge = np.abs(ends[:, 0] * tan[:-1, 1] - ends[:, 1] * tan[:-1, 0]) < 1e-9
        self.assertGreater(same_edge.mean(), 0.5)

    def test_nearest_piece_gives_the_distance_of_stage_04(self):
        sc = scene(lambda x, y: (y > 0) & (y < 30) & (x > 0) & (x < 60), [[(-10, 0), (70, 0)]])
        from scipy.spatial import cKDTree
        r, c = np.nonzero(sc.valid)
        ref, _ = cKDTree(sc.mid).query(np.column_stack(sc.frame.xy(r, c)))
        np.testing.assert_array_equal(sc.d[r, c], ref.astype(np.float32))
        self.assertTrue(np.isnan(sc.d[~sc.valid]).all() and (sc.idx[~sc.valid] == -1).all())


class Strip(unittest.TestCase):
    """Two parallel supply banks 2 W apart: L = W on every cell."""
    W = 40.0

    @classmethod
    def setUpClass(cls):
        cls.sc = scene(lambda x, y: (y > 0) & (y < 2 * cls.W) & (x > 50) & (x < 350),
                       [[(-10, 0), (410, 0)], [(-10, 2 * cls.W), (410, 2 * cls.W)]])
        cls.L, cls.why = rays(cls.sc)

    def test_ray_length_is_the_half_width(self):
        v = self.sc.valid
        np.testing.assert_allclose(self.L[v], self.W, atol=0.01)
        self.assertTrue((self.why[v] == tr.DIVIDE).all())
        self.assertTrue(np.isnan(self.L[~v]).all() and (self.why[~v] == 0).all())
        angle = tr.ray_lengths(self.sc.valid, self.sc.frame, self.sc.idx, self.sc.mid, self.sc.tan, self.sc.half)[2]
        np.testing.assert_allclose(angle[v], 180.0, atol=0.5)                # the other bank faces every ray

    def test_reference_walk_agrees_for_both_rules(self):
        r, c = np.nonzero(self.sc.valid)
        r, c = r[::37], c[::37]
        for rule in ('nearer', 'jump'):
            Lp, why = walk(self.sc, r, c, rule=rule)
            np.testing.assert_allclose(Lp, self.W, atol=0.01)
            self.assertTrue((why == tr.DIVIDE).all())

    def test_disc_radius_is_the_half_width(self):
        Ld = discs(self.sc)
        np.testing.assert_allclose(Ld[self.sc.valid], self.W, atol=0.01)

    def test_divide_line_is_the_centre_line(self):
        values, lengths, angles, on = tr.divide_pairs(self.sc.d, self.sc.idx, self.sc.mid, self.sc.frame)
        np.testing.assert_allclose(values, self.W, atol=0.01)
        np.testing.assert_allclose(angles, 180.0, atol=0.5)                  # the two banks face each other across it
        self.assertAlmostEqual(lengths.sum(), 299.0, delta=1.0)             # 299 columns of cells between x = 50 and 350
        rows = np.unique(np.nonzero(on)[0])
        self.assertEqual(rows.size, 2)                                       # the two rows of cells beside the centre line

    def test_a_tolerance_changes_nothing_here(self):
        for tol in (0.25, 1.0):
            np.testing.assert_allclose(rays(self.sc, tol=tol)[0][self.sc.valid], self.W, atol=0.01)


class Circle(unittest.TestCase):
    """A round island of radius R with a supply bank all round: L = R on every cell."""
    R = 60.0

    @classmethod
    def setUpClass(cls):
        a = np.linspace(0, 2 * np.pi, 721)
        ring = [(200 + cls.R * np.cos(t), 90 + cls.R * np.sin(t)) for t in a]
        cls.sc = scene(lambda x, y: np.hypot(x - 200, y - 90) < cls.R - 0.05, [ring])
        cls.L, cls.why = rays(cls.sc)

    def test_ray_length_is_the_radius(self):
        v = self.sc.valid
        np.testing.assert_allclose(self.L[v], self.R, atol=0.3)
        self.assertTrue((self.why[v] == tr.DIVIDE).all())

    def test_disc_radius_is_the_radius(self):
        Ld = discs(self.sc)[self.sc.valid]
        self.assertGreaterEqual(Ld.min(), self.R - 0.75)
        self.assertLessEqual(Ld.max(), self.R)


class Rectangle(unittest.TestCase):
    """a x b rectangle with supply banks all round. A ray from a long side ends on the centre line
    (L = a / 2) or, within a / 2 of a corner, on the diagonal from that corner (L = its distance
    from the short side); a ray from a short side ends on a diagonal (L = its distance from the
    long side). The largest disc that holds a cell has radius a / 2, or x + y + sqrt(2 x y) for a
    cell at (x, y) from a corner where that is smaller."""
    a, b = 60.0, 200.0

    def check(self, angle):
        sc, Xs, Ys = rectangle(self.a, self.b, angle)
        L, why = rays(sc)
        exact = np.where(Ys < Xs, np.minimum(Xs, self.a / 2), Ys)
        clear = sc.valid & (np.abs(Xs - Ys) > 1.0)                           # not within a cell of a diagonal
        err = np.abs(L - exact)[clear]
        self.assertLess(err.max(), 0.6)
        self.assertLess(np.percentile(err, 99), 0.1)
        self.assertTrue((why[sc.valid & ((Xs > 1) | (Ys > 1))] == tr.DIVIDE).all())   # a corner cell may leave the platform first
        self.assertLess(np.count_nonzero(why[sc.valid] != tr.DIVIDE), 9)
        angle = tr.ray_lengths(sc.valid, sc.frame, sc.idx, sc.mid, sc.tan, sc.half)[2]
        middle = sc.valid & (Xs > self.a / 2 + 5) & (np.abs(Ys - self.a / 4) < 10)     # rays that end on the centre line
        self.assertGreater(np.nanmin(angle[middle]), 178.0)                            # meet the opposite bank head on
        self.assertTrue(np.isnan(angle[~sc.valid]).all())
        # reference walk
        r, c = np.nonzero(clear)
        r, c = r[::23], c[::23]
        Lp, _ = walk(sc, r, c)
        self.assertLess(np.abs(Lp - exact[r, c]).max(), 0.6)
        self.assertLess(np.percentile(np.abs(Lp - L[r, c]), 99), 0.15)
        # discs: an upper value
        Ld = discs(sc)
        disc = np.minimum(self.a / 2, Xs + Ys + np.sqrt(2 * np.clip(Xs * Ys, 0, None)))
        gap = (Ld - disc)[sc.valid]
        self.assertGreater(gap.min(), -0.75)
        self.assertLess(gap.max(), 7.0)                                      # near the corners, see transects._disc_window
        self.assertLess(gap.mean(), 0.3)
        self.assertEqual(np.count_nonzero(Ld[sc.valid] < L[sc.valid] - tr.TOL_M), 0)
        return sc

    def test_along_the_grid(self):
        sc = self.check(0.0)
        values, lengths, angles, _ = tr.divide_pairs(sc.d, sc.idx, sc.mid, sc.frame)
        # centre line b - a, and four diagonals less the first 5 m, where the two bank points are within 5 m
        expected = (self.b - self.a) + 4 * (np.sqrt(2) * self.a / 2 - tr.JUMP_M)
        self.assertAlmostEqual(lengths.sum(), expected, delta=0.03 * expected)
        self.assertAlmostEqual(values.max(), self.a / 2, delta=0.05)
        peak, inner = tr.strict_peaks(sc.d)
        self.assertEqual(int(peak.sum()), 0)                                 # the centre line is level: no strict peak

    def test_turned_by_17_degrees(self):
        self.check(17.0)

    def test_turned_by_31_degrees(self):
        self.check(31.0)


class PlatformEdge(unittest.TestCase):
    """One supply bank (y = 0). Rays and discs stop where the platform stops."""

    def test_ray_ends_at_an_upland_edge(self):
        sc = scene(lambda x, y: (y > 0) & (y < 50) & (x > 50) & (x < 350), [[(-10, 0), (410, 0)]])
        L, why = rays(sc)
        v = sc.valid
        self.assertTrue((why[v] == tr.EDGE).all())
        np.testing.assert_allclose(L[v], 49.5, atol=0.26)                    # last platform row at y = 49; cell edge at 49.5
        self.assertTrue(np.isnan(tr.ray_lengths(sc.valid, sc.frame, sc.idx, sc.mid, sc.tan, sc.half)[2][v]).all())
        Lp, whyp = walk(sc, *[a[::41] for a in np.nonzero(v)])
        np.testing.assert_allclose(Lp, 49.5, atol=0.26)
        self.assertTrue((whyp == tr.EDGE).all())
        Ld = discs(sc)[v]
        np.testing.assert_allclose(Ld, 49.0, atol=0.01)                      # largest distance to the supply bank on the platform

    def test_ray_ends_at_ground_that_is_not_platform(self):
        hole = lambda x, y: (x > 180) & (x < 220) & (y > 20) & (y < 30)     # noqa: E731
        sc = scene(lambda x, y: (y > 0) & (y < 50) & (x > 50) & (x < 350) & ~hole(x, y), [[(-10, 0), (410, 0)]])
        L, why = rays(sc)
        below = sc.valid & (sc.x > 182) & (sc.x < 218) & (sc.y < 20)
        np.testing.assert_allclose(L[below], 20.5, atol=0.26)                # last platform row below the hole at y = 20
        away = sc.valid & ((sc.x < 170) | (sc.x > 230))
        np.testing.assert_allclose(L[away], 49.5, atol=0.26)

    def test_disc_does_not_reach_across_ground_that_is_not_platform(self):
        # platform 0 < y < 30 and 40 < y < 100, one island id; the strip between is not platform
        sc = scene(lambda x, y: (x > 50) & (x < 350) & (((y > 0) & (y < 30)) | ((y > 40) & (y < 100))), [[(-10, 0), (410, 0)]])
        Ld = discs(sc)
        near = sc.valid & (sc.y < 30)
        self.assertLessEqual(Ld[near].max(), 30.0)                           # without the rule the far block would lend 99 m
        self.assertGreaterEqual(Ld[near].min(), 29.0 - 0.75)
        far = sc.valid & (sc.y > 40)
        np.testing.assert_allclose(Ld[far], 99.0, atol=0.01)
        L, why = rays(sc)
        np.testing.assert_allclose(L[near], 29.5, atol=0.26)
        self.assertTrue((why[near] == tr.EDGE).all())


class Irregular(unittest.TestCase):
    def test_fast_rays_follow_the_reference_walk(self):
        import shapely
        rng = np.random.default_rng(3)                                       # a star with 40 corners, 45 to 110 m from its centre
        ang = np.sort(rng.uniform(0, 2 * np.pi, 40))
        rad = rng.uniform(45, 110, 40)
        poly = shapely.Polygon(np.c_[200 + rad * np.cos(ang), 60 + rad * np.sin(ang)])
        frame = tr.Frame(-20.0, 180.0, G)
        r, c = np.mgrid[0:300, 0:460]
        x, y = frame.xy(r, c)
        valid = shapely.contains_xy(poly, x, y)
        mid, tan, half = tr.bank_frames([poly.exterior], bk.STEP_M)
        idx, d = tr.nearest_piece(valid, frame, mid)
        L, why, angle = tr.ray_lengths(valid, frame, idx, mid, tan, half)
        self.assertEqual(int(np.count_nonzero(why[valid] == tr.UNFINISHED)), 0)
        self.assertEqual(int(np.count_nonzero(why[valid] == 0)), 0)
        self.assertTrue(np.isfinite(angle[valid & (why == tr.DIVIDE)]).all())
        rr, cc = np.nonzero(valid)
        rr, cc = rr[::29], cc[::29]
        Lp, whyp, anglep = tr.ray_lengths_plain(valid, frame, mid, tan, half, rr, cc)
        gap = np.abs(Lp - L[rr, cc])
        self.assertGreater((gap <= 0.5).mean(), 0.99)
        self.assertGreater((why[rr, cc] == whyp).mean(), 0.99)
        # every cell lies between the bank and the end of its ray, and the disc is not below the ray:
        # a ray end is bracketed to 0.25 m, where the other bank can be nearer by the tolerance and 0.5 m more
        self.assertTrue((np.fmax(L, d)[valid] >= d[valid]).all())
        Ld = tr.disc_lengths(d, valid.astype(np.int16), {1: (0, 300, 0, 460)}, G)
        self.assertEqual(int(np.count_nonzero(Ld[valid] < L[valid] - tr.TOL_M - 0.5)), 0)
        self.assertLess(np.count_nonzero(Ld[valid] < L[valid] - tr.TOL_M) / valid.sum(), 0.01)


class Peaks(unittest.TestCase):
    def test_strict_peaks(self):
        d = np.full((7, 7), np.nan, dtype=np.float32)
        d[1:6, 1:6] = 1.0
        d[3, 3] = 2.0                                                        # one peak with eight platform neighbours
        peak, inner = tr.strict_peaks(d)
        self.assertEqual(sorted(zip(*np.nonzero(peak))), [(3, 3)])
        self.assertTrue(inner[3, 3])
        d[1, 1] = 3.0                                                        # a peak in the corner: neighbours off the platform
        peak, inner = tr.strict_peaks(d)
        self.assertEqual(sorted(zip(*np.nonzero(peak))), [(1, 1), (3, 3)])
        self.assertFalse(inner[1, 1])
        d[3, 4] = 2.0                                                        # two equal neighbours: neither is a strict peak
        peak, _ = tr.strict_peaks(d)
        self.assertEqual(sorted(zip(*np.nonzero(peak))), [(1, 1)])

    def test_weighted_quantiles(self):
        v = np.array([10.0, 20.0, 30.0])
        w = np.array([1.0, 1.0, 2.0])
        np.testing.assert_array_equal(tr.weighted_quantiles(v, w, [0.2, 0.5, 0.6, 1.0]), [10.0, 20.0, 30.0, 30.0])


class ToCells(unittest.TestCase):
    def test_blocks_take_their_sampled_cell_and_gaps_the_nearest_one(self):
        L1 = np.array([[10.0, np.nan], [30.0, 40.0]], dtype=np.float32)       # 1 m grid; one sampled cell is not platform
        valid = np.isfinite(L1)
        Lf = tr.fill_nearest(L1, valid)
        self.assertEqual(float(Lf[0, 1]), 10.0)                              # the first of the nearest sampled cells
        fine = tr.upsample(Lf, 0, 4, 0, 4, 2)
        np.testing.assert_array_equal(fine[:2, :2], 10.0)
        np.testing.assert_array_equal(fine[2:, 2:], 40.0)
        np.testing.assert_array_equal(tr.upsample(Lf, 1, 3, 1, 3, 2), fine[1:3, 1:3])
        orig = np.ones((4, 4), dtype=bool)
        orig[0, 0] = False
        d = np.full((4, 4), 5.0, dtype=np.float32)
        d[3, 3] = 55.0                                                       # a cell farther than the L of its block
        Lc = lb.lengths_on_cells(Lf, orig, d[orig])
        self.assertEqual(Lc.size, 15)
        np.testing.assert_array_equal(Lc, np.maximum(fine, d)[orig])
        self.assertEqual(float(Lc[-1]), 55.0)

    def test_by_island(self):
        unit = np.array([2, 1, 2, 2, 5], dtype=np.int16)
        got = {uid: x.tolist() for uid, (x,) in lb.by_island(unit, np.arange(5.0))}
        self.assertEqual(got, {1: [1.0], 2: [0.0, 2.0, 3.0], 5: [4.0]})


class Statistics(unittest.TestCase):
    """On the strip of the Stage 05 tests (half-width 50 m) the local L is the single L, so the
    Local L routines must return the Single L values, and those of Stage 06."""
    L = 50.0

    @classmethod
    def setUpClass(cls):
        _, cls.s, d = strip(cls.L, 400.0)
        cls.d_o = d[cls.s.orig]
        cls.order = np.argsort(cls.d_o, kind='stable')
        cls.ds = cls.d_o[cls.order]
        cls.k_far = cls.ds.size - dl.count_far(cls.ds, 30.0)                  # 'beyond' at 30 m for this test
        cls.large = np.ones(cls.ds.size - cls.k_far, dtype=bool)

    def tables(self, model, ws, x, scale):
        return lb.case_tables(model, ws, np.sort(x), x[self.order], scale, self.ds, self.k_far, self.large)

    def test_uniform_local_L_returns_single_L_and_stage_06(self):
        for ws in lb.W_S:
            lam = dl.lam(ws)
            single, dist, depo = self.tables('single_L', ws, self.d_o, self.L / lam)
            local, dist_l, depo_l = self.tables('local_L_ray', ws, self.d_o / np.float32(self.L), 1.0 / lam)
            for k, v in single.items():
                if isinstance(v, float) and k != 'C_floor':
                    self.assertAlmostEqual(local[k], v, places=5, msg=k)
            self.assertEqual(single['C_floor'], 0.0)
            self.assertAlmostEqual(local['C_floor'], np.exp(-lam), places=12)
            for a, b in zip(dist, dist_l):
                self.assertAlmostEqual(a['share_below'], b['share_below'], places=6)
            for a, b in zip(depo, depo_l):
                self.assertAlmostEqual(a['deposition_share_within'], b['deposition_share_within'], places=6)
            ref = c6.case_tables(self.ds, [], 3.0, 'b', ws, self.L, self.L)[0]
            for k, v in ref.items():
                if k in single and isinstance(v, float):
                    self.assertAlmostEqual(single[k], v, places=12, msg=k)

    def test_cells_beyond_a_distance(self):
        ws = lb.W_S_MAIN
        L_D = self.L / dl.lam(ws)
        row = self.tables('single_L', ws, self.d_o, L_D)[0]
        far = self.d_o[self.d_o > 30.0].astype(np.float64)
        self.assertAlmostEqual(row['area_share_beyond_L'], far.size / self.d_o.size, places=12)
        self.assertAlmostEqual(row['mean_C_beyond_L'], np.exp(-far / L_D).mean(), places=12)
        self.assertAlmostEqual(row['median_C_beyond_L'], np.median(np.exp(-far / L_D)), places=12)
        total = np.exp(-self.d_o.astype(np.float64) / L_D).sum()
        self.assertAlmostEqual(row['deposition_share_beyond_L'], np.exp(-far / L_D).sum() / total, places=10)
        self.assertEqual(row['mean_C_beyond_L_large_islands'], row['mean_C_beyond_L'])

    def test_local_L_never_falls_below_its_floor(self):
        ws = lb.W_S_MAIN
        lam = dl.lam(ws)
        x = self.d_o / np.maximum(np.float32(20.0), self.d_o)                # a local L of 20 m, or the distance where larger
        row = self.tables('local_L_ray', ws, x, 1.0 / lam)[0]
        self.assertAlmostEqual(row['C_p05'], np.exp(-lam), places=6)
        self.assertEqual(row['share_C_lt_0.1'], 0.0)                         # exp(-Lambda) = 0.119 at the main settling velocity
        self.assertGreater(row['share_C_lt_0.2'], 0.0)

    def test_island_row_and_length_statistics(self):
        x = np.array([0.0, 1.0, 2.0], dtype=np.float32)
        row = lb.island_row('local_L_ray', 1e-4, 7, x, 1.0, L=np.array([10.0, 20.0, 60.0], dtype=np.float32))
        self.assertAlmostEqual(row['mean_C'], np.exp(-x.astype(float)).mean(), places=12)
        self.assertAlmostEqual(row['median_C'], np.exp(-1.0), places=12)
        self.assertEqual((row['island'], row['cells'], row['mean_L_m'], row['median_L_m']), (7, 3, 30.0, 20.0))
        Lc = np.arange(1, 101, dtype=np.float32)                             # 1 ... 100 m, one cell each
        stats, dist = lb.length_stats('local_L_ray', Lc, 82.0)
        self.assertEqual((stats['L_p05_m'], stats['L_p50_m'], stats['L_p95_m'], stats['max_L_m']), (5.0, 50.0, 95.0, 100.0))
        self.assertAlmostEqual(stats['mean_L_m'], 50.5, places=9)
        self.assertAlmostEqual(stats['harmonic_mean_L_m'], 100 / (1.0 / np.arange(1, 101)).sum(), places=6)
        self.assertAlmostEqual(stats['share_L_gt_single_L'], 0.18, places=12)
        self.assertAlmostEqual(next(r['share_below'] for r in dist if r['L_m'] == 50.0), 0.50, places=12)

    def test_stage_06_regression_reports_a_changed_value(self):
        row = c6.case_tables(self.ds, [], 3.0, 'b', dl.W_S[0], self.L, self.L)[0]
        committed = [{k: (f'{v:.6g}' if isinstance(v, float) else str(v)) for k, v in row.items()}]
        n, bad = lb.stage06_differences([row], committed)
        self.assertEqual((n, bad), (len(row) - 3, []))
        committed[0]['mean_C'] = f"{row['mean_C'] * 1.001:.6g}"
        n, bad = lb.stage06_differences([row], committed)
        self.assertEqual(len(bad), 1)
        self.assertIn('mean_C', bad[0])

    def test_ray_end_table(self):
        L = np.array([10.0, 20.0, 30.0, 40.0], dtype=np.float32)
        why = np.array([tr.EDGE, tr.DIVIDE, tr.DIVIDE, tr.DIVIDE], dtype=np.uint8)
        angle = np.array([np.nan, 20.0, 100.0, 180.0], dtype=np.float32)
        rows = {r['end']: r for r in lb.ray_end_rows(L, why, angle)}
        self.assertEqual(rows['edge of the platform']['share_of_cells'], 0.25)
        self.assertEqual((rows['divide']['share_of_cells'], rows['divide']['mean_L_m']), (0.75, 30.0))
        self.assertEqual(rows['divide, other bank beside the ray (below 90 deg)']['share_of_cells'], 0.25)
        self.assertEqual(rows['divide, other bank facing the ray (90 deg or more)']['median_L_m'], 35.0)
        self.assertEqual(rows['divide, 150 to 180 deg']['share_of_cells'], 0.25)       # 180 itself is counted
        self.assertEqual(sum(v['share_of_cells'] for k, v in rows.items() if ' to ' in k), 0.75)

    def test_divide_summary(self):
        row = lb.summary_row('divide line', np.array([10.0, 20.0, 30.0]), np.array([1000.0, 1000.0, 2000.0]), unit='km')
        self.assertEqual((row['size'], row['mean_m'], row['p50_m'], row['max_m']), (4.0, 22.5, 20.0, 30.0))
        row = lb.summary_row('peaks, all', np.array([30.0, 10.0, 20.0, 40.0], dtype=np.float32))
        self.assertEqual((row['size'], row['mean_m'], row['p50_m'], row['max_m']), (4.0, 25.0, 30.0, 40.0))
        shares = [r['share'] for r in lb.class_rows('peaks, all', np.array([1.0, 7.0, 7.5, 150.0]))]
        self.assertEqual(shares, [0.25, 0.5, 0.0, 0.0, 0.0, 0.25, 0.0])


class Comparison(unittest.TestCase):
    def test_tolerances(self):
        key = ('check',)
        ref = [{'check': 'reference walk, same rule', 'mean_C': '0.318352', 'p99_abs_difference_m': '0.14867', 'share_of_cells': ''}]

        def differences(**changed):
            return c7.compare_tables('ray_checks.csv', ref, [{**ref[0], **changed}], key)[1]

        self.assertEqual(differences(), [])
        self.assertEqual(differences(mean_C='0.318354'), [])                 # within 1e-5
        self.assertEqual(len(differences(mean_C='0.31836')), 1)              # 2.5e-5 apart
        self.assertEqual(differences(p99_abs_difference_m='0.14979'), [])    # a millimetre: within the 0.01 m of this column
        self.assertEqual(len(differences(p99_abs_difference_m='0.16')), 1)
        self.assertEqual(len(differences(p99_abs_difference_m='')), 1)       # a missing value is a difference
        self.assertEqual(len(c7.compare_tables('metrics.csv', [{'check': 'a', 'p99_abs_difference_m': '0.14867'}],
                                               [{'check': 'a', 'p99_abs_difference_m': '0.14979'}], key)[1]), 1)   # this table only
        n, bad = c7.compare_tables('ray_checks.csv', ref, [{**ref[0], 'check': 'another'}], key)
        self.assertEqual((n, len(bad)), (1, 2))                              # a row that only one run has


if __name__ == '__main__':
    unittest.main()
