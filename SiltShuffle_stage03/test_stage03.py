"""Synthetic tests for Stage 03 (width rule, centerlines, Strahler order).

Run from the repository root:
    python -m unittest discover -s SiltShuffle_stage03 -p 'test_*.py' -v
"""
import sys
import unittest
from pathlib import Path

import numpy as np
import shapely
from shapely.geometry import LineString, Polygon, box

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import centerline_order as co  # noqa: E402
import order_width_analysis as owa  # noqa: E402
import width_pruning as wp  # noqa: E402

H = 0.5


def creek(coords, w):
    return LineString(coords).buffer(w / 2, cap_style='round', quad_segs=8)


def synthetic_marsh():
    """Island above a 40 m channel (y 0-40) with one order-3 creek tree and one order-1 creek."""
    platform = box(-50, 40, 450, 350).union(box(-50, -100, 450, 0))
    tree = [creek([(200, 30), (200, 180)], 6),
            creek([(200, 180), (150, 230)], 3), creek([(200, 180), (250, 230)], 3),
            creek([(150, 230), (125, 265)], 1.5), creek([(150, 230), (165, 270)], 1.5),
            creek([(250, 230), (235, 270)], 1.5), creek([(250, 230), (280, 262)], 1.5)]
    single = creek([(80, 30), (90, 120)], 2.0)
    return platform.difference(shapely.union_all(tree + [single]))


def build(platform, bounds=(0, -30, 400, 300), pad_m=50):
    grid = co.Grid.from_bounds(*bounds, H)
    water, land, excl = co.water_mask(grid, platform, None, speck_m2=25)
    sk = co.channel_skeleton(water, pad_px=int(pad_m / H))
    G = co.skeleton_graph(sk, grid)
    x, y = grid.xy(G.graph['rr'], G.graph['cc'])
    parts = wp.polygon_parts(platform)
    co.attach_half_widths(G, co.nearest_distance(x, y, co.boundary_tree(parts)))
    co.prune_spurs(G, protect=co.border_nodes(G))
    co.classify(G, co.border_nodes(G))
    return grid, water, G


class StrahlerOrder(unittest.TestCase):
    def test_orders_and_classes(self):
        grid, water, G = build(synthetic_marsh())
        rows = co.edge_table(G)
        trees = [r for r in rows if r['cls'] == 'tree']
        core = [r for r in rows if r['cls'] == 'core']
        self.assertTrue(core, 'the 40 m channel crossing the domain must be a loop channel')
        self.assertTrue(all(r['width_median_m'] > 30 for r in core))
        orders = sorted(r['order'] for r in trees)
        self.assertEqual(orders, [1, 1, 1, 1, 1, 2, 2, 3])
        by_order = {o: [r['width_median_m'] for r in trees if r['order'] == o] for o in (1, 2, 3)}
        self.assertAlmostEqual(np.median(by_order[3]), 6.0, delta=0.5)
        self.assertTrue(all(abs(w - 3.0) < 0.5 for w in by_order[2]))
        self.assertTrue(all(w < 2.6 for w in by_order[1]))

    def test_streams(self):
        _, _, G = build(synthetic_marsh())
        st = co.streams(G)
        counts = {o: sum(1 for s in st if s['order'] == o) for o in (1, 2, 3)}
        self.assertEqual(counts, {1: 5, 2: 2, 3: 1})


class LoopsAndSpurs(unittest.TestCase):
    def test_island_ring_is_core_and_blind_creek_is_tree(self):
        outer = box(-100, -100, 500, 500)
        island = box(100, 100, 300, 300)
        ring_water = island.buffer(10, join_style='mitre')
        links = creek([(-150, 200), (95, 200)], 8).union(creek([(305, 200), (550, 200)], 8))
        platform = outer.difference(ring_water.union(links)).union(
            island.difference(creek([(200, 95), (200, 180)], 3)))
        grid, water, G = build(platform, bounds=(50, 50, 350, 350), pad_m=20)
        rows = co.edge_table(G)
        self.assertTrue(any(r['cls'] == 'core' for r in rows))
        trees = [r for r in rows if r['cls'] == 'tree']
        self.assertEqual(len(trees), 1)
        self.assertEqual(trees[0]['order'], 1)

    def test_bank_bump_is_pruned_but_short_creek_kept(self):
        platform = box(-50, 20, 450, 300).union(box(-50, -100, 450, -20))
        bump = Polygon([(100, 20), (104, 23), (108, 20)])          # 3 m deep notch in the bank
        short_creek = creek([(300, 18), (300, 34)], 2.0)            # reaches 14 m beyond the bank
        platform = platform.difference(bump).difference(short_creek)
        grid, water, G = build(platform, bounds=(0, -40, 400, 100), pad_m=40)
        trees = [r for r in co.edge_table(G) if r['cls'] == 'tree']
        self.assertEqual(len(trees), 1)
        self.assertGreater(trees[0]['length_m'], 20)


class WidthBias(unittest.TestCase):
    def test_width_of_straight_channels(self):
        for w_true in (1.5, 4.0, 9.0):
            for angle in (0, 27, 45):
                a = np.deg2rad(angle)
                d = np.array([np.cos(a), np.sin(a)])
                c = np.array([100.2, 100.1])
                ch = LineString([c - 60 * d, c + 60 * d]).buffer(w_true / 2, cap_style='flat')
                plat = box(0, 0, 200, 200).difference(ch)
                grid = co.Grid.from_bounds(30, 30, 170, 170, H)
                water, _, _ = co.water_mask(grid, plat, None, speck_m2=0)
                sk = co.channel_skeleton(water, 0)
                rr, cc = np.nonzero(sk)
                x, y = grid.xy(rr, cc)
                inner = np.abs((x - c[0]) * d[0] + (y - c[1]) * d[1]) < 30
                r = co.nearest_distance(x[inner], y[inner], co.boundary_tree(wp.polygon_parts(plat)))
                est = np.median(2 * r) + H / 2
                self.assertAlmostEqual(est, w_true, delta=0.35, msg=f'w={w_true} angle={angle}')


class WidthRule(unittest.TestCase):
    def setUp(self):
        base = box(0, 0, 400, 200)
        narrow = creek([(50, -5), (50, 120)], 2.0)
        wide = creek([(150, -5), (150, 120)], 8.0)
        # 1 m mouth, then a 4 m wide creek: trapped remnant at w = 2 (4 < 3*2) -> filled
        throat = creek([(250, -5), (250, 20)], 1.0).union(creek([(250, 20), (250, 120)], 4.0))
        # 1 m gap into a 30 m wide pond-like reach: kept for review at w = 2 (30 >= 6)
        pond = creek([(350, -5), (350, 30)], 1.0).union(box(335, 30, 365, 90))
        plat = base.difference(shapely.union_all([narrow, wide, throat, pond]))
        self.fp = wp.clean_footprint(plat)

    def test_closing_removes_narrow_channels_only(self):
        pn = wp.width_prune(self.fp, 4.0)
        g = pn.platform
        self.assertTrue(g.contains(shapely.Point(50, 60)))          # 2 m creek filled
        self.assertFalse(g.contains(shapely.Point(150, 60)))        # 8 m creek kept

    def test_trapped_remnants(self):
        pn = wp.width_prune(self.fp, 2.0, fill_factor=3.0)
        g = pn.platform
        self.assertTrue(g.contains(shapely.Point(250, 80)))         # narrow remnant filled
        self.assertFalse(g.contains(shapely.Point(350, 60)))        # wide body kept as water
        self.assertEqual(len(pn.trapped_kept), 1)
        self.assertGreaterEqual(pn.trapped_kept_width_m[0], 6.0)

    def test_nested_thresholds(self):
        a = wp.width_prune(self.fp, 2.0).platform
        b = wp.width_prune(self.fp, 5.0).platform
        self.assertLess(a.difference(b).area, 0.1)   # polygonal disks: nested to numerical precision

    def test_slivers_and_holes(self):
        fp = wp.clean_footprint(shapely.MultiPolygon([box(0, 0, 100, 100).difference(box(40, 40, 60, 60)),
                                                     box(200, 0, 200.5, 0.5)]))
        self.assertEqual(fp.n_islands, 1)
        self.assertEqual(fp.sliver_parts_dropped, 1)
        self.assertAlmostEqual(fp.excluded.area, 400.0, places=6)
        pn = wp.width_prune(fp, 30.0)                                 # hole narrower than w stays excluded
        self.assertFalse(pn.platform.contains(shapely.Point(50, 50)))


class OrderRuleAndStability(unittest.TestCase):
    def test_order_pruned_removes_twigs_not_receiving_channels(self):
        plat = synthetic_marsh()
        grid, water, G = build(plat)
        area = owa.TestArea(window=(0, -30, 400, 300), grid=grid, water=water, land=~water,
                            excluded=np.zeros_like(water), in_window=grid.window_mask(0, -30, 400, 300),
                            islands=wp.polygon_parts(plat), G=G,
                            edges=owa.annotate_edges(G, (0, -30, 400, 300)), spurs_removed=0)
        rem1 = owa.order_pruned(area, 1)
        x, y = grid.xy(np.arange(grid.nrows)[:, None], np.arange(grid.ncols)[None, :])
        twig = (np.hypot(x - 125, y - 265) < 3) & water
        main = (y > 5) & (y < 35) & water
        branch = (np.hypot(x - 175, y - 205) < 1.0) & water
        self.assertTrue(rem1[twig].mean() > 0.5)
        self.assertEqual(int(rem1[main].sum()), 0)
        self.assertEqual(int(rem1[branch].sum()), 0)

    def test_order_drops_when_small_creeks_are_unmapped(self):
        plat = synthetic_marsh()
        grid, water, G = build(plat)
        area = owa.TestArea(window=(0, -30, 400, 300), grid=grid, water=water, land=~water,
                            excluded=np.zeros_like(water), in_window=grid.window_mask(0, -30, 400, 300),
                            islands=wp.polygon_parts(plat), G=G,
                            edges=owa.annotate_edges(G, (0, -30, 400, 300)), spurs_removed=0)
        s = owa.order_shift_without_small(area, 2.0)               # all 1.5 m twigs disappear
        self.assertAlmostEqual(s['share_order_lowered'], 1.0, places=6)


if __name__ == '__main__':
    unittest.main()
