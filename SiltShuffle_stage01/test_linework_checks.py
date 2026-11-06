"""Synthetic checks for frame exclusion, duplicate length, and boundary overlap."""
import json
import unittest

from shapely.geometry import LineString, Polygon, box

from linework_checks import audit_lines


class LineworkChecksTest(unittest.TestCase):
    def test_external_frame_and_duplicate_directed_boundary_lines(self):
        platform = Polygon([(0, 0), (10, 0), (10, 10), (5, 12), (0, 10), (0, 0)])
        frame = LineString(box(-10, -10, 20, 20).exterior.coords)
        boundary = LineString(platform.exterior.coords)
        forward = LineString([(0, 0), (10, 0)])
        reverse = LineString([(10, 0), (0, 0)])
        pairs = [(90, frame), (7, boundary), (8, forward), (9, reverse)]
        before = [g.wkb for _, g in pairs]
        result = audit_lines(pairs, platform)
        self.assertEqual(result["feature_count"], 4)
        self.assertEqual(result["closed_count"], 2)
        self.assertEqual(result["excluded_frame_candidate_fids"], [90])
        self.assertAlmostEqual(result["excluded_frame_sum_length_m"], 120.0)
        self.assertEqual(result["exact_duplicate_feature_count"], 1)
        self.assertEqual(result["exact_duplicate_groups"], [[8, 9]])
        self.assertAlmostEqual(result["retained_sum_length_m"], platform.length + 20)
        self.assertAlmostEqual(result["retained_unique_noded_length_m"], platform.length)
        self.assertAlmostEqual(result["retained_sum_minus_unique_length_m"], 20)
        for row in result["precision_comparisons"]:
            self.assertAlmostEqual(row["line_common_fraction"], 1)
            self.assertAlmostEqual(row["boundary_common_fraction"], 1)
        self.assertEqual([g.wkb for _, g in pairs], before)
        json.dumps(result, allow_nan=False)

    def test_rectangular_platform_boundary_is_not_excluded(self):
        platform = box(0, 0, 10, 10)
        boundary = LineString(platform.exterior.coords)
        result = audit_lines([(0, boundary)], platform)
        self.assertEqual(len(result["axis_aligned_rectangle_features"]), 1)
        self.assertEqual(result["excluded_frame_candidate_fids"], [])
        self.assertAlmostEqual(result["retained_unique_noded_length_m"], 40)

    def test_empty_line_input_has_no_invented_fractions(self):
        result = audit_lines([], box(0, 0, 10, 10))
        self.assertEqual(result["retained_unique_noded_length_m"], 0)
        for row in result["precision_comparisons"]:
            self.assertIsNone(row["line_common_fraction"])
            self.assertEqual(row["boundary_common_fraction"], 0)

    def test_invalid_platform_is_rejected(self):
        with self.assertRaises(ValueError):
            audit_lines([], Polygon([(0, 0), (10, 10), (10, 0), (0, 10), (0, 0)]))


if __name__ == "__main__":
    unittest.main()
