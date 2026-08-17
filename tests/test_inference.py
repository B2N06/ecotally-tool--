import unittest

from ecotally.inference import (
    bray_curtis_permdisp,
    one_way_permanova,
    one_way_permdisp,
    permutation_group_difference,
)


class InferenceTests(unittest.TestCase):
    def test_group_test_is_reproducible_and_directional(self):
        values = {"a1": 1, "a2": 2, "b1": 8, "b2": 9}
        groups = {"a1": "control", "a2": "control", "b1": "restored", "b2": "restored"}
        first = permutation_group_difference(
            values, groups, metric="richness", permutations=100, seed=42
        )
        second = permutation_group_difference(
            values, groups, metric="richness", permutations=100, seed=42
        )
        self.assertEqual(first, second)
        self.assertEqual(first["group_a"], "control")
        self.assertEqual(first["group_b"], "restored")
        self.assertEqual(first["difference_b_minus_a"], 7)
        self.assertTrue(0 < first["p_value"] <= 1)

    def test_group_test_requires_exactly_two_groups(self):
        with self.assertRaises(ValueError):
            permutation_group_difference(
                {"a": 1}, {"a": "only"}, metric="shannon", permutations=10
            )
        with self.assertRaises(ValueError):
            permutation_group_difference(
                {"a": 1, "b": 2, "c": 3},
                {"a": "one", "b": "two", "c": "three"},
                metric="shannon",
                permutations=10,
            )

    def test_one_way_permanova_matches_hand_calculation(self):
        communities = {
            "a1": {"x": 10, "y": 0},
            "a2": {"x": 9, "y": 1},
            "b1": {"x": 1, "y": 9},
            "b2": {"x": 0, "y": 10},
        }
        groups = {"a1": "A", "a2": "A", "b1": "B", "b2": "B"}
        result = one_way_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
        )
        self.assertAlmostEqual(result.sum_squares_total, 0.82)
        self.assertAlmostEqual(result.sum_squares_within, 0.01)
        self.assertAlmostEqual(result.sum_squares_between, 0.81)
        self.assertAlmostEqual(result.pseudo_f, 162.0)
        self.assertAlmostEqual(result.r_squared, 81 / 82)
        self.assertAlmostEqual(result.p_value, 1 / 3)
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 6)
        self.assertEqual(
            result.group_rows(),
            [
                {"group_by": "treatment", "group": "A", "site_count": 2},
                {"group_by": "treatment", "group": "B", "site_count": 2},
            ],
        )

    def test_permanova_requires_replication_and_variation(self):
        with self.assertRaisesRegex(ValueError, "at least two non-empty sites"):
            one_way_permanova(
                {"a": {"x": 2}, "b": {"y": 2}},
                {"a": "A", "b": "B"},
                group_by="habitat",
                permutations=99,
            )
        with self.assertRaisesRegex(ValueError, "identical"):
            one_way_permanova(
                {
                    "a1": {"x": 2},
                    "a2": {"x": 2},
                    "b1": {"x": 2},
                    "b2": {"x": 2},
                },
                {"a1": "A", "a2": "A", "b1": "B", "b2": "B"},
                group_by="habitat",
                permutations=99,
            )

    def test_centroid_permdisp_matches_scikit_bio_documented_example(self):
        distances = [
            [0, 0.5, 0.75, 1, 0.66, 0.33],
            [0.5, 0, 0.25, 0.33, 0.77, 0.61],
            [0.75, 0.25, 0, 0.1, 0.44, 0.55],
            [1, 0.33, 0.1, 0, 0.75, 0.88],
            [0.66, 0.77, 0.44, 0.75, 0, 0.77],
            [0.33, 0.61, 0.55, 0.88, 0.77, 0],
        ]
        result = one_way_permdisp(
            distances,
            ["G1", "G1", "G1", "G2", "G2", "G2"],
            group_by="treatment",
            sites=["s1", "s2", "s3", "s4", "s5", "s6"],
            permutations=99,
        )
        self.assertAlmostEqual(result.f_value, 3.670816, places=6)
        self.assertEqual(result.coordinate_space, "positive_pcoa_axes")
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 20)
        self.assertEqual(len(result.group_rows()), 2)
        self.assertEqual(result.site_rows()[0]["site"], "s1")

        scaled = one_way_permdisp(
            [[value * 1e-8 for value in row] for row in distances],
            ["G1", "G1", "G1", "G2", "G2", "G2"],
            group_by="treatment",
            permutations=99,
        )
        self.assertAlmostEqual(scaled.f_value, result.f_value, places=9)
        self.assertEqual(scaled.p_value, result.p_value)

    def test_permdisp_monte_carlo_is_reproducible(self):
        coordinates = [0.0, 0.1, 0.4, 0.9, 1.5, 3.0, 3.2, 3.6, 4.1, 5.0]
        distances = [
            [abs(first - second) for second in coordinates]
            for first in coordinates
        ]
        labels = ["A"] * 5 + ["B"] * 5
        first = one_way_permdisp(
            distances,
            labels,
            group_by="habitat",
            permutations=99,
            seed=42,
        )
        second = one_way_permdisp(
            distances,
            labels,
            group_by="habitat",
            permutations=99,
            seed=42,
        )
        self.assertEqual(first, second)
        self.assertEqual(first.permutation_mode, "monte_carlo")

    def test_bray_curtis_permdisp_reports_exclusions(self):
        communities = {
            "a1": {"x": 9, "y": 1},
            "a2": {"x": 7, "y": 3},
            "a3": {"x": 6, "y": 4},
            "b1": {"x": 4, "y": 6},
            "b2": {"x": 2, "y": 8},
            "b3": {"x": 1, "y": 9},
            "empty": {"x": 0, "y": 0},
        }
        groups = {site: site[0].upper() for site in communities}
        result = bray_curtis_permdisp(
            communities,
            groups,
            group_by="habitat",
            permutations=99,
        )
        self.assertEqual(result.site_count, 6)
        self.assertEqual(result.excluded_site_count, 1)


if __name__ == "__main__":
    unittest.main()
