import unittest
from itertools import permutations
from math import sqrt

from ecotally.association import (
    bray_curtis_environment_mantel,
    mantel_test,
)


class MantelAssociationTests(unittest.TestCase):
    def setUp(self):
        self.first = [
            [0, 1, 2],
            [1, 0, 3],
            [2, 3, 0],
        ]
        self.second = [
            [0, 2, 7],
            [2, 0, 6],
            [7, 6, 0],
        ]

    def test_matches_scikit_bio_documented_statistic_and_exact_reference(self):
        result = mantel_test(
            self.first,
            self.second,
            sites=["a", "b", "c"],
            permutations=99,
        )
        self.assertAlmostEqual(result.statistic, 0.7559289460184544)
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 6)

        def correlation(first, second):
            first_mean = sum(first) / len(first)
            second_mean = sum(second) / len(second)
            numerator = sum(
                (a - first_mean) * (b - second_mean) for a, b in zip(first, second)
            )
            denominator = sqrt(
                sum((value - first_mean) ** 2 for value in first)
                * sum((value - second_mean) ** 2 for value in second)
            )
            return numerator / denominator

        first_values = [1, 2, 3]
        observed = correlation(first_values, [2, 7, 6])
        reference_statistics = []
        for order in permutations(range(3)):
            values = [
                self.second[order[first]][order[second]]
                for first in range(2)
                for second in range(first + 1, 3)
            ]
            reference_statistics.append(correlation(first_values, values))
        reference_p = sum(
            abs(statistic) + 1e-12 >= abs(observed)
            for statistic in reference_statistics
        ) / len(reference_statistics)
        self.assertAlmostEqual(result.p_value, reference_p)

    def test_spearman_uses_average_ranks_and_is_scale_invariant(self):
        result = mantel_test(
            self.first,
            self.second,
            method="spearman",
            permutations=99,
        )
        self.assertAlmostEqual(result.statistic, 0.5)

        scaled = mantel_test(
            self.first,
            [[value * 1e-12 for value in row] for row in self.second],
            permutations=99,
        )
        unscaled = mantel_test(self.first, self.second, permutations=99)
        self.assertAlmostEqual(scaled.statistic, unscaled.statistic)
        self.assertEqual(scaled.p_value, unscaled.p_value)

    def test_distance_audit_uses_the_validated_symmetric_values(self):
        first = [row[:] for row in self.first]
        first[0][1] = 1.0 + 4e-11
        result = mantel_test(first, self.second, permutations=99)
        audited = result.pair_distances[0][2]
        self.assertAlmostEqual(audited, 1.0 + 2e-11, places=14)

    def test_restricted_exact_permutations_preserve_pairs(self):
        coordinates = [0.0, 0.3, 1.0, 1.4, 2.5, 3.2]
        first = [[abs(left - right) for right in coordinates] for left in coordinates]
        second_coordinates = [0.1, 0.8, 1.1, 2.0, 2.3, 4.0]
        second = [
            [abs(left - right) for right in second_coordinates]
            for left in second_coordinates
        ]
        result = mantel_test(
            first,
            second,
            sites=[f"s{index}" for index in range(6)],
            permutations=99,
            blocks=["p1", "p2", "p3", "p1", "p2", "p3"],
            permutation_block="pair",
        )
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 8)
        self.assertEqual(result.permutation_design.unique_permutations, 8)
        self.assertEqual(result.permutation_design.exchangeable_block_count, 3)
        self.assertEqual(len(result.permutation_block_rows()), 3)

    def test_monte_carlo_is_reproducible(self):
        first_coordinates = [float(index) for index in range(9)]
        second_coordinates = [0.0, 1.2, 1.9, 3.5, 3.7, 5.8, 5.9, 7.3, 9.0]
        first = [
            [abs(left - right) for right in first_coordinates]
            for left in first_coordinates
        ]
        second = [
            [abs(left - right) for right in second_coordinates]
            for left in second_coordinates
        ]
        first_result = mantel_test(
            first,
            second,
            permutations=99,
            seed=17,
        )
        second_result = mantel_test(
            first,
            second,
            permutations=99,
            seed=17,
        )
        self.assertEqual(first_result, second_result)
        self.assertEqual(first_result.permutation_mode, "monte_carlo")
        self.assertEqual(first_result.permutations_evaluated, 99)
        self.assertEqual(first_result.permutation_design.unique_permutations, 362880)

    def test_environment_wrapper_audits_values_distances_and_exclusions(self):
        communities = {
            "a": {"x": 8, "y": 2},
            "b": {"x": 6, "y": 4},
            "c": {"x": 2, "y": 8},
            "d": {"x": 1, "y": 9},
            "empty": {"x": 0, "y": 0},
            "missing": {"x": 5, "y": 5},
        }
        metadata = {
            "a": {"elevation": "100"},
            "b": {"elevation": "120"},
            "c": {"elevation": "180"},
            "d": {"elevation": "200"},
            "empty": {"elevation": "140"},
        }
        result = bray_curtis_environment_mantel(
            communities,
            metadata,
            environment_field="elevation",
            permutations=99,
        )
        self.assertEqual(result.site_count, 4)
        self.assertEqual(len(result.distance_rows()), 6)
        self.assertEqual(
            result.excluded_sites,
            (("empty", "empty_community"), ("missing", "missing_site_metadata")),
        )
        self.assertEqual(result.to_dict()["environment_min"], 100)
        self.assertEqual(result.to_dict()["environment_max"], 200)
        self.assertEqual(result.site_rows()[-1]["status"], "excluded")

    def test_invalid_environment_and_block_designs_are_rejected(self):
        communities = {
            "a": {"x": 4, "y": 1},
            "b": {"x": 3, "y": 2},
            "c": {"x": 1, "y": 4},
        }
        with self.assertRaisesRegex(ValueError, "non-numeric"):
            bray_curtis_environment_mantel(
                communities,
                {
                    "a": {"elevation": "low"},
                    "b": {"elevation": "2"},
                    "c": {"elevation": "3"},
                },
                environment_field="elevation",
                permutations=99,
            )
        with self.assertRaisesRegex(ValueError, "at least one block"):
            mantel_test(
                self.first,
                self.second,
                permutations=99,
                blocks=["a", "b", "c"],
                permutation_block="plot",
            )


if __name__ == "__main__":
    unittest.main()
