import unittest
from itertools import permutations
from math import sqrt

from ecotally.association import (
    EnvironmentVectorNotComputableError,
    bray_curtis_environment_mantel,
    bray_curtis_pcoa_envfit,
    fit_environment_vector,
    mantel_test,
)
from ecotally.inference import holm_adjust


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


class EnvironmentVectorTests(unittest.TestCase):
    def test_exact_linear_gradient_direction_and_exact_enumeration(self):
        # 5 sites in 2D: y = 3*x1 + 4*x2 (exact direction (0.6, 0.8), R² = 1).
        coords = [
            (-2.0, -1.0),
            (-1.0, 2.0),
            (0.0, 0.0),
            (1.0, -2.0),
            (2.0, 1.0),
        ]
        values = [3.0 * x + 4.0 * y for x, y in coords]
        result = fit_environment_vector(
            coords,
            values,
            environment_field="elevation",
            sites=["s1", "s2", "s3", "s4", "s5"],
            permutations=120,
        )
        self.assertEqual(result.axis_rank, 2)
        self.assertAlmostEqual(result.r_squared, 1.0, places=12)
        self.assertAlmostEqual(result.direction_coordinates[0], 0.6, places=12)
        self.assertAlmostEqual(result.direction_coordinates[1], 0.8, places=12)
        self.assertAlmostEqual(result.arrow_coordinates[0], 0.6, places=12)
        self.assertAlmostEqual(result.arrow_coordinates[1], 0.8, places=12)
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 120)

        # Independent exact enumeration of R² across all 5! = 120 permutations.
        def ols_r2(y_vals):
            n = len(coords)
            x1 = [c[0] for c in coords]
            x2 = [c[1] for c in coords]
            y_mean = sum(y_vals) / n
            yc = [v - y_mean for v in y_vals]
            # coords are centered and orthogonal: sum(x1)=0, sum(x2)=0, sum(x1*x2)=0
            b1 = sum(a * b for a, b in zip(x1, yc)) / sum(a * a for a in x1)
            b2 = sum(a * b for a, b in zip(x2, yc)) / sum(a * a for a in x2)
            fitted_ss = sum((b1 * a + b2 * c) ** 2 for a, c in zip(x1, x2))
            return fitted_ss / sum(v * v for v in yc)

        exceedances = sum(
            ols_r2([values[index] for index in order]) + 1e-12 >= 1.0
            for order in permutations(range(5))
        )
        self.assertAlmostEqual(result.p_value, exceedances / 120)

    def test_handles_rank_deficient_and_orthogonal_vectors(self):
        # Second axis is identically zero (rank 1).
        coords = [(-2.0, 0.0), (-1.0, 0.0), (1.0, 0.0), (2.0, 0.0)]
        result = fit_environment_vector(
            coords,
            [10.0, 20.0, 40.0, 50.0],
            environment_field="slope",
            permutations=99,
        )
        self.assertEqual(result.axis_rank, 1)
        self.assertAlmostEqual(result.r_squared, 1.0, places=12)
        self.assertAlmostEqual(result.direction_coordinates[0], 1.0, places=12)
        self.assertAlmostEqual(result.direction_coordinates[1], 0.0, places=12)

        # Zero correlation (symmetric values orthogonal to linear coordinate).
        ortho = fit_environment_vector(
            coords,
            [1.0, -1.0, -1.0, 1.0],
            environment_field="flat_corr",
            permutations=99,
        )
        self.assertEqual(ortho.r_squared, 0.0)
        self.assertEqual(ortho.direction_coordinates, (0.0, 0.0))
        self.assertEqual(ortho.arrow_coordinates, (0.0, 0.0))
        self.assertEqual(ortho.p_value, 1.0)

    def test_bray_curtis_pcoa_envfit_holm_family_and_not_computable(self):
        communities = {
            "s1": {"a": 10, "b": 0, "c": 0},
            "s2": {"a": 8, "b": 2, "c": 0},
            "s3": {"a": 4, "b": 6, "c": 0},
            "s4": {"a": 1, "b": 8, "c": 1},
            "s5": {"a": 0, "b": 3, "c": 7},
            "s6": {"a": 0, "b": 0, "c": 10},
            "empty": {"a": 0, "b": 0, "c": 0},
        }
        metadata = {
            "s1": {"elevation": "100", "moisture": "50", "constant": "5", "pair": "p1"},
            "s2": {"elevation": "120", "moisture": "40", "constant": "5", "pair": "p1"},
            "s3": {"elevation": "150", "moisture": "65", "constant": "5", "pair": "p2"},
            "s4": {"elevation": "180", "moisture": "35", "constant": "5", "pair": "p2"},
            "s5": {"elevation": "210", "moisture": "55", "constant": "5", "pair": "p3"},
            "s6": {"elevation": "240", "moisture": "45", "constant": "5", "pair": "p3"},
        }
        pairs = {site: values["pair"] for site, values in metadata.items()}
        comparisons = bray_curtis_pcoa_envfit(
            communities,
            metadata,
            environment_fields=["elevation", "moisture", "constant"],
            permutations=99,
            seed=0,
            permutation_blocks_by_site=pairs,
            permutation_block="pair",
        )
        self.assertEqual(len(comparisons), 3)
        rows = [comparison.to_dict() for comparison in comparisons]
        self.assertEqual(rows[0]["status"], "ok")
        self.assertEqual(rows[1]["status"], "ok")
        self.assertEqual(rows[2]["status"], "not_computable")
        self.assertEqual(rows[2]["p_value_raw"], "")
        self.assertEqual(rows[2]["p_value_adjusted"], "")
        self.assertTrue(all(row["adjustment_family_size"] == 3 for row in rows))
        self.assertEqual(rows[0]["permutations_evaluated"], 8)
        self.assertEqual(rows[0]["permutation_scheme"], "within_blocks")
        # Verify conservative Holm adjustment treats the not_computable field as p=1.
        expected_adjusted = holm_adjust(
            [float(rows[0]["p_value_raw"]), float(rows[1]["p_value_raw"]), 1.0]
        )
        self.assertAlmostEqual(float(rows[0]["p_value_adjusted"]), expected_adjusted[0])
        self.assertAlmostEqual(float(rows[1]["p_value_adjusted"]), expected_adjusted[1])
        # Verify empty site is audited as excluded.
        site_audit = comparisons[0].site_rows()
        excluded = [row for row in site_audit if row["status"] == "excluded"]
        self.assertEqual(len(excluded), 1)
        self.assertEqual(excluded[0]["site"], "empty")
        self.assertEqual(excluded[0]["reason"], "empty_community")
        self.assertEqual(len(comparisons[0].permutation_block_rows()), 3)

    def test_fit_environment_vector_rejects_underdetermined_and_constant(self):
        coords = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0)]
        with self.assertRaises(EnvironmentVectorNotComputableError):
            fit_environment_vector(
                coords,
                [1.0, 2.0, 3.0],
                environment_field="too_few",
                permutations=99,
            )
        coords4 = [(0.0, 0.0), (1.0, 0.0), (0.0, 1.0), (1.0, 1.0)]
        with self.assertRaises(EnvironmentVectorNotComputableError):
            fit_environment_vector(
                coords4,
                [5.0, 5.0, 5.0, 5.0],
                environment_field="const",
                permutations=99,
            )


if __name__ == "__main__":
    unittest.main()
