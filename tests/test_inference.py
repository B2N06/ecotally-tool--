import unittest
from itertools import permutations, product

from ecotally.inference import (
    bray_curtis_permdisp,
    holm_adjust,
    one_way_permanova,
    one_way_permdisp,
    pairwise_bray_curtis_permanova,
    pairwise_bray_curtis_permdisp,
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
        self.assertEqual(result.permutation_design.scheme, "unrestricted")
        self.assertEqual(result.permutation_design.unique_labelings, 6)

    def test_holm_adjustment_is_monotone_in_ranked_p_values(self):
        self.assertEqual(holm_adjust([0.01, 0.03, 0.04]), [0.03, 0.06, 0.06])
        self.assertEqual(holm_adjust([0.5]), [0.5])
        self.assertEqual(holm_adjust([]), [])
        with self.assertRaisesRegex(ValueError, "between zero and one"):
            holm_adjust([0.2, 1.1])

    def test_pairwise_permanova_matches_independent_exact_enumeration(self):
        communities = {
            "a1": {"x": 9, "y": 1},
            "a2": {"x": 8, "y": 2},
            "b1": {"x": 6, "y": 4},
            "b2": {"x": 4, "y": 6},
            "c1": {"x": 1, "y": 9},
            "c2": {"x": 2, "y": 8},
        }
        groups = {site: site[0].upper() for site in communities}
        comparisons = pairwise_bray_curtis_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
        )
        rows = [comparison.to_dict() for comparison in comparisons]
        self.assertEqual(len(rows), 3)
        self.assertTrue(all(row["status"] == "ok" for row in rows))
        self.assertTrue(all(row["permutation_mode"] == "exact" for row in rows))
        self.assertTrue(all(row["permutations_evaluated"] == 6 for row in rows))
        self.assertTrue(all(row["adjustment_family_size"] == 3 for row in rows))

        def bray(first, second):
            numerator = sum(
                abs(first.get(species, 0) - second.get(species, 0))
                for species in set(first) | set(second)
            )
            denominator = sum(first.values()) + sum(second.values())
            return numerator / denominator

        def pseudo_f(distances, labels):
            size = len(labels)
            total = (
                sum(
                    distances[first][second] ** 2
                    for first in range(size - 1)
                    for second in range(first + 1, size)
                )
                / size
            )
            within = 0.0
            for group in sorted(set(labels)):
                indices = [
                    index for index, label in enumerate(labels) if label == group
                ]
                within += sum(
                    distances[first][second] ** 2
                    for offset, first in enumerate(indices[:-1])
                    for second in indices[offset + 1 :]
                ) / len(indices)
            return (total - within) / (within / (size - 2))

        raw_p_values = []
        for row in rows:
            selected = sorted(
                site
                for site in communities
                if groups[site] in {row["group_a"], row["group_b"]}
            )
            labels = [groups[site] for site in selected]
            distances = [
                [bray(communities[first], communities[second]) for second in selected]
                for first in selected
            ]
            observed = pseudo_f(distances, labels)
            labelings = sorted(set(permutations(labels)))
            expected_p = sum(
                pseudo_f(distances, labeling) + 1e-12 >= observed
                for labeling in labelings
            ) / len(labelings)
            self.assertAlmostEqual(row["p_value_raw"], expected_p)
            raw_p_values.append(expected_p)
        expected_adjusted = holm_adjust(raw_p_values)
        self.assertEqual(
            [row["p_value_adjusted"] for row in rows],
            expected_adjusted,
        )

    def test_pairwise_permanova_preserves_blocks_and_reports_untestable_pairs(self):
        communities = {
            "a1": {"x": 9, "y": 1},
            "a2": {"x": 8, "y": 2},
            "b1": {"x": 6, "y": 4},
            "b2": {"x": 4, "y": 6},
            "c1": {"x": 1, "y": 9},
            "c2": {"x": 2, "y": 8},
        }
        groups = {site: site[0].upper() for site in communities}
        complete_blocks = {
            "a1": "p1",
            "b1": "p1",
            "c1": "p1",
            "a2": "p2",
            "b2": "p2",
            "c2": "p2",
        }
        comparisons = pairwise_bray_curtis_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
            permutation_blocks_by_site=complete_blocks,
            permutation_block="pair",
        )
        rows = [comparison.to_dict() for comparison in comparisons]
        self.assertTrue(all(row["unique_labelings"] == 4 for row in rows))
        self.assertEqual(
            sum(len(comparison.permutation_block_rows()) for comparison in comparisons),
            6,
        )

        incomplete_blocks = {
            **{site: complete_blocks[site] for site in ("a1", "a2", "b1", "b2")},
            "c1": "c1-only",
            "c2": "c2-only",
        }
        incomplete = pairwise_bray_curtis_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
            permutation_blocks_by_site=incomplete_blocks,
            permutation_block="pair",
        )
        incomplete_rows = [comparison.to_dict() for comparison in incomplete]
        self.assertEqual(
            [row["status"] for row in incomplete_rows],
            ["ok", "not_computable", "not_computable"],
        )
        self.assertTrue(
            all(row["adjustment_family_size"] == 3 for row in incomplete_rows)
        )
        self.assertAlmostEqual(
            incomplete_rows[0]["p_value_adjusted"],
            holm_adjust([incomplete_rows[0]["p_value_raw"], 1.0, 1.0])[0],
        )
        self.assertIn("at least one block", incomplete_rows[1]["message"])

    def test_pairwise_permdisp_matches_direct_subsets_and_audits_rows(self):
        x_counts = {
            "a1": 1,
            "a2": 3,
            "a3": 7,
            "b1": 7,
            "b2": 10,
            "b3": 14,
            "c1": 13,
            "c2": 17,
            "c3": 19,
        }
        communities = {
            site: {"x": count, "y": 20 - count} for site, count in x_counts.items()
        }
        groups = {site: site[0].upper() for site in communities}
        blocks = {site: f"p{site[1]}" for site in communities}
        comparisons = pairwise_bray_curtis_permdisp(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
            permutation_blocks_by_site=blocks,
            permutation_block="pair",
        )
        self.assertEqual(len(comparisons), 3)
        raw_p_values = []
        for comparison in comparisons:
            pair = {comparison.group_a, comparison.group_b}
            subset = {
                site: community
                for site, community in communities.items()
                if groups[site] in pair
            }
            direct = bray_curtis_permdisp(
                subset,
                groups,
                group_by="treatment",
                permutations=99,
                permutation_blocks_by_site=blocks,
                permutation_block="pair",
            )
            row = comparison.to_dict()
            self.assertEqual(row["status"], "ok")
            self.assertAlmostEqual(row["f_value"], direct.f_value)
            self.assertAlmostEqual(row["p_value_raw"], direct.p_value)
            self.assertEqual(row["unique_labelings"], 8)
            self.assertEqual(len(comparison.group_rows()), 2)
            self.assertEqual(len(comparison.site_rows()), 6)
            self.assertEqual(len(comparison.permutation_block_rows()), 3)
            raw_p_values.append(direct.p_value)
        self.assertEqual(
            [comparison.to_dict()["p_value_adjusted"] for comparison in comparisons],
            holm_adjust(raw_p_values),
        )

    def test_pairwise_permdisp_retains_noncomputable_hypotheses_in_family(self):
        x_counts = {
            "a1": 2,
            "a2": 6,
            "b1": 14,
            "b2": 18,
            "c1": 8,
            "c2": 10,
            "c3": 15,
        }
        communities = {
            site: {"x": count, "y": 20 - count} for site, count in x_counts.items()
        }
        groups = {site: site[0].upper() for site in communities}
        comparisons = pairwise_bray_curtis_permdisp(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
        )
        rows = [comparison.to_dict() for comparison in comparisons]
        self.assertEqual(
            [row["status"] for row in rows],
            ["not_computable", "ok", "ok"],
        )
        self.assertIn("identical", rows[0]["message"])
        self.assertEqual(rows[0]["p_value_adjusted"], "")
        self.assertTrue(all(row["adjustment_family_size"] == 3 for row in rows))
        expected = holm_adjust([1.0, rows[1]["p_value_raw"], rows[2]["p_value_raw"]])
        self.assertAlmostEqual(rows[1]["p_value_adjusted"], expected[1])
        self.assertAlmostEqual(rows[2]["p_value_adjusted"], expected[2])

    def test_permanova_exact_permutations_stay_within_pairs(self):
        communities = {
            "a1": {"x": 10, "y": 0},
            "b1": {"x": 8, "y": 2},
            "a2": {"x": 9, "y": 1},
            "b2": {"x": 4, "y": 6},
            "a3": {"x": 8, "y": 2},
            "b3": {"x": 2, "y": 8},
            "a4": {"x": 7, "y": 3},
            "b4": {"x": 1, "y": 9},
        }
        groups = {site: site[0].upper() for site in communities}
        pairs = {site: f"pair-{site[1]}" for site in communities}
        result = one_way_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
            permutation_blocks_by_site=pairs,
            permutation_block="pair",
        )
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 16)
        self.assertEqual(result.permutation_design.scheme, "within_blocks")
        self.assertEqual(result.permutation_design.block_count, 4)
        self.assertEqual(result.permutation_design.exchangeable_block_count, 4)
        self.assertEqual(result.permutation_design.unique_labelings, 16)
        self.assertEqual(len(result.permutation_block_rows()), 4)
        self.assertEqual(
            result.permutation_block_rows()[0]["group_counts"],
            "A:1;B:1",
        )

        sites = sorted(communities)

        def bray_curtis(first, second):
            numerator = sum(
                abs(communities[first][species] - communities[second][species])
                for species in ("x", "y")
            )
            denominator = sum(
                communities[first][species] + communities[second][species]
                for species in ("x", "y")
            )
            return numerator / denominator

        def reference_pseudo_f(labels_by_site):
            total = sum(
                bray_curtis(first, second) ** 2
                for offset, first in enumerate(sites[:-1])
                for second in sites[offset + 1 :]
            ) / len(sites)
            within = 0.0
            for group in ("A", "B"):
                members = [site for site in sites if labels_by_site[site] == group]
                within += sum(
                    bray_curtis(first, second) ** 2
                    for offset, first in enumerate(members[:-1])
                    for second in members[offset + 1 :]
                ) / len(members)
            return (total - within) / (within / 6)

        observed = reference_pseudo_f(groups)
        reference_statistics = []
        for flips in product((False, True), repeat=4):
            labeling = dict(groups)
            for pair, flip in enumerate(flips, start=1):
                if flip:
                    labeling[f"a{pair}"], labeling[f"b{pair}"] = (
                        labeling[f"b{pair}"],
                        labeling[f"a{pair}"],
                    )
            reference_statistics.append(reference_pseudo_f(labeling))
        reference_p = sum(
            statistic + 1e-12 >= observed for statistic in reference_statistics
        ) / len(reference_statistics)
        self.assertAlmostEqual(result.p_value, reference_p)

    def test_restricted_permanova_monte_carlo_is_reproducible(self):
        communities = {}
        groups = {}
        pairs = {}
        for pair in range(1, 9):
            communities[f"a{pair}"] = {"x": 18 - pair, "y": pair}
            communities[f"b{pair}"] = {"x": pair, "y": 18 - pair}
            groups[f"a{pair}"] = "A"
            groups[f"b{pair}"] = "B"
            pairs[f"a{pair}"] = pairs[f"b{pair}"] = f"pair-{pair}"
        first = one_way_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
            seed=47,
            permutation_blocks_by_site=pairs,
            permutation_block="pair",
        )
        second = one_way_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
            seed=47,
            permutation_blocks_by_site=pairs,
            permutation_block="pair",
        )
        self.assertEqual(first, second)
        self.assertEqual(first.permutation_mode, "monte_carlo")
        self.assertEqual(first.permutations_evaluated, 99)
        self.assertEqual(first.permutation_design.unique_labelings, 256)

    def test_restricted_design_supports_multiple_groups_per_block(self):
        communities = {
            "a1": {"x": 10, "y": 0, "z": 0},
            "b1": {"x": 0, "y": 10, "z": 0},
            "c1": {"x": 0, "y": 0, "z": 10},
            "a2": {"x": 8, "y": 1, "z": 1},
            "b2": {"x": 1, "y": 8, "z": 1},
            "c2": {"x": 1, "y": 1, "z": 8},
        }
        groups = {site: site[0].upper() for site in communities}
        blocks = {site: f"block-{site[1]}" for site in communities}
        result = one_way_permanova(
            communities,
            groups,
            group_by="treatment",
            permutations=99,
            permutation_blocks_by_site=blocks,
            permutation_block="block",
        )
        self.assertEqual(result.group_count, 3)
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 36)
        self.assertEqual(result.permutation_design.unique_labelings, 36)
        self.assertEqual(
            result.permutation_block_rows()[0]["group_counts"],
            "A:1;B:1;C:1",
        )

    def test_restricted_permutations_validate_block_metadata(self):
        communities = {
            "a1": {"x": 4, "y": 1},
            "a2": {"x": 3, "y": 2},
            "b1": {"x": 1, "y": 4},
            "b2": {"x": 2, "y": 3},
        }
        groups = {"a1": "A", "a2": "A", "b1": "B", "b2": "B"}
        with self.assertRaisesRegex(ValueError, "missing permutation block"):
            one_way_permanova(
                communities,
                groups,
                group_by="treatment",
                permutations=99,
                permutation_blocks_by_site={
                    "a1": "pair-1",
                    "a2": "pair-2",
                    "b1": "pair-1",
                },
                permutation_block="pair",
            )
        with self.assertRaisesRegex(ValueError, "at least one block"):
            one_way_permanova(
                communities,
                groups,
                group_by="treatment",
                permutations=99,
                permutation_blocks_by_site={
                    "a1": "A-only",
                    "a2": "A-only",
                    "b1": "B-only",
                    "b2": "B-only",
                },
                permutation_block="pair",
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

        paired = one_way_permdisp(
            distances,
            ["G1", "G1", "G1", "G2", "G2", "G2"],
            group_by="treatment",
            sites=["s1", "s2", "s3", "s4", "s5", "s6"],
            permutations=99,
            blocks=["p1", "p2", "p3", "p1", "p2", "p3"],
            permutation_block="pair",
        )
        self.assertEqual(paired.permutation_mode, "exact")
        self.assertEqual(paired.permutations_evaluated, 8)
        self.assertEqual(paired.permutation_design.scheme, "within_blocks")
        self.assertEqual(len(paired.permutation_block_rows()), 3)

    def test_permdisp_monte_carlo_is_reproducible(self):
        coordinates = [0.0, 0.1, 0.4, 0.9, 1.5, 3.0, 3.2, 3.6, 4.1, 5.0]
        distances = [
            [abs(first - second) for second in coordinates] for first in coordinates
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

    def test_spatial_median_permdisp_matches_analytic_geometry_and_is_scale_invariant(
        self,
    ):
        # 1D points with an outlier in group A: [-1, 0, 10] has spatial median 0
        # (distances 1, 0, 10) vs centroid 3 (distances 4, 3, 7).
        # Group B: [20, 21, 22] has spatial median 21 (distances 1, 0, 1).
        points = [-1.0, 0.0, 10.0, 20.0, 21.0, 22.0]
        distances = [
            [abs(first - second) for second in points] for first in points
        ]
        labels = ["A", "A", "A", "B", "B", "B"]
        result = one_way_permdisp(
            distances,
            labels,
            group_by="treatment",
            sites=["a1", "a2", "a3", "b1", "b2", "b3"],
            center="median",
            permutations=99,
        )
        self.assertEqual(result.center, "median")
        self.assertEqual(result.permutation_mode, "exact")
        self.assertEqual(result.permutations_evaluated, 20)
        site_distances = {
            row["site"]: row["distance_to_median"] for row in result.site_rows()
        }
        self.assertAlmostEqual(site_distances["a1"], 1.0, places=10)
        self.assertAlmostEqual(site_distances["a2"], 0.0, places=10)
        self.assertAlmostEqual(site_distances["a3"], 10.0, places=10)
        self.assertAlmostEqual(site_distances["b1"], 1.0, places=10)
        self.assertAlmostEqual(site_distances["b2"], 0.0, places=10)
        self.assertAlmostEqual(site_distances["b3"], 1.0, places=10)
        self.assertIn("mean_distance_to_median", result.group_rows()[0])

        # Verify scale invariance across 8 orders of magnitude.
        scaled = one_way_permdisp(
            [[value * 1e-8 for value in row] for row in distances],
            labels,
            group_by="treatment",
            center="median",
            permutations=99,
        )
        self.assertAlmostEqual(scaled.f_value, result.f_value, places=9)
        self.assertEqual(scaled.p_value, result.p_value)

        # Verify invalid center is rejected.
        with self.assertRaisesRegex(ValueError, "centroid.*median"):
            one_way_permdisp(
                distances,
                labels,
                group_by="treatment",
                center="invalid",
                permutations=99,
            )

    def test_pairwise_spatial_median_permdisp_records_center_and_matches_direct(self):
        x_counts = {
            "a1": 1,
            "a2": 3,
            "a3": 10,
            "b1": 7,
            "b2": 9,
            "b3": 15,
            "c1": 14,
            "c2": 18,
            "c3": 19,
        }
        communities = {
            site: {"x": count, "y": 20 - count} for site, count in x_counts.items()
        }
        groups = {site: site[0].upper() for site in communities}
        comparisons = pairwise_bray_curtis_permdisp(
            communities,
            groups,
            group_by="habitat",
            center="median",
            permutations=99,
        )
        self.assertEqual(len(comparisons), 3)
        for comparison in comparisons:
            row = comparison.to_dict()
            self.assertEqual(row["center"], "median")
            self.assertEqual(row["status"], "ok")
            subset = {
                site: community
                for site, community in communities.items()
                if groups[site] in {comparison.group_a, comparison.group_b}
            }
            direct = bray_curtis_permdisp(
                subset,
                groups,
                group_by="habitat",
                center="median",
                permutations=99,
            )
            self.assertAlmostEqual(row["f_value"], direct.f_value, places=10)
            self.assertAlmostEqual(row["p_value_raw"], direct.p_value, places=10)
            self.assertIn("distance_to_median", comparison.site_rows()[0])

    def test_permdisp_supports_lingoes_and_cailliez_corrections(self):
        distances = [
            [0, 0.5, 0.75, 1, 0.66, 0.33],
            [0.5, 0, 0.25, 0.33, 0.77, 0.61],
            [0.75, 0.25, 0, 0.1, 0.44, 0.55],
            [1, 0.33, 0.1, 0, 0.75, 0.88],
            [0.66, 0.77, 0.44, 0.75, 0, 0.77],
            [0.33, 0.61, 0.55, 0.88, 0.77, 0],
        ]
        labels = ["G1", "G1", "G1", "G2", "G2", "G2"]
        for corr, space in (
            ("lingoes", "lingoes_corrected_pcoa_axes"),
            ("cailliez", "cailliez_corrected_pcoa_axes"),
        ):
            with self.subTest(correction=corr):
                res = one_way_permdisp(
                    distances,
                    labels,
                    group_by="treatment",
                    correction=corr,
                    permutations=99,
                )
                self.assertEqual(res.correction, corr)
                self.assertEqual(res.coordinate_space, space)
                self.assertEqual(res.negative_eigenvalue_ratio, 0.0)
                self.assertGreater(res.correction_constant, 0.0)


if __name__ == "__main__":
    unittest.main()
