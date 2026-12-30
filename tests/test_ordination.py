import math
import unittest

from ecotally.ordination import bray_curtis_pcoa, community_pcoa, principal_coordinates


class PrincipalCoordinatesTests(unittest.TestCase):
    def test_pcoa_is_scale_equivariant_for_small_distances(self):
        distances = [
            [0, 1, 4, 5],
            [1, 0, 3, 4],
            [4, 3, 0, 1],
            [5, 4, 1, 0],
        ]
        reference = principal_coordinates(distances, dimensions=2)
        scale = 1e-8
        scaled = principal_coordinates(
            [[value * scale for value in row] for row in distances],
            dimensions=2,
        )
        for reference_row, scaled_row in zip(
            reference.coordinates,
            scaled.coordinates,
        ):
            for expected, actual in zip(reference_row, scaled_row):
                self.assertAlmostEqual(actual, expected * scale, places=18)
        self.assertEqual(scaled.proportions_explained, reference.proportions_explained)

    def test_euclidean_line_is_recovered_exactly(self):
        positions = [0.0, 1.0, 4.0, 5.0]
        distances = [
            [abs(first - second) for second in positions] for first in positions
        ]
        result = principal_coordinates(
            distances,
            labels=["a", "b", "c", "d"],
            dimensions=2,
        )
        self.assertAlmostEqual(result.eigenvalues[0], 17.0, places=10)
        self.assertEqual(result.positive_axis_count, 1)
        self.assertEqual(result.negative_axis_count, 0)
        self.assertEqual(result.proportions_explained[0], 1.0)
        expected = [2.5, 1.5, -1.5, -2.5]
        for row, value in zip(result.coordinates, expected):
            self.assertAlmostEqual(row[0], value, places=10)
            self.assertEqual(row[1], 0.0)
        for first in range(4):
            for second in range(4):
                recovered = math.dist(
                    result.coordinates[first],
                    result.coordinates[second],
                )
                self.assertAlmostEqual(
                    recovered,
                    distances[first][second],
                    places=10,
                )

    def test_non_euclidean_distance_reports_negative_axis(self):
        result = principal_coordinates(
            [
                [0, 1, 1],
                [1, 0, 3],
                [1, 3, 0],
            ],
            dimensions=2,
        )
        self.assertGreater(result.negative_axis_count, 0)
        self.assertGreater(result.negative_eigenvalue_ratio, 0.01)
        diagnostic = result.diagnostic_row(metric="custom")
        self.assertTrue(diagnostic["substantial_negative_eigenvalues"])

    def test_bray_curtis_pcoa_is_deterministic_and_sorted(self):
        communities = {
            "edge": {"oak": 9, "fern": 1},
            "core": {"oak": 1, "fern": 9},
            "middle": {"oak": 5, "fern": 5},
        }
        first = bray_curtis_pcoa(communities, dimensions=2)
        second = bray_curtis_pcoa(communities, dimensions=2)
        self.assertEqual(first, second)
        self.assertEqual(first.labels, ("core", "edge", "middle"))
        self.assertAlmostEqual(sum(first.proportions_explained), 1.0)
        self.assertEqual(
            [row["site"] for row in first.coordinate_rows()],
            ["core", "edge", "middle"],
        )

    def test_invalid_distance_matrix_is_rejected(self):
        with self.assertRaisesRegex(ValueError, "symmetric"):
            principal_coordinates([[0, 1], [2, 0]])
        with self.assertRaisesRegex(ValueError, "unique"):
            principal_coordinates(
                [[0, 1], [1, 0]],
                labels=["same", "same"],
            )
        with self.assertRaisesRegex(ValueError, "match the matrix"):
            principal_coordinates(
                [[0, 1], [1, 0]],
                labels=[],
            )

    def test_community_pcoa_supports_jaccard_and_sorensen(self):
        communities = {
            "a": {"sp1": 100, "sp2": 1},
            "b": {"sp1": 1, "sp2": 100},
            "c": {"sp2": 5, "sp3": 5},
        }
        # a and b share exact presence/absence so Jaccard & Sorensen distance(a, b) == 0.
        jaccard = community_pcoa(communities, metric="jaccard", dimensions=2)
        sorensen = community_pcoa(communities, metric="sorensen", dimensions=2)
        bray = community_pcoa(communities, metric="bray_curtis", dimensions=2)
        self.assertAlmostEqual(
            math.dist(jaccard.coordinates[0], jaccard.coordinates[1]), 0.0, places=12
        )
        self.assertAlmostEqual(
            math.dist(sorensen.coordinates[0], sorensen.coordinates[1]), 0.0, places=12
        )
        self.assertGreater(math.dist(bray.coordinates[0], bray.coordinates[1]), 0.5)
        with self.assertRaisesRegex(ValueError, "bray_curtis, jaccard, or sorensen"):
            community_pcoa(communities, metric="euclidean")
        with self.assertRaisesRegex(ValueError, "cannot exceed 2"):
            principal_coordinates(
                [[0, 1], [1, 0]],
                dimensions=3,
            )

    def test_lingoes_and_cailliez_eliminate_negative_eigenvalues(self):
        distances = [
            [0.0, 1.0, 3.0],
            [1.0, 0.0, 1.0],
            [3.0, 1.0, 0.0],
        ]
        raw = principal_coordinates(distances, dimensions=2)
        self.assertGreater(raw.negative_axis_count, 0)
        self.assertEqual(raw.correction, "none")

        lingoes = principal_coordinates(distances, dimensions=2, correction="lingoes")
        self.assertEqual(lingoes.correction, "lingoes")
        self.assertEqual(lingoes.negative_axis_count, 0)
        self.assertEqual(lingoes.negative_eigenvalue_ratio, 0.0)
        self.assertAlmostEqual(
            lingoes.correction_constant, -min(raw.eigenvalues), places=12
        )

        cailliez = principal_coordinates(distances, dimensions=2, correction="cailliez")
        self.assertEqual(cailliez.correction, "cailliez")
        self.assertEqual(cailliez.negative_axis_count, 0)
        self.assertEqual(cailliez.negative_eigenvalue_ratio, 0.0)
        self.assertAlmostEqual(cailliez.correction_constant, 1.0, places=10)

        euclid = [[0.0, 1.0, 2.0], [1.0, 0.0, 1.0], [2.0, 1.0, 0.0]]
        self.assertEqual(
            principal_coordinates(euclid, correction="cailliez").correction_constant,
            0.0,
        )


if __name__ == "__main__":
    unittest.main()
