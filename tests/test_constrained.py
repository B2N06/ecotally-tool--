import json
import tempfile
import unittest
from pathlib import Path
from xml.etree import ElementTree

from ecotally.cli import main
from ecotally.constrained import community_dbrda, distance_based_rda
from ecotally.dbrda_svg import render_dbrda_svg


class DistanceBasedRDATests(unittest.TestCase):
    def test_single_predictor_euclidean_dbrda_recovers_exact_r2_and_adj_r2(self):
        # 1D Euclidean community points with exact linear predictor x = [0, 1, 2, 3, 4, 5]
        pts = [0.0, 1.0, 2.0, 3.0, 4.0, 5.0]
        distances = [[abs(a - b) for b in pts] for a in pts]
        predictors = [[x] for x in pts]
        result = distance_based_rda(
            distances,
            predictors,
            environment_fields=["grad"],
            sites=[f"s{i}" for i in range(6)],
            permutations=99,
        )
        self.assertEqual(result.predictor_rank, 1)
        self.assertAlmostEqual(result.r_squared, 1.0, places=12)
        self.assertAlmostEqual(result.adjusted_r_squared, 1.0, places=12)
        self.assertEqual(len(result.marginal_terms), 1)
        self.assertAlmostEqual(result.marginal_terms[0].proportion_of_total, 1.0, places=12)
        self.assertEqual(len(result.biplot_rows()), 1)

    def test_multi_predictor_marginal_tests_and_collinearity_handling(self):
        communities = {
            "s1": {"a": 10, "b": 1, "c": 0},
            "s2": {"a": 9, "b": 2, "c": 1},
            "s3": {"a": 6, "b": 5, "c": 1},
            "s4": {"a": 4, "b": 6, "c": 2},
            "s5": {"a": 1, "b": 4, "c": 7},
            "s6": {"a": 0, "b": 2, "c": 9},
            "s7": {"a": 2, "b": 7, "c": 3},
            "s8": {"a": 7, "b": 3, "c": 2},
        }
        metadata = {
            "s1": {"elev": "100", "ph": "6.0", "elev_dup": "200", "block": "b1"},
            "s2": {"elev": "110", "ph": "6.4", "elev_dup": "220", "block": "b1"},
            "s3": {"elev": "140", "ph": "5.8", "elev_dup": "280", "block": "b2"},
            "s4": {"elev": "160", "ph": "6.6", "elev_dup": "320", "block": "b2"},
            "s5": {"elev": "200", "ph": "5.5", "elev_dup": "400", "block": "b3"},
            "s6": {"elev": "220", "ph": "6.8", "elev_dup": "440", "block": "b3"},
            "s7": {"elev": "180", "ph": "6.1", "elev_dup": "360", "block": "b4"},
            "s8": {"elev": "120", "ph": "5.9", "elev_dup": "240", "block": "b4"},
        }
        blocks = {s: v["block"] for s, v in metadata.items()}
        # Non-collinear two predictors
        res = community_dbrda(
            communities,
            metadata,
            environment_fields=["elev", "ph"],
            correction="lingoes",
            permutations=99,
            seed=0,
            permutation_blocks_by_site=blocks,
            permutation_block="block",
        )
        self.assertEqual(res.predictor_rank, 2)
        self.assertEqual(res.correction, "lingoes")
        self.assertEqual(res.permutation_mode, "exact")
        self.assertEqual(res.permutations_evaluated, 16)
        self.assertEqual(len(res.marginal_terms), 2)
        self.assertTrue(all(t.status == "ok" for t in res.marginal_terms))
        self.assertLessEqual(res.adjusted_r_squared, res.r_squared + 1e-12)

        # Collinear third predictor (elev_dup = 2 * elev) is handled cleanly.
        collinear = community_dbrda(
            communities,
            metadata,
            environment_fields=["elev", "ph", "elev_dup"],
            permutations=99,
            seed=0,
        )
        self.assertEqual(collinear.predictor_rank, 2)
        by_field = {t.environment_field: t for t in collinear.marginal_terms}
        self.assertEqual(by_field["elev"].status, "not_computable")
        self.assertEqual(by_field["elev_dup"].status, "not_computable")
        self.assertEqual(by_field["ph"].status, "ok")

    def test_cli_dbrda_exports_bundle_and_valid_svg(self):
        root = Path(__file__).parents[1]
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        bundle_dir = Path(directory.name) / "dbrda-bundle"
        rc = main(
            [
                str(root / "examples" / "three-habitats.csv"),
                "--site-metadata",
                str(root / "examples" / "three-habitats-metadata.csv"),
                "--group-by",
                "habitat",
                "--pcoa-correction",
                "lingoes",
                "--permutation-block",
                "transect",
                "--dbrda-field",
                "elevation_m",
                "--dbrda-permutations",
                "99",
                "--format",
                "bundle",
                "-o",
                str(bundle_dir),
            ]
        )
        self.assertEqual(rc, 0)
        report = json.loads((bundle_dir / "report.json").read_text(encoding="utf-8"))
        self.assertEqual(len(report["dbrda"]), 1)
        self.assertGreater(report["dbrda"][0]["r_squared"], 0.5)
        self.assertTrue((bundle_dir / "dbrda.csv").is_file())
        self.assertTrue((bundle_dir / "dbrda_terms.csv").is_file())
        svg = (bundle_dir / "dbrda.svg").read_text(encoding="utf-8")
        xml_root = ElementTree.fromstring(svg)
        self.assertTrue(xml_root.tag.endswith("svg"))
        self.assertIn("distance-based RDA", svg)
        self.assertIn("elevation_m", svg)
        methods = (bundle_dir / "methods.md").read_text(encoding="utf-8")
        self.assertIn("Distance-based redundancy analysis", methods)
        self.assertIn("Peres-Neto", methods)

        with self.assertRaises(ValueError):
            render_dbrda_svg({})


if __name__ == "__main__":
    unittest.main()
