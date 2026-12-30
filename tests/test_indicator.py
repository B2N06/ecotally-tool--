import json
import tempfile
import unittest
from pathlib import Path

from ecotally.association import bray_curtis_environment_mantel
from ecotally.cli import main
from ecotally.indicator import indicator_species_analysis
from ecotally.inference import bh_adjust, permutation_group_difference


class IndicatorAndEffectSizeTests(unittest.TestCase):
    def test_bh_adjust_matches_r_reference(self):
        # R: p.adjust(c(0.01, 0.04, 0.03, 0.20), method = "BH")
        # -> c(0.04, 0.05333333, 0.05333333, 0.20)
        got = bh_adjust([0.01, 0.04, 0.03, 0.20])
        expected = [0.04, 0.04 * 4 / 3, 0.04 * 4 / 3, 0.20]
        for a, b in zip(got, expected):
            self.assertAlmostEqual(a, b, places=12)
        self.assertEqual(bh_adjust([]), [])
        with self.assertRaises(ValueError):
            bh_adjust([-0.1, 0.2])

    def test_indval_recovers_exact_specificity_fidelity_and_blocks(self):
        # Exclusive indicator species "reed" occurs only in wetland (A=1, B=1 -> IndVal=1)
        # Shared species "sedge" occurs equally everywhere (A=0.5, B=1 -> IndVal=0.5)
        communities = {
            "w1": {"reed": 10, "sedge": 5},
            "w2": {"reed": 12, "sedge": 5},
            "w3": {"reed": 8, "sedge": 5},
            "f1": {"oak": 10, "sedge": 5},
            "f2": {"oak": 10, "sedge": 5},
            "f3": {"oak": 10, "sedge": 5},
        }
        groups = {
            "w1": "wetland",
            "w2": "wetland",
            "w3": "wetland",
            "f1": "forest",
            "f2": "forest",
            "f3": "forest",
        }
        blocks = {
            "w1": "T1",
            "f1": "T1",
            "w2": "T2",
            "f2": "T2",
            "w3": "T3",
            "f3": "T3",
        }
        entries = indicator_species_analysis(
            communities,
            groups,
            group_by="habitat",
            permutations=99,
            permutation_blocks_by_site=blocks,
            permutation_block="transect",
        )
        by_sp = {e.species: e for e in entries}
        self.assertAlmostEqual(by_sp["reed"].indval, 1.0, places=12)
        self.assertAlmostEqual(by_sp["reed"].specificity, 1.0, places=12)
        self.assertAlmostEqual(by_sp["reed"].fidelity, 1.0, places=12)
        self.assertEqual(by_sp["reed"].associated_group, "wetland")
        self.assertEqual(by_sp["reed"].permutation_mode, "exact")
        self.assertEqual(by_sp["reed"].permutations_evaluated, 8)
        self.assertAlmostEqual(by_sp["sedge"].indval, 0.5, places=12)
        self.assertAlmostEqual(by_sp["sedge"].p_value_raw, 1.0, places=12)

    def test_group_difference_includes_bootstrap_effect_size_ci(self):
        values = {"a1": 1.0, "a2": 2.0, "a3": 1.5, "b1": 8.0, "b2": 9.0, "b3": 8.5}
        groups = {
            "a1": "control",
            "a2": "control",
            "a3": "control",
            "b1": "treated",
            "b2": "treated",
            "b3": "treated",
        }
        res = permutation_group_difference(
            values, groups, metric="shannon", permutations=199, seed=7
        )
        self.assertEqual(res["ci_level"], 0.95)
        self.assertLessEqual(res["ci_lower"], res["difference_b_minus_a"])
        self.assertLessEqual(res["difference_b_minus_a"], res["ci_upper"])
        self.assertGreater(res["ci_lower"], 0.0)

    def test_mantel_reports_distance_decay_slope_and_cli_indval_bundle(self):
        root = Path(__file__).parents[1]
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        bundle_dir = Path(directory.name) / "indval-bundle"
        rc = main(
            [
                str(root / "examples" / "three-habitats.csv"),
                "--site-metadata",
                str(root / "examples" / "three-habitats-metadata.csv"),
                "--group-by",
                "habitat",
                "--permutation-block",
                "transect",
                "--indval-permutations",
                "99",
                "--mantel-field",
                "elevation_m",
                "--format",
                "bundle",
                "-o",
                str(bundle_dir),
            ]
        )
        self.assertEqual(rc, 0)
        report = json.loads((bundle_dir / "report.json").read_text(encoding="utf-8"))
        self.assertEqual(
            len(report["indicator_species"]), report["dataset"][0]["gamma_richness"]
        )
        self.assertTrue((bundle_dir / "indicator_species.csv").is_file())
        mantel_row = report["mantel"][0]
        self.assertGreater(float(mantel_row["decay_slope"]), 0.0)
        self.assertGreater(float(mantel_row["decay_r_squared"]), 0.5)
        methods = (bundle_dir / "methods.md").read_text(encoding="utf-8")
        self.assertIn("Dufrêne & Legendre", methods)
        self.assertIn("Benjamini–Hochberg", methods)


if __name__ == "__main__":
    unittest.main()
