import tempfile
import unittest
from math import comb, exp, log
from pathlib import Path
from xml.etree import ElementTree

from ecotally.cli import main
from ecotally.coverage import (
    chao_jost_coverage,
    hill_at_sample_size,
    hill_rarefaction_extrapolation,
    sample_coverage_at_size,
    standardize_by_coverage,
)
from ecotally.diversity import calculate_diversity
from ecotally.rarefaction_svg import render_rarefaction_svg


class CoverageRarefactionTests(unittest.TestCase):
    def test_chao_jost_coverage_matches_analytic_formula(self):
        # n = 20, f1 = 2, f2 = 1 -> A = (19 * 2) / (19 * 2 + 2 * 1) = 38 / 40 = 0.95
        # C(20) = 1 - (2/20) * 0.95 = 0.905
        counts = [10, 6, 2, 1, 1]
        self.assertAlmostEqual(chao_jost_coverage(counts), 0.905, places=12)
        # No singletons -> coverage = 1.0
        self.assertEqual(chao_jost_coverage([10, 5, 3]), 1.0)
        # Single singleton, no doubletons -> f0_hat = 0 -> coverage = 1.0
        self.assertEqual(chao_jost_coverage([10, 5, 1]), 1.0)
        # Single individual -> coverage = 0.0
        self.assertEqual(chao_jost_coverage([1]), 0.0)

    def test_interpolated_hill_q0_q1_q2_match_exact_hypergeometric_and_endpoints(self):
        counts = [8, 5, 3, 2, 1, 1]
        n = sum(counts)
        div = calculate_diversity(counts)

        # At m = 1, all Hill numbers must equal 1.0.
        p1 = hill_at_sample_size(counts, 1.0)
        self.assertEqual(p1.method, "interpolated")
        self.assertAlmostEqual(p1.hill_q0, 1.0, places=12)
        self.assertAlmostEqual(p1.hill_q1, 1.0, places=12)
        self.assertAlmostEqual(p1.hill_q2, 1.0, places=12)

        # At m = n, all Hill numbers must exactly equal observed Hill numbers.
        pn = hill_at_sample_size(counts, float(n))
        self.assertEqual(pn.method, "observed")
        self.assertAlmostEqual(pn.hill_q0, div.hill_q0, places=12)
        self.assertAlmostEqual(pn.hill_q1, div.hill_q1, places=12)
        self.assertAlmostEqual(pn.hill_q2, div.hill_q2, places=12)
        self.assertAlmostEqual(pn.coverage, chao_jost_coverage(counts), places=12)

        # Exact hypergeometric check for q = 1 at m = 5.
        m = 5
        denom = comb(n, m)
        expected_h = 0.0
        for x in counts:
            for k in range(1, min(x, m) + 1):
                if n - x >= m - k:
                    prob = comb(x, k) * comb(n - x, m - k) / denom
                    expected_h -= (k / m) * log(k / m) * prob
        p5 = hill_at_sample_size(counts, float(m))
        self.assertAlmostEqual(p5.hill_q1, exp(expected_h), places=12)

        # Continuity & monotonicity across rarefaction and 2x extrapolation.
        curve = hill_rarefaction_extrapolation(counts, points=16, extrapolation_factor=2.0)
        self.assertTrue(any(pt.method == "interpolated" for pt in curve))
        self.assertTrue(any(pt.method == "observed" for pt in curve))
        self.assertTrue(any(pt.method == "extrapolated" for pt in curve))
        for prev, curr in zip(curve, curve[1:]):
            self.assertGreaterEqual(curr.coverage + 1e-12, prev.coverage)
            self.assertGreaterEqual(curr.hill_q0 + 1e-12, prev.hill_q0)
            self.assertGreaterEqual(curr.hill_q1 + 1e-12, prev.hill_q1)
            self.assertGreaterEqual(curr.hill_q2 + 1e-12, prev.hill_q2)
            # Hill ordering: q0 >= q1 >= q2
            self.assertGreaterEqual(curr.hill_q0 + 1e-10, curr.hill_q1)
            self.assertGreaterEqual(curr.hill_q1 + 1e-10, curr.hill_q2)

    def test_large_counts_do_not_overflow(self):
        counts = [1500, 800, 300, 50, 12, 3, 2, 1, 1, 1]
        pt = hill_at_sample_size(counts, 1200.0)
        self.assertGreater(pt.hill_q0, 5.0)
        self.assertGreater(pt.hill_q1, pt.hill_q2)
        self.assertLessEqual(pt.coverage, 1.0)
        pt_extrap = hill_at_sample_size(counts, 4000.0)
        self.assertGreaterEqual(pt_extrap.hill_q0, pt.hill_q0)
        self.assertGreaterEqual(pt_extrap.hill_q1, pt.hill_q1)
        self.assertGreaterEqual(pt_extrap.hill_q2, pt.hill_q2)

    def test_standardize_by_coverage_and_svg_bundle(self):
        communities = {
            "rich_small": {"a": 6, "b": 4, "c": 3, "d": 2, "e": 1, "f": 1, "g": 1},
            "large": {"a": 40, "b": 30, "c": 15, "d": 8, "e": 4, "f": 2, "g": 1},
            "empty": {"a": 0},
        }
        target, rows = standardize_by_coverage(communities)
        self.assertGreater(target, 0.8)
        self.assertLessEqual(target, 1.0)
        by_site = {row.site: row for row in rows}
        self.assertEqual(by_site["empty"].status, "not_computable")
        self.assertEqual(by_site["rich_small"].status, "ok")
        self.assertEqual(by_site["large"].status, "ok")
        # Verify solved effective_sample_size reproduces target coverage accurately.
        for site in ("rich_small", "large"):
            row = by_site[site]
            cov_check = sample_coverage_at_size(
                communities[site].values(), float(row.effective_sample_size)
            )
            self.assertAlmostEqual(cov_check, target, places=4)

        # CLI bundle integration + rarefaction.svg XML validity
        root = Path(__file__).parents[1]
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        bundle_dir = Path(directory.name) / "cov-bundle"
        rc = main(
            [
                str(root / "examples" / "three-habitats.csv"),
                "--coverage-standardization",
                "--format",
                "bundle",
                "-o",
                str(bundle_dir),
            ]
        )
        self.assertEqual(rc, 0)
        self.assertTrue((bundle_dir / "coverage_hill.csv").is_file())
        self.assertTrue((bundle_dir / "coverage_curves.csv").is_file())
        svg = (bundle_dir / "rarefaction.svg").read_text(encoding="utf-8")
        xml_root = ElementTree.fromstring(svg)
        self.assertTrue(xml_root.tag.endswith("svg"))
        self.assertIn("Chao–Jost", svg)
        methods = (bundle_dir / "methods.md").read_text(encoding="utf-8")
        self.assertIn("Chao & Jost (2012)", methods)
        self.assertIn("Chao et al. (2014)", methods)

        with self.assertRaises(ValueError):
            render_rarefaction_svg({})


if __name__ == "__main__":
    unittest.main()
