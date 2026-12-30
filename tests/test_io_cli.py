import csv
import hashlib
import json
import tempfile
import unittest
from contextlib import redirect_stderr, redirect_stdout
from io import StringIO
from pathlib import Path

from ecotally import __version__
from ecotally.cli import (
    analyze,
    main,
    render_markdown,
    render_matrix,
    render_methods,
    write_bundle,
)
from ecotally.io import (
    read_communities_csv,
    read_long_csv,
    read_site_metadata_csv,
    read_traits_csv,
    read_wide_csv,
)


class IoAndCliTests(unittest.TestCase):
    def write_csv(self, rows, headers=("site", "species", "abundance")):
        directory = tempfile.TemporaryDirectory()
        path = Path(directory.name) / "observations.csv"
        with path.open("w", encoding="utf-8", newline="") as handle:
            writer = csv.DictWriter(handle, fieldnames=headers)
            writer.writeheader()
            writer.writerows(rows)
        self.addCleanup(directory.cleanup)
        return path

    def test_reader_combines_duplicate_observations(self):
        path = self.write_csv(
            [
                {"site": "wetland", "species": "reed", "abundance": 2},
                {"site": "wetland", "species": "reed", "abundance": 3},
            ]
        )
        self.assertEqual(read_long_csv(path), {"wetland": {"reed": 5.0}})

    def test_tab_and_semicolon_delimiters_are_detected(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        tsv = Path(directory.name) / "observations.tsv"
        tsv.write_text(
            "site\tspecies\tabundance\nforest\toak\t3\n",
            encoding="utf-8",
        )
        semicolon = Path(directory.name) / "observations.csv"
        semicolon.write_text(
            "site;species;abundance\nmarsh;reed;4\n",
            encoding="utf-8",
        )
        self.assertEqual(read_communities_csv(tsv), {"forest": {"oak": 3.0}})
        self.assertEqual(read_communities_csv(semicolon), {"marsh": {"reed": 4.0}})

    def test_reader_reports_line_number(self):
        path = self.write_csv(
            [{"site": "wetland", "species": "reed", "abundance": "many"}]
        )
        with self.assertRaisesRegex(ValueError, "line 2"):
            read_long_csv(path)

    def test_reader_requires_standard_columns(self):
        path = self.write_csv([], headers=("plot", "taxon", "count"))
        with self.assertRaisesRegex(ValueError, "missing CSV columns"):
            read_long_csv(path)

    def test_wide_reader_and_auto_detection(self):
        path = self.write_csv(
            [
                {"site": "marsh", "reed": 8, "sedge": 3},
                {"site": "pond", "reed": 1, "sedge": 5},
            ],
            headers=("site", "reed", "sedge"),
        )
        expected = {
            "marsh": {"reed": 8.0, "sedge": 3.0},
            "pond": {"reed": 1.0, "sedge": 5.0},
        }
        self.assertEqual(read_wide_csv(path), expected)
        self.assertEqual(read_communities_csv(path), expected)

    def test_wide_reader_rejects_duplicate_sites(self):
        path = self.write_csv(
            [
                {"site": "marsh", "reed": 8},
                {"site": "marsh", "reed": 2},
            ],
            headers=("site", "reed"),
        )
        with self.assertRaisesRegex(ValueError, "duplicate site"):
            read_wide_csv(path)

    def test_trait_reader(self):
        path = self.write_csv(
            [{"species": "oak", "height": 10, "mass": 4}],
            headers=("species", "height", "mass"),
        )
        self.assertEqual(
            read_traits_csv(path),
            {"oak": {"height": 10.0, "mass": 4.0}},
        )

    def test_site_metadata_reader(self):
        path = self.write_csv(
            [{"site": "forest", "treatment": "control", "year": 2026}],
            headers=("site", "treatment", "year"),
        )
        self.assertEqual(
            read_site_metadata_csv(path),
            {"forest": {"treatment": "control", "year": "2026"}},
        )

    def test_json_cli_output(self):
        path = self.write_csv(
            [
                {"site": "forest", "species": "oak", "abundance": 4},
                {"site": "forest", "species": "fern", "abundance": 4},
            ]
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main([str(path), "--format", "json"])
        self.assertEqual(code, 0)
        payload = json.loads(output.getvalue())
        self.assertEqual(payload["sites"][0]["site"], "forest")
        self.assertEqual(payload["sites"][0]["richness"], 2)
        self.assertEqual(payload["sites"][0]["sample_coverage"], 1)
        self.assertEqual(payload["pairwise"], [])
        self.assertEqual(payload["dataset"][0]["gamma_richness"], 2)
        self.assertEqual(len(payload["species"]), 2)
        self.assertEqual(payload["metadata"][0]["ecotally_version"], __version__)
        self.assertEqual(len(payload["metadata"][0]["source_sha256"]), 64)

    def test_json_report_contains_pairwise_comparison(self):
        path = self.write_csv(
            [
                {"site": "a", "species": "oak", "abundance": 2},
                {"site": "b", "species": "reed", "abundance": 2},
            ]
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main([str(path), "--format", "json"])
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(payload["pairwise"][0]["jaccard_dissimilarity"], 1)

    def test_cli_failure_has_nonzero_exit(self):
        errors = StringIO()
        with redirect_stderr(errors):
            code = main(["missing.csv"])
        self.assertEqual(code, 2)
        self.assertIn("error", errors.getvalue())

    def test_markdown_report(self):
        report = {
            "sites": [{"site": "marsh", "shannon": 0.123456}],
            "pairwise": [],
        }
        content = render_markdown(report)
        self.assertIn("# EcoTally biodiversity report", content)
        self.assertIn("| marsh | 0.1235 |", content)
        self.assertIn("No comparisons available", content)

    def test_square_dissimilarity_matrix(self):
        report = {
            "sites": [{"site": "b"}, {"site": "a"}],
            "pairwise": [
                {
                    "site_a": "a",
                    "site_b": "b",
                    "bray_curtis_dissimilarity": 0.25,
                }
            ],
        }
        content = render_matrix(report, "bray_curtis")
        self.assertEqual(
            content.splitlines(),
            ["site,a,b", "a,0.0,0.25", "b,0.25,0.0"],
        )

    def test_analysis_bundle_writes_manifest_json_and_csv_sections(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        output = Path(directory.name) / "bundle"
        report = {
            "metadata": [{"ecotally_version": __version__}],
            "sites": [{"site": "forest", "richness": 2}],
            "pairwise": [],
            "ordination": [
                {"site": "forest", "pcoa1": -0.2, "pcoa2": 0.0},
                {"site": "marsh", "pcoa1": 0.2, "pcoa2": 0.0},
            ],
            "ordination_axes": [
                {"proportion_explained": 1.0},
                {"proportion_explained": 0.0},
            ],
            "permdisp": [
                {
                    "f_value": 1.2,
                    "p_value": 0.4,
                    "permutation_mode": "monte_carlo",
                    "permutations_evaluated": 99,
                    "seed": 0,
                }
            ],
            "permdisp_groups": [{"group": "forest", "mean_distance_to_centroid": 0.2}],
            "permdisp_sites": [{"site": "forest", "distance_to_centroid": 0.2}],
        }
        files = write_bundle(report, output)
        self.assertIn("manifest.json", files)
        self.assertIn("sites.csv", files)
        self.assertTrue((output / "report.json").is_file())
        self.assertTrue((output / "report.md").is_file())
        self.assertTrue((output / "methods.md").is_file())
        self.assertTrue((output / "ordination.svg").is_file())
        manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
        self.assertEqual(manifest["ecotally_version"], __version__)
        self.assertEqual(manifest["version"], 2)
        self.assertEqual(set(manifest["sha256"]), set(manifest["files"]))
        for filename, expected_hash in manifest["sha256"].items():
            self.assertEqual(
                hashlib.sha256((output / filename).read_bytes()).hexdigest(),
                expected_hash,
            )
        self.assertIn("ordination.svg", manifest["files"])
        self.assertIn("permdisp.csv", manifest["files"])
        self.assertIn("permdisp_groups.csv", manifest["files"])
        self.assertIn("permdisp_sites.csv", manifest["files"])
        self.assertNotIn("pairwise.csv", manifest["files"])

    def test_bundle_cli_requires_output_directory(self):
        path = self.write_csv([{"site": "forest", "species": "oak", "abundance": 2}])
        errors = StringIO()
        with redirect_stderr(errors):
            code = main([str(path), "--format", "bundle"])
        self.assertEqual(code, 2)
        self.assertIn("requires --output", errors.getvalue())

    def test_empty_site_is_reported_instead_of_crashing(self):
        path = self.write_csv(
            [
                {"site": "empty", "oak": 0},
                {"site": "forest", "oak": 3},
            ],
            headers=("site", "oak"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main([str(path), "--format", "json"])
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(payload["sites"][0]["status"], "empty")
        self.assertEqual(payload["quality"][0]["code"], "empty_site")

    def test_cli_bootstrap_report(self):
        path = self.write_csv(
            [
                {"site": "forest", "species": "oak", "abundance": 4},
                {"site": "forest", "species": "fern", "abundance": 2},
            ]
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main([str(path), "--format", "json", "--bootstrap", "10"])
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(len(payload["uncertainty"]), 4)

    def test_cli_rarefaction_and_standardization(self):
        path = self.write_csv(
            [
                {"site": "a", "species": "oak", "abundance": 4},
                {"site": "a", "species": "fern", "abundance": 2},
                {"site": "b", "species": "oak", "abundance": 2},
                {"site": "b", "species": "fern", "abundance": 2},
            ]
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main([str(path), "--format", "json", "--rarefaction", "3"])
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(payload["dataset"][0]["standardized_sample_size"], 4)
        self.assertEqual(len(payload["rarefaction"]), 6)

    def test_cli_functional_diversity(self):
        observations = self.write_csv(
            [
                {"site": "forest", "species": "oak", "abundance": 3},
                {"site": "forest", "species": "fern", "abundance": 1},
            ]
        )
        traits = self.write_csv(
            [
                {"species": "oak", "height": 10},
                {"species": "fern", "height": 2},
            ],
            headers=("species", "height"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--format",
                    "json",
                    "--traits",
                    str(traits),
                    "--standardize-traits",
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(len(payload["functional"]), 4)

    def test_cli_hill_profile(self):
        path = self.write_csv(
            [
                {"site": "forest", "species": "oak", "abundance": 3},
                {"site": "forest", "species": "fern", "abundance": 1},
            ]
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main([str(path), "--format", "json", "--hill-orders", "0,0.5,1,2"])
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(len(payload["hill_profile"]), 4)
        self.assertEqual(payload["hill_profile"][0]["diversity"], 2)

    def test_cli_lcbd_significance(self):
        path = self.write_csv(
            [
                {"site": "a", "species": "oak", "abundance": 9},
                {"site": "a", "species": "reed", "abundance": 1},
                {"site": "b", "species": "oak", "abundance": 1},
                {"site": "b", "species": "reed", "abundance": 9},
            ]
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(path),
                    "--format",
                    "json",
                    "--lcbd-permutations",
                    "20",
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(len(payload["lcbd_significance"]), 2)
        self.assertEqual(payload["metadata"][0]["lcbd_permutations"], 20)

    def test_cli_joins_and_audits_site_metadata(self):
        observations = self.write_csv(
            [
                {"site": "forest", "species": "oak", "abundance": 3},
                {"site": "marsh", "species": "reed", "abundance": 4},
            ]
        )
        metadata = self.write_csv(
            [
                {"site": "forest", "habitat": "woodland"},
                {"site": "unused", "habitat": "grassland"},
            ],
            headers=("site", "habitat"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--format",
                    "json",
                    "--site-metadata",
                    str(metadata),
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        forest = next(row for row in payload["sites"] if row["site"] == "forest")
        self.assertEqual(forest["meta_habitat"], "woodland")
        self.assertEqual(
            {row["code"] for row in payload["metadata_issues"]},
            {"missing_site_metadata", "unused_site_metadata"},
        )
        self.assertEqual(len(payload["metadata"][0]["site_metadata_sha256"]), 64)

    def test_cli_group_summary(self):
        observations = self.write_csv(
            [
                {"site": "a1", "species": "oak", "abundance": 3},
                {"site": "a2", "species": "fern", "abundance": 4},
                {"site": "b1", "species": "reed", "abundance": 5},
            ]
        )
        metadata = self.write_csv(
            [
                {"site": "a1", "treatment": "control"},
                {"site": "a2", "treatment": "control"},
                {"site": "b1", "treatment": "restored"},
            ],
            headers=("site", "treatment"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--format",
                    "json",
                    "--site-metadata",
                    str(metadata),
                    "--group-by",
                    "treatment",
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        control = next(
            row for row in payload["group_summary"] if row["group"] == "control"
        )
        self.assertEqual(control["site_count"], 2)
        self.assertEqual(control["gamma_richness"], 2)
        self.assertEqual(payload["metadata"][0]["group_by"], "treatment")

    def test_group_by_requires_metadata(self):
        path = self.write_csv([{"site": "forest", "species": "oak", "abundance": 2}])
        errors = StringIO()
        with redirect_stderr(errors):
            code = main([str(path), "--group-by", "treatment"])
        self.assertEqual(code, 2)
        self.assertIn("requires --site-metadata", errors.getvalue())

    def test_cli_group_permutation_test(self):
        observations = self.write_csv(
            [
                {"site": "c1", "species": "oak", "abundance": 10},
                {"site": "c2", "species": "oak", "abundance": 10},
                {"site": "r1", "species": "oak", "abundance": 5},
                {"site": "r1", "species": "fern", "abundance": 5},
                {"site": "r2", "species": "oak", "abundance": 5},
                {"site": "r2", "species": "fern", "abundance": 5},
            ]
        )
        metadata = self.write_csv(
            [
                {"site": "c1", "treatment": "control"},
                {"site": "c2", "treatment": "control"},
                {"site": "r1", "treatment": "restored"},
                {"site": "r2", "treatment": "restored"},
            ],
            headers=("site", "treatment"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--format",
                    "json",
                    "--site-metadata",
                    str(metadata),
                    "--group-by",
                    "treatment",
                    "--group-metric",
                    "richness",
                    "--group-permutations",
                    "20",
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(payload["group_test"][0]["difference_b_minus_a"], 1)
        self.assertEqual(payload["group_test"][0]["permutations"], 20)

    def test_cli_pcoa_and_permanova_outputs_reproducible_tables(self):
        observations = self.write_csv(
            [
                {"site": "a1", "species": "x", "abundance": 10},
                {"site": "a1", "species": "y", "abundance": 0},
                {"site": "a2", "species": "x", "abundance": 9},
                {"site": "a2", "species": "y", "abundance": 1},
                {"site": "b1", "species": "x", "abundance": 1},
                {"site": "b1", "species": "y", "abundance": 9},
                {"site": "b2", "species": "x", "abundance": 0},
                {"site": "b2", "species": "y", "abundance": 10},
            ]
        )
        metadata = self.write_csv(
            [
                {"site": "a1", "treatment": "A"},
                {"site": "a2", "treatment": "A"},
                {"site": "b1", "treatment": "B"},
                {"site": "b2", "treatment": "B"},
            ],
            headers=("site", "treatment"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--format",
                    "json",
                    "--site-metadata",
                    str(metadata),
                    "--group-by",
                    "treatment",
                    "--pcoa-axes",
                    "2",
                    "--permanova-permutations",
                    "99",
                    "--permanova-seed",
                    "42",
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(len(payload["ordination"]), 4)
        self.assertEqual(payload["ordination"][0]["group_by"], "treatment")
        self.assertEqual(payload["ordination"][0]["group"], "A")
        self.assertEqual(payload["metadata"][0]["pcoa_axes"], 2)
        self.assertEqual(
            payload["metadata"][0]["permanova_permutations"],
            99,
        )
        self.assertEqual(payload["metadata"][0]["permdisp_permutations"], 99)
        result = payload["permanova"][0]
        self.assertAlmostEqual(result["pseudo_f"], 162.0)
        self.assertAlmostEqual(result["r_squared"], 81 / 82)
        self.assertAlmostEqual(result["p_value"], 1 / 3)
        self.assertEqual(result["permutation_mode"], "exact")
        self.assertEqual(result["permutations_evaluated"], 6)
        dispersion = payload["permdisp"][0]
        self.assertEqual(dispersion["coordinate_space"], "positive_pcoa_axes")
        self.assertEqual(dispersion["status"], "not_computable")
        self.assertIn("identical", dispersion["message"])
        self.assertEqual(payload["permdisp_groups"], [])
        self.assertEqual(payload["permdisp_sites"], [])

    def test_cli_exports_holm_adjusted_pairwise_permanova(self):
        observations = self.write_csv(
            [
                {"site": "a1", "species": "x", "abundance": 9},
                {"site": "a1", "species": "y", "abundance": 1},
                {"site": "a2", "species": "x", "abundance": 8},
                {"site": "a2", "species": "y", "abundance": 2},
                {"site": "b1", "species": "x", "abundance": 6},
                {"site": "b1", "species": "y", "abundance": 4},
                {"site": "b2", "species": "x", "abundance": 4},
                {"site": "b2", "species": "y", "abundance": 6},
                {"site": "c1", "species": "x", "abundance": 1},
                {"site": "c1", "species": "y", "abundance": 9},
                {"site": "c2", "species": "x", "abundance": 2},
                {"site": "c2", "species": "y", "abundance": 8},
            ]
        )
        metadata = self.write_csv(
            [
                {"site": "a1", "treatment": "A"},
                {"site": "a2", "treatment": "A"},
                {"site": "b1", "treatment": "B"},
                {"site": "b2", "treatment": "B"},
                {"site": "c1", "treatment": "C"},
                {"site": "c2", "treatment": "C"},
            ],
            headers=("site", "treatment"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--format",
                    "json",
                    "--site-metadata",
                    str(metadata),
                    "--group-by",
                    "treatment",
                    "--permanova-permutations",
                    "99",
                    "--pairwise-permanova",
                    "--pairwise-permdisp",
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertTrue(payload["metadata"][0]["pairwise_permanova"])
        self.assertEqual(payload["metadata"][0]["pairwise_p_adjust_method"], "holm")
        self.assertEqual(len(payload["pairwise_permanova"]), 3)
        self.assertTrue(
            all(
                row["adjustment_family_size"] == 3
                for row in payload["pairwise_permanova"]
            )
        )
        self.assertTrue(
            all("p_value_adjusted" in row for row in payload["pairwise_permanova"])
        )
        self.assertTrue(payload["metadata"][0]["pairwise_permdisp"])
        self.assertEqual(
            payload["metadata"][0]["pairwise_permdisp_p_adjust_method"],
            "holm",
        )
        self.assertEqual(len(payload["pairwise_permdisp"]), 3)
        self.assertTrue(
            all(
                row["adjustment_family_size"] == 3
                for row in payload["pairwise_permdisp"]
            )
        )
        self.assertTrue(
            all(
                row["status"] == "not_computable"
                for row in payload["pairwise_permdisp"]
            )
        )
        self.assertEqual(payload["pairwise_permdisp_groups"], [])
        self.assertEqual(payload["pairwise_permdisp_sites"], [])
        methods = render_methods(payload)
        self.assertIn("Holm's step-down", methods)
        self.assertIn("pairwise_permanova.csv", methods)
        self.assertIn("pairwise_permdisp.csv", methods)

    def test_cli_audits_paired_permutation_blocks(self):
        observations = self.write_csv(
            [
                {"site": "a1", "species": "x", "abundance": 10},
                {"site": "a1", "species": "y", "abundance": 0},
                {"site": "a2", "species": "x", "abundance": 9},
                {"site": "a2", "species": "y", "abundance": 1},
                {"site": "a3", "species": "x", "abundance": 7},
                {"site": "a3", "species": "y", "abundance": 3},
                {"site": "b1", "species": "x", "abundance": 3},
                {"site": "b1", "species": "y", "abundance": 7},
                {"site": "b2", "species": "x", "abundance": 1},
                {"site": "b2", "species": "y", "abundance": 9},
                {"site": "b3", "species": "x", "abundance": 0},
                {"site": "b3", "species": "y", "abundance": 10},
            ]
        )
        metadata = self.write_csv(
            [
                {
                    "site": "a1",
                    "treatment": "A",
                    "pair": "p1",
                    "elevation": "10",
                },
                {
                    "site": "b1",
                    "treatment": "B",
                    "pair": "p1",
                    "elevation": "12",
                },
                {
                    "site": "a2",
                    "treatment": "A",
                    "pair": "p2",
                    "elevation": "20",
                },
                {
                    "site": "b2",
                    "treatment": "B",
                    "pair": "p2",
                    "elevation": "24",
                },
                {
                    "site": "a3",
                    "treatment": "A",
                    "pair": "p3",
                    "elevation": "30",
                },
                {
                    "site": "b3",
                    "treatment": "B",
                    "pair": "p3",
                    "elevation": "36",
                },
            ],
            headers=("site", "treatment", "pair", "elevation"),
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--format",
                    "json",
                    "--site-metadata",
                    str(metadata),
                    "--group-by",
                    "treatment",
                    "--permanova-permutations",
                    "99",
                    "--permutation-block",
                    "pair",
                    "--mantel-field",
                    "elevation",
                    "--mantel-method",
                    "spearman",
                ]
            )
        payload = json.loads(output.getvalue())
        self.assertEqual(code, 0)
        self.assertEqual(payload["metadata"][0]["permutation_block"], "pair")
        self.assertEqual(
            payload["permanova"][0]["permutation_scheme"],
            "within_blocks",
        )
        self.assertEqual(payload["permanova"][0]["unique_labelings"], 8)
        self.assertEqual(payload["permanova"][0]["permutations_evaluated"], 8)
        self.assertEqual(len(payload["permutation_blocks"]), 3)
        self.assertTrue(
            all(
                row["group_counts"] == "A:1;B:1"
                for row in payload["permutation_blocks"]
            )
        )
        self.assertEqual(payload["metadata"][0]["mantel_fields"], "elevation")
        self.assertEqual(payload["mantel"][0]["method"], "spearman")
        self.assertEqual(payload["mantel"][0]["permutation_scheme"], "within_blocks")
        self.assertEqual(payload["mantel"][0]["permutations_evaluated"], 8)
        self.assertEqual(len(payload["mantel_sites"]), 6)
        self.assertEqual(len(payload["mantel_distances"]), 15)
        self.assertEqual(len(payload["mantel_blocks"]), 3)
        methods = render_methods(payload)
        self.assertIn("labels were permuted only within", methods)
        self.assertIn("do not fit the block as an explanatory term", methods)
        self.assertIn("Mantel test", methods)
        self.assertIn("not a response slope", methods)

    def test_methods_text_carries_parameters_cautions_and_references(self):
        report = {
            "metadata": [
                {
                    "ecotally_version": __version__,
                    "source_file": "observations.csv",
                    "source_sha256": "a" * 64,
                    "input_layout": "long",
                    "bootstrap_replicates": 200,
                    "rarefaction_points": 12,
                    "pcoa_axes": 2,
                    "permanova_permutations": 999,
                    "permanova_seed": 0,
                    "permdisp_permutations": 999,
                    "permdisp_center": "centroid",
                    "permdisp_coordinate_space": "positive_pcoa_axes",
                }
            ],
            "permanova": [
                {
                    "group_count": 2,
                    "group_by": "habitat",
                    "pseudo_f": 4.2,
                    "r_squared": 0.3,
                    "p_value": 0.01,
                    "permutation_mode": "monte_carlo",
                    "permutations_evaluated": 999,
                    "seed": 0,
                }
            ],
            "permdisp": [
                {
                    "f_value": 1.3,
                    "p_value": 0.2,
                    "permutation_mode": "monte_carlo",
                    "permutations_evaluated": 999,
                    "seed": 0,
                }
            ],
        }
        text = render_methods(report)
        self.assertIn("EcoTally v", text)
        self.assertIn("PCoA", text)
        self.assertIn("PERMANOVA", text)
        self.assertIn("PERMDISP", text)
        self.assertIn("within-group dispersion", text)
        self.assertIn("Anderson, M. J. (2001)", text)
        self.assertIn("Anderson, M. J. (2006)", text)
        self.assertIn("a" * 64, text)

    def test_markdown_table_preserves_columns_when_first_site_is_empty(self):
        observations = self.write_csv(
            [
                {"site": "a_empty", "species": "oak", "abundance": "0"},
                {"site": "b_full", "species": "oak", "abundance": "6"},
                {"site": "b_full", "species": "fern", "abundance": "4"},
            ]
        )
        output = StringIO()
        with redirect_stdout(output):
            code = main([str(observations), "--format", "markdown"])
        self.assertEqual(code, 0)
        markdown = output.getvalue()
        self.assertIn("| site | status | total_abundance | richness | shannon |", markdown)
        self.assertIn("b_full", markdown)

    def test_continuous_abundances_with_integer_site_total_do_not_crash(self):
        observations = self.write_csv(
            [
                {"site": "s1", "species": "oak", "abundance": "1.5"},
                {"site": "s1", "species": "fern", "abundance": "1.5"},
                {"site": "s2", "species": "oak", "abundance": "2.5"},
                {"site": "s2", "species": "fern", "abundance": "0.5"},
            ]
        )
        report = analyze(observations)
        self.assertEqual(len(report["sites"]), 2)
        self.assertNotIn("standardized_sample_size", report["dataset"][0])

    def test_duplicate_columns_and_non_finite_traits_are_rejected(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        root = Path(directory.name)
        duplicate_wide = root / "dup_wide.csv"
        duplicate_wide.write_text("site,oak,oak\ns1,1,2\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "duplicate CSV column"):
            read_communities_csv(duplicate_wide)

        nan_traits = root / "nan_traits.csv"
        nan_traits.write_text("species,height\noak,nan\n", encoding="utf-8")
        with self.assertRaisesRegex(ValueError, "must be finite"):
            read_traits_csv(nan_traits)

        trailing_blank = root / "blank_line.csv"
        trailing_blank.write_text(
            "site,species,abundance\ns1,oak,4\n\n   ,  , \n", encoding="utf-8"
        )
        self.assertEqual(read_communities_csv(trailing_blank), {"s1": {"oak": 4.0}})

    def test_cli_envfit_exports_bundle_vectors_methods_and_svg(self):
        root = Path(__file__).parents[1]
        observations = root / "examples" / "three-habitats.csv"
        metadata = root / "examples" / "three-habitats-metadata.csv"
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        bundle_dir = Path(directory.name) / "envfit-bundle"
        code = main(
            [
                str(observations),
                "--site-metadata",
                str(metadata),
                "--group-by",
                "habitat",
                "--pcoa-axes",
                "2",
                "--permutation-block",
                "transect",
                "--envfit-field",
                "elevation_m",
                "--envfit-permutations",
                "99",
                "--format",
                "bundle",
                "-o",
                str(bundle_dir),
            ]
        )
        self.assertEqual(code, 0)
        report = json.loads((bundle_dir / "report.json").read_text(encoding="utf-8"))
        self.assertEqual(report["metadata"][0]["envfit_fields"], "elevation_m")
        self.assertEqual(len(report["envfit"]), 1)
        self.assertEqual(report["envfit"][0]["status"], "ok")
        self.assertEqual(report["envfit"][0]["permutation_scheme"], "within_blocks")
        self.assertTrue((bundle_dir / "envfit.csv").is_file())
        self.assertTrue((bundle_dir / "envfit_sites.csv").is_file())
        self.assertTrue((bundle_dir / "envfit_blocks.csv").is_file())
        methods = (bundle_dir / "methods.md").read_text(encoding="utf-8")
        self.assertIn("envfit", methods)
        self.assertIn("Holm-adjusted", methods)
        svg = (bundle_dir / "ordination.svg").read_text(encoding="utf-8")
        self.assertIn('id="envfit-arrow"', svg)
        self.assertIn("elevation_m", svg)

        # Requires --pcoa-axes
        errors = StringIO()
        with redirect_stderr(errors):
            bad_code = main(
                [
                    str(observations),
                    "--site-metadata",
                    str(metadata),
                    "--envfit-field",
                    "elevation_m",
                ]
            )
        self.assertEqual(bad_code, 2)
        self.assertIn("--pcoa-axes", errors.getvalue())

    def test_cli_permdisp_center_median_exports_methods_and_tables(self):
        root = Path(__file__).parents[1]
        observations = root / "examples" / "three-habitats.csv"
        metadata = root / "examples" / "three-habitats-metadata.csv"
        output = StringIO()
        with redirect_stdout(output):
            code = main(
                [
                    str(observations),
                    "--site-metadata",
                    str(metadata),
                    "--group-by",
                    "habitat",
                    "--permanova-permutations",
                    "99",
                    "--permdisp-center",
                    "median",
                    "--pairwise-permdisp",
                    "--permutation-block",
                    "transect",
                    "--format",
                    "json",
                ]
            )
        self.assertEqual(code, 0)
        payload = json.loads(output.getvalue())
        self.assertEqual(payload["metadata"][0]["permdisp_center"], "median")
        self.assertEqual(payload["permdisp"][0]["center"], "median")
        self.assertIn("mean_distance_to_median", payload["permdisp_groups"][0])
        self.assertIn("distance_to_median", payload["permdisp_sites"][0])
        self.assertTrue(
            all(row["center"] == "median" for row in payload["pairwise_permdisp"])
        )
        methods = render_methods(payload)
        self.assertIn("spatial-median PERMDISP", methods)

    def test_cli_metric_jaccard_propagates_across_multivariate_outputs(self):
        observations = self.write_csv(
            [
                {"site": "a1", "species": "s1", "abundance": 5},
                {"site": "a1", "species": "s2", "abundance": 3},
                {"site": "a2", "species": "s1", "abundance": 4},
                {"site": "a2", "species": "s3", "abundance": 2},
                {"site": "a3", "species": "s1", "abundance": 6},
                {"site": "a3", "species": "s2", "abundance": 1},
                {"site": "a3", "species": "s4", "abundance": 1},
                {"site": "b1", "species": "s5", "abundance": 5},
                {"site": "b1", "species": "s6", "abundance": 2},
                {"site": "b2", "species": "s5", "abundance": 4},
                {"site": "b2", "species": "s7", "abundance": 3},
                {"site": "b3", "species": "s5", "abundance": 7},
                {"site": "b3", "species": "s6", "abundance": 1},
                {"site": "b3", "species": "s8", "abundance": 2},
            ]
        )
        metadata = self.write_csv(
            [
                {"site": "a1", "habitat": "A", "transect": "T1", "elevation_m": "100"},
                {"site": "a2", "habitat": "A", "transect": "T2", "elevation_m": "110"},
                {"site": "a3", "habitat": "A", "transect": "T3", "elevation_m": "120"},
                {"site": "b1", "habitat": "B", "transect": "T1", "elevation_m": "200"},
                {"site": "b2", "habitat": "B", "transect": "T2", "elevation_m": "215"},
                {"site": "b3", "habitat": "B", "transect": "T3", "elevation_m": "230"},
            ],
            headers=("site", "habitat", "transect", "elevation_m"),
        )
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        bundle_dir = Path(directory.name) / "jaccard-bundle"
        code = main(
            [
                str(observations),
                "--site-metadata",
                str(metadata),
                "--group-by",
                "habitat",
                "--metric",
                "jaccard",
                "--pcoa-axes",
                "2",
                "--permanova-permutations",
                "99",
                "--pairwise-permanova",
                "--pairwise-permdisp",
                "--permutation-block",
                "transect",
                "--envfit-field",
                "elevation_m",
                "--envfit-permutations",
                "99",
                "--mantel-field",
                "elevation_m",
                "--mantel-permutations",
                "99",
                "--format",
                "bundle",
                "-o",
                str(bundle_dir),
            ]
        )
        self.assertEqual(code, 0)
        report = json.loads((bundle_dir / "report.json").read_text(encoding="utf-8"))
        self.assertEqual(report["metadata"][0]["multivariate_metric"], "jaccard")
        self.assertEqual(report["metadata"][0]["pcoa_metric"], "jaccard")
        self.assertEqual(report["ordination_diagnostics"][0]["metric"], "jaccard")
        self.assertEqual(report["permanova"][0]["metric"], "jaccard")
        self.assertEqual(report["permdisp"][0]["metric"], "jaccard")
        self.assertEqual(report["mantel"][0]["matrix_a"], "jaccard")
        self.assertEqual(report["envfit"][0]["ordination"], "jaccard_pcoa")
        svg = (bundle_dir / "ordination.svg").read_text(encoding="utf-8")
        self.assertIn("Jaccard principal coordinates", svg)
        methods = (bundle_dir / "methods.md").read_text(encoding="utf-8")
        self.assertIn("Jaccard dissimilarities", methods)


if __name__ == "__main__":
    unittest.main()
