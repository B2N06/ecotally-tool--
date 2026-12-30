import tempfile
import unittest
from pathlib import Path
from unittest.mock import Mock

from ecotally.desktop import (
    COLORS,
    EcoTallyDesktop,
    analysis_options,
    analysis_plan_summary,
    build_inference_table_rows,
    compute_pcoa_canvas_geometry,
    group_inference_summary_text,
    metric_guide_text,
    ordination_summary_text,
    plain_language_summary,
    preview_tabular_file,
    suggest_environment_field,
    suggest_metadata_fields,
)


class DesktopLogicTests(unittest.TestCase):
    def test_metric_guide_explains_direction_and_formula(self):
        guide = metric_guide_text()
        self.assertIn("Simpson（1 − Σp²）越高", guide)
        self.assertIn("均匀度越接近 1", guide)
        self.assertIn("丰富度是物种数", guide)

    def test_analysis_start_ignores_duplicate_click(self):
        app = EcoTallyDesktop.__new__(EcoTallyDesktop)
        app.analysis_running = True
        app.start_analysis()

    def test_analysis_failure_message_survives_delayed_callback(self):
        callbacks = []
        app = EcoTallyDesktop.__new__(EcoTallyDesktop)
        app.root = Mock()
        app.root.after.side_effect = lambda _delay, callback: callbacks.append(callback)
        app._analysis_failed = Mock()
        app._schedule_analysis_failure("bad abundance on line 4")
        self.assertEqual(len(callbacks), 1)
        callbacks[0]()
        app._analysis_failed.assert_called_once_with("bad abundance on line 4")

    def test_selected_file_state_is_visually_distinct(self):
        self.assertNotEqual(COLORS["background"], COLORS["surface"])
        self.assertNotEqual(COLORS["background"], COLORS["surface_selected"])
        self.assertNotEqual(COLORS["surface"], COLORS["surface_selected"])
        self.assertNotEqual(COLORS["line"], COLORS["line_strong"])

    def test_preview_supports_detected_delimiters(self):
        directory = tempfile.TemporaryDirectory()
        self.addCleanup(directory.cleanup)
        source = Path(directory.name) / "data.tsv"
        source.write_text(
            "site\tspecies\tabundance\nforest\toak\t3\n",
            encoding="utf-8",
        )
        headers, rows = preview_tabular_file(source)
        self.assertEqual(headers, ["site", "species", "abundance"])
        self.assertEqual(rows, [["forest", "oak", "3"]])

    def test_student_choices_map_to_reproducible_parameters(self):
        options = analysis_options(
            sampling=True,
            uncertainty=True,
            hill_profile=True,
            traits_path="traits.csv",
        )
        self.assertEqual(options["bootstrap"], 200)
        self.assertEqual(options["rarefaction"], 12)
        self.assertEqual(options["hill_orders"], [0, 0.5, 1, 2, 3])
        self.assertTrue(options["standardize_trait_values"])
        self.assertEqual(options["pcoa_axes"], 2)

    def test_metadata_choices_enable_paired_research_inference(self):
        options = analysis_options(
            sampling=True,
            uncertainty=False,
            hill_profile=True,
            traits_path=None,
            metadata_path="sites.csv",
            group_by="habitat",
            permutation_block="transect",
            environment_field="elevation_m",
        )
        self.assertEqual(options["site_metadata_path"], Path("sites.csv"))
        self.assertEqual(options["group_by"], "habitat")
        self.assertEqual(options["permanova_permutations"], 999)
        self.assertEqual(options["permdisp_permutations"], 999)
        self.assertTrue(options["pairwise_permanova"])
        self.assertTrue(options["pairwise_permdisp"])
        self.assertEqual(options["permutation_block"], "transect")
        self.assertEqual(options["mantel_fields"], ["elevation_m"])
        self.assertEqual(options["mantel_method"], "spearman")
        self.assertEqual(options["envfit_fields"], ["elevation_m"])
        self.assertEqual(options["envfit_permutations"], 999)
        self.assertEqual(
            suggest_metadata_fields(["year", "transect", "habitat"]),
            ("habitat", "transect"),
        )
        self.assertEqual(
            suggest_environment_field(
                ["year", "elevation_m", "transect", "habitat"],
                excluded=("habitat", "transect"),
            ),
            "elevation_m",
        )

    def test_plain_language_summary(self):
        report = {
            "sites": [
                {
                    "site": "core",
                    "richness": 3,
                    "pielou_evenness": 0.6,
                    "shannon": 0.8,
                },
                {
                    "site": "edge",
                    "richness": 4,
                    "pielou_evenness": 0.9,
                    "shannon": 1.2,
                },
            ]
        }
        summary = plain_language_summary(report)
        self.assertIn("edge 的物种丰富度最高", summary)
        self.assertIn("edge 的个体分布最均匀", summary)

    def test_plain_language_summary_reports_equal_richness(self):
        report = {
            "sites": [
                {
                    "site": "core",
                    "richness": 3,
                    "pielou_evenness": 0.6,
                    "shannon": 0.8,
                },
                {
                    "site": "edge",
                    "richness": 3,
                    "pielou_evenness": 0.9,
                    "shannon": 1.2,
                },
            ]
        }
        summary = plain_language_summary(report)
        self.assertIn("各样方物种丰富度相同（均为 3 种）", summary)
        self.assertNotIn("core 的物种丰富度最高", summary)

    def test_plain_language_summary_reports_tied_leaders(self):
        report = {
            "sites": [
                {
                    "site": "north",
                    "richness": 5,
                    "pielou_evenness": 0.8,
                    "shannon": 1.1,
                },
                {
                    "site": "south",
                    "richness": 5,
                    "pielou_evenness": 0.8,
                    "shannon": 1.0,
                },
                {
                    "site": "west",
                    "richness": 3,
                    "pielou_evenness": 0.5,
                    "shannon": 0.7,
                },
            ]
        }
        summary = plain_language_summary(report)
        self.assertIn("north、south 的物种丰富度并列最高", summary)
        self.assertIn("north、south 的个体分布并列最均匀", summary)

    def test_ordination_summary_reports_explained_axes_and_warning(self):
        report = {
            "ordination_axes": [
                {"proportion_explained": 0.6},
                {"proportion_explained": 0.25},
            ],
            "ordination_diagnostics": [{"substantial_negative_eigenvalues": True}],
        }
        summary = ordination_summary_text(report)
        self.assertIn("85.0%", summary)
        self.assertIn("负特征值", summary)
        self.assertIn("SVG", summary)

    def test_group_inference_summary_explains_blocks_and_dispersion(self):
        summary = group_inference_summary_text(
            {
                "permanova": [
                    {
                        "pseudo_f": 4.2,
                        "r_squared": 0.3,
                        "p_value": 0.02,
                        "permutation_scheme": "within_blocks",
                        "permutation_block": "transect",
                    }
                ],
                "permdisp": [{"p_value": 0.2}],
                "pairwise_permanova": [
                    {
                        "comparison": "control vs restored",
                        "status": "ok",
                        "significant_adjusted": True,
                    }
                ],
                "pairwise_permdisp": [
                    {
                        "comparison": "control vs restored",
                        "status": "ok",
                        "significant_adjusted": True,
                    }
                ],
                "mantel": [
                    {
                        "environment_field": "elevation_m",
                        "mantel_r": 0.7,
                        "p_value": 0.03,
                        "permutation_scheme": "within_blocks",
                        "permutation_block": "transect",
                    }
                ],
                "envfit": [
                    {
                        "environment_field": "elevation_m",
                        "status": "ok",
                        "r_squared": 0.85,
                        "p_value_adjusted": 0.02,
                    }
                ],
            }
        )
        self.assertIn("达到常用的 0.05", summary)
        self.assertIn("transect 的各区组内置换", summary)
        self.assertIn("未提示明显", summary)
        self.assertIn("不是因果效应证明", summary)
        self.assertIn("Holm 校正后", summary)
        self.assertIn("control vs restored", summary)
        self.assertIn("两两 PERMDISP", summary)
        self.assertIn("离散度不等", summary)
        self.assertIn("Mantel r=0.7", summary)
        self.assertIn("不是响应斜率", summary)
        self.assertIn("排序向量", summary)
        self.assertIn("R²=0.85", summary)

    def test_stale_analysis_callbacks_are_ignored_after_reset(self):
        app = EcoTallyDesktop.__new__(EcoTallyDesktop)
        app._analysis_run_id = 2
        app.analysis_running = True
        app.report = None
        app.root = Mock()
        app.status_text = Mock()
        app.show_results = Mock()
        app._analysis_complete({"sites": []}, run_id=1)
        self.assertIsNone(app.report)
        app.show_results.assert_not_called()
        app._analysis_failed("stale error", run_id=1)
        app.status_text.set.assert_not_called()

    def test_analysis_options_supports_metric_and_spatial_median_center(self):
        options = analysis_options(
            sampling=False,
            uncertainty=False,
            hill_profile=False,
            traits_path=None,
            metadata_path="sites.csv",
            group_by="habitat",
            metric="jaccard",
            permdisp_center="median",
        )
        self.assertEqual(options["metric"], "jaccard")
        self.assertEqual(options["permdisp_center"], "median")
        with self.assertRaises(ValueError):
            analysis_options(
                sampling=False,
                uncertainty=False,
                hill_profile=False,
                traits_path=None,
                permdisp_center="invalid",
            )

    def test_analysis_plan_summary_flags_conflicts_and_lists_methods(self):
        text, warn = analysis_plan_summary(
            sampling=True,
            uncertainty=False,
            hill_profile=True,
            has_traits=False,
            has_metadata=True,
            group_by="habitat",
            permutation_block="transect",
            environment_field="elevation_m",
            metric="sorensen",
            permdisp_center="median",
        )
        self.assertFalse(warn)
        self.assertIn("Sørensen PCoA", text)
        self.assertIn("空间中位数 PERMDISP", text)
        self.assertIn("区组 transect", text)
        self.assertIn("envfit（elevation_m）", text)

        conflict_text, conflict = analysis_plan_summary(
            sampling=False,
            uncertainty=False,
            hill_profile=False,
            has_traits=False,
            has_metadata=True,
            group_by="habitat",
            permutation_block="habitat",
            environment_field="",
        )
        self.assertTrue(conflict)
        self.assertIn("不能重复", conflict_text)

    def test_inference_table_rows_and_pcoa_canvas_geometry(self):
        report = {
            "sites": [
                {"site": "s1", "richness": 3, "shannon": 1.0},
                {"site": "s2", "richness": 4, "shannon": 1.2},
            ],
            "ordination": [
                {"site": "s1", "pcoa1": -0.4, "pcoa2": 0.1, "group_by": "h", "group": "A"},
                {"site": "s2", "pcoa1": 0.4, "pcoa2": -0.1, "group_by": "h", "group": "B"},
            ],
            "ordination_axes": [
                {"proportion_explained": 0.75},
                {"proportion_explained": 0.25},
            ],
            "ordination_diagnostics": [
                {"metric": "jaccard", "negative_eigenvalue_ratio": 0.02, "substantial_negative_eigenvalues": True}
            ],
            "permanova": [
                {
                    "group_by": "h",
                    "pseudo_f": 5.0,
                    "r_squared": 0.6,
                    "p_value": 0.02,
                    "permutation_scheme": "within_blocks",
                    "permutation_block": "t",
                    "permutations_evaluated": 8,
                    "permutation_mode": "exact",
                }
            ],
            "permdisp": [
                {
                    "group_by": "h",
                    "center": "median",
                    "f_value": 1.1,
                    "p_value": 0.5,
                    "permutation_scheme": "within_blocks",
                    "permutation_block": "t",
                    "permutations_evaluated": 8,
                    "permutation_mode": "exact",
                }
            ],
            "envfit": [
                {
                    "environment_field": "elev",
                    "status": "ok",
                    "r_squared": 0.9,
                    "p_value_raw": 0.02,
                    "p_value_adjusted": 0.02,
                    "significant_adjusted": True,
                    "pcoa1_arrow": 0.85,
                    "pcoa2_arrow": 0.42,
                    "permutations_evaluated": 8,
                    "permutation_mode": "exact",
                }
            ],
        }
        rows = build_inference_table_rows(report)
        self.assertEqual(len(rows), 3)
        self.assertIn("空间中位数", rows[1][0])
        self.assertEqual(rows[2][0], "环境向量 (envfit)")

        geom = compute_pcoa_canvas_geometry(report, 760, 420)
        self.assertIsNotNone(geom)
        self.assertEqual(geom["metric_label"], "Jaccard")
        self.assertEqual(len(geom["points"]), 2)
        self.assertEqual(len(geom["vectors"]), 1)
        self.assertTrue(geom["substantial_negative"])

    def test_live_tk_workflow_geometry_at_minimum_size(self):
        from tkinter import TclError, Tk

        try:
            root = Tk()
        except TclError:
            self.skipTest("Tk display unavailable in this environment")
        root.withdraw()
        try:
            app = EcoTallyDesktop(root)
            root.geometry("980x680")
            root.update_idletasks()

            # Step 1: Load built-in 3-habitat research example.
            app.load_research_example()
            root.update_idletasks()
            btn_bottom = (
                app.continue_button.winfo_rooty()
                - root.winfo_rooty()
                + app.continue_button.winfo_height()
            )
            self.assertLessEqual(btn_bottom, 680)
            self.assertEqual(app.group_field.get(), "habitat")
            self.assertEqual(app.block_field.get(), "transect")
            self.assertEqual(app.environment_field.get(), "elevation_m")

            # Step 2: Check analysis screen & start button visibility at 980x680.
            app.validate_and_continue()
            root.update_idletasks()
            start_bottom = (
                app.start_button.winfo_rooty()
                - root.winfo_rooty()
                + app.start_button.winfo_height()
            )
            self.assertLessEqual(start_bottom, 680)

            # Step 3: Run analysis synchronously via CLI helper and verify 5 tabs + PCoA.
            from ecotally.cli import analyze

            options = analysis_options(
                sampling=True,
                uncertainty=False,
                hill_profile=True,
                traits_path=None,
                metadata_path=app.metadata_path,
                group_by=app.group_field.get(),
                permutation_block=app.block_field.get(),
                environment_field=app.environment_field.get(),
                metric="bray_curtis",
                permdisp_center="median",
            )
            report = analyze(app.source_path, **options)
            app._analysis_complete(report)
            root.update_idletasks()
            self.assertEqual(app.results_notebook.index("end"), 6)
            export_bottom = (
                app.export_bundle_button.winfo_rooty()
                - root.winfo_rooty()
                + app.export_bundle_button.winfo_height()
            )
            self.assertLessEqual(export_bottom, 680)
            self.assertEqual(len(app.history), 1)

            # Switch to PCoA tab, verify points & hover tooltip lifecycle.
            app.results_notebook.select(1)
            root.update_idletasks()
            self.assertEqual(len(app._pcoa_points), 9)
            first_pt = app._pcoa_points[0]
            app._on_pcoa_hover(Mock(x=first_pt["x"], y=first_pt["y"]))
            self.assertEqual(len(app._pcoa_tooltip_items), 3)
            app._clear_pcoa_tooltip()
            self.assertEqual(app._pcoa_tooltip_items, [])

            # History view renders cleanly.
            app.show_history()
            root.update_idletasks()
        finally:
            root.destroy()


if __name__ == "__main__":
    unittest.main()
