import unittest
from xml.etree import ElementTree

from ecotally.ordination_svg import render_ordination_svg


class OrdinationSvgTests(unittest.TestCase):
    def test_svg_is_accessible_grouped_and_valid_xml(self):
        report = {
            "ordination": [
                {
                    "site": "edge-1",
                    "pcoa1": -0.4,
                    "pcoa2": 0.1,
                    "group_by": "habitat",
                    "group": "edge",
                },
                {
                    "site": "core-1",
                    "pcoa1": 0.4,
                    "pcoa2": -0.1,
                    "group_by": "habitat",
                    "group": "interior",
                },
            ],
            "ordination_axes": [
                {"proportion_explained": 0.8},
                {"proportion_explained": 0.2},
            ],
            "ordination_diagnostics": [
                {
                    "negative_eigenvalue_ratio": 0.025,
                    "substantial_negative_eigenvalues": True,
                }
            ],
        }
        svg = render_ordination_svg(report)
        root = ElementTree.fromstring(svg)
        self.assertTrue(root.tag.endswith("svg"))
        self.assertEqual(root.attrib["role"], "img")
        self.assertIn("Bray–Curtis principal coordinates", svg)
        self.assertIn("PCoA 1 (80.0%)", svg)
        self.assertIn("habitat", svg)
        self.assertIn("edge-1", svg)
        self.assertIn("negative eigenvalue ratio 2.5%", svg)

    def test_svg_requires_two_scores(self):
        with self.assertRaisesRegex(ValueError, "at least two"):
            render_ordination_svg(
                {
                    "ordination": [
                        {"site": "only", "pcoa1": 0.0, "pcoa2": 0.0}
                    ]
                }
            )

    def test_svg_expands_height_for_many_groups_and_flips_right_edge_labels(self):
        rows = [
            {
                "site": f"site-{index:02d}",
                "pcoa1": float(index) / 20.0,
                "pcoa2": float(index % 4) / 10.0,
                "group_by": "zone",
                "group": f"group-{index:02d}",
            }
            for index in range(20)
        ]
        svg = render_ordination_svg(
            {
                "ordination": rows,
                "ordination_axes": [
                    {"proportion_explained": 0.7},
                    {"proportion_explained": 0.3},
                ],
            }
        )
        root = ElementTree.fromstring(svg)
        self.assertGreater(int(root.attrib["height"]), 640)
        self.assertIn('text-anchor="end"', svg)

    def test_svg_overlays_envfit_vectors_when_present(self):
        report = {
            "ordination": [
                {"site": "s1", "pcoa1": -0.5, "pcoa2": -0.2, "group_by": "h", "group": "A"},
                {"site": "s2", "pcoa1": -0.2, "pcoa2": 0.4, "group_by": "h", "group": "A"},
                {"site": "s3", "pcoa1": 0.3, "pcoa2": -0.3, "group_by": "h", "group": "B"},
                {"site": "s4", "pcoa1": 0.4, "pcoa2": 0.1, "group_by": "h", "group": "B"},
            ],
            "ordination_axes": [
                {"proportion_explained": 0.75},
                {"proportion_explained": 0.25},
            ],
            "envfit": [
                {
                    "environment_field": "elevation_m",
                    "status": "ok",
                    "r_squared": 0.86,
                    "pcoa1_arrow": 0.82,
                    "pcoa2_arrow": 0.43,
                    "significant_adjusted": True,
                },
                {
                    "environment_field": "constant_col",
                    "status": "not_computable",
                    "r_squared": "",
                    "pcoa1_arrow": "",
                    "pcoa2_arrow": "",
                    "significant_adjusted": "",
                },
            ],
        }
        svg = render_ordination_svg(report)
        root = ElementTree.fromstring(svg)
        self.assertTrue(root.tag.endswith("svg"))
        self.assertIn('id="envfit-arrow"', svg)
        self.assertIn("elevation_m (R²=0.86)", svg)
        self.assertIn("Env. vectors", svg)
        self.assertIn("Vectors scaled by √R²", svg)
        self.assertNotIn("constant_col", svg)


if __name__ == "__main__":
    unittest.main()
