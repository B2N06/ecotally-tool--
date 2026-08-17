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


if __name__ == "__main__":
    unittest.main()
