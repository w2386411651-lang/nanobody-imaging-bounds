"""Offline checks on the audit mechanics and the aggregate figure."""
import json
import unittest
from fractions import Fraction
from xml.etree import ElementTree as ET

import audit
import figure
import ordinal


class AuditTests(unittest.TestCase):
    def test_ordered_blocks(self):
        ordinal._selftest()

    def test_trailing_zeros(self):
        self.assertEqual(audit.cell("1.20"), (Fraction(239, 200), Fraction(241, 200)))
        self.assertEqual(audit.cell("1.2"), (Fraction(23, 20), Fraction(5, 4)))

    def test_digest_precedes_parsing(self):
        with self.assertRaisesRegex(ValueError, "digest mismatch"):
            audit.read_tables(b"Wrong version")

    def test_rendered_figure_matches_results(self):
        raw = (audit.BASE / "results.json").read_text(encoding="utf8")
        svg = (audit.BASE / "bounds.svg").read_text(encoding="utf8")
        self.assertEqual(figure.render(json.loads(raw)), svg)
        self.assertTrue(ET.fromstring(svg).tag.endswith("}svg"))


if __name__ == "__main__":
    unittest.main()
