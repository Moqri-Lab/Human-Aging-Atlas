"""Regression tests for links to the original aging-evidence records."""

import unittest

from v4_gene_sources import genage_source_url, longevity_source_url


class SourceUrlTests(unittest.TestCase):
    def test_longevity_ids_are_prefixed_once(self):
        for report_id in ("53", 53, "G53"):
            self.assertEqual(
                longevity_source_url(report_id),
                "https://genomics.senescence.info/longevity/entry.php?id=G53",
            )

    def test_unexpected_longevity_ids_fail_loudly(self):
        for report_id in (None, "", "G", "g53", "GG53"):
            with self.subTest(report_id=report_id), self.assertRaises(ValueError):
                longevity_source_url(report_id)

    def test_genage_links_use_the_source_symbol(self):
        self.assertEqual(
            genage_source_url("ARNTL"),
            "https://genomics.senescence.info/genes/entry.php?hgnc=ARNTL",
        )
        with self.assertRaises(ValueError):
            genage_source_url(None)


if __name__ == "__main__":
    unittest.main()
