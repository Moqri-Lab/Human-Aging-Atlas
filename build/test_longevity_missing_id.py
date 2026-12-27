"""Regression test: a retained LongevityMap row with a blank id must not crash load_longevity."""
import csv
import unittest
from pathlib import Path

import openpyxl

import v4_gene_sources as m


class LoadLongevityMissingIdTests(unittest.TestCase):
    def setUp(self):
        tmp = Path(__file__).resolve().parent / "_tmp_longevity_fixture"
        tmp.mkdir(exist_ok=True)
        self.longevity_path = tmp / "longevity.csv"
        self.workbook_path = tmp / "curation.xlsx"

        with open(self.longevity_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f, fieldnames=["Gene(s)", "id", "PubMed", "Association", "Population", "Variant(s)"]
            )
            writer.writeheader()
            # a retained, gene-matched row with no report id: real LongevityMap rows can lack one
            writer.writerow({"Gene(s)": "SOD2", "id": "", "PubMed": "", "Association": "", "Population": "", "Variant(s)": ""})

        workbook = openpyxl.Workbook()
        sheet = workbook.active
        sheet.title = "LongevityMap"
        sheet.append(["Gene", "Include"])
        sheet.append(["SOD2", 1])
        workbook.save(self.workbook_path)

        self.orig_longevity_path = m.LONGEVITY_PATH
        self.orig_curation_workbook = m.CURATION_WORKBOOK
        m.LONGEVITY_PATH = self.longevity_path
        m.CURATION_WORKBOOK = self.workbook_path

    def tearDown(self):
        m.LONGEVITY_PATH = self.orig_longevity_path
        m.CURATION_WORKBOOK = self.orig_curation_workbook
        self.longevity_path.unlink(missing_ok=True)
        self.workbook_path.unlink(missing_ok=True)
        self.longevity_path.parent.rmdir()

    def test_blank_report_id_does_not_crash_the_build(self):
        approved = {"SOD2": {}}
        aliases: dict[str, str] = {}
        records, stats = m.load_longevity({"SOD2"}, approved, aliases)
        self.assertIn("SOD2", records)
        self.assertIsNone(records["SOD2"][0]["sourceUrl"])


if __name__ == "__main__":
    unittest.main()
