"""Regression test: a tAge row with no reported slope must not be published as direction "Zero"."""
import csv
import unittest
from pathlib import Path

import openpyxl

import v4_gene_sources as m


class LoadTageMissingSlopeTests(unittest.TestCase):
    def setUp(self):
        tmp = Path(__file__).resolve().parent / "_tmp_tage_fixture"
        tmp.mkdir(exist_ok=True)
        self.hgnc_path = tmp / "hgnc.txt"
        self.mgi_path = tmp / "mgi.rpt"
        self.transcriptomic_path = tmp / "transcriptomic.xlsx"

        with open(self.hgnc_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f,
                fieldnames=[
                    "status", "symbol", "name", "location", "hgnc_id",
                    "locus_group", "locus_type", "entrez_id",
                    "ensembl_gene_id", "uniprot_ids", "alias_symbol",
                    "prev_symbol",
                ],
                delimiter="\t",
            )
            writer.writeheader()
            writer.writerow({
                "status": "Approved", "symbol": "SOD2", "name": "superoxide dismutase 2",
                "location": "6q25.3", "hgnc_id": "HGNC:11180",
                "locus_group": "protein-coding gene", "locus_type": "gene with protein product",
                "entrez_id": "6648", "ensembl_gene_id": "", "uniprot_ids": "",
                "alias_symbol": "", "prev_symbol": "",
            })

        with open(self.mgi_path, "w", newline="", encoding="utf-8") as f:
            writer = csv.DictWriter(
                f,
                fieldnames=[
                    "DB Class Key", "NCBI Taxon ID", "Symbol", "EntrezGene ID",
                ],
                delimiter="\t",
            )
            writer.writeheader()
            writer.writerow({"DB Class Key": "1", "NCBI Taxon ID": "9606", "Symbol": "SOD2", "EntrezGene ID": "6648"})
            writer.writerow({"DB Class Key": "1", "NCBI Taxon ID": "10090", "Symbol": "Sod2", "EntrezGene ID": "20656"})

        workbook = openpyxl.Workbook()
        sheet = workbook.active
        sheet.title = "(R) Human aging multi-tissue"
        sheet.append([
            "Gene.symbol", "Entrez.ID", "Slope", "SE", "Pearson.corr",
            "P.Value", "P.Adjusted",
        ])
        # A retained row with no reported slope: real supplementary tables can leave it blank.
        sheet.append(["Sod2", "20656", None, 0.01, 0.2, 0.001, 0.01])
        workbook.save(self.transcriptomic_path)

        self.orig_hgnc_path = m.HGNC_PATH
        self.orig_mgi_path = m.MGI_PATH
        self.orig_transcriptomic_path = m.TRANSCRIPTOMIC_PATH
        self.orig_limit = m.TAGE_MAPPED_GENE_LIMIT
        m.HGNC_PATH = self.hgnc_path
        m.MGI_PATH = self.mgi_path
        m.TRANSCRIPTOMIC_PATH = self.transcriptomic_path
        m.TAGE_MAPPED_GENE_LIMIT = 1

    def tearDown(self):
        m.HGNC_PATH = self.orig_hgnc_path
        m.MGI_PATH = self.orig_mgi_path
        m.TRANSCRIPTOMIC_PATH = self.orig_transcriptomic_path
        m.TAGE_MAPPED_GENE_LIMIT = self.orig_limit
        self.hgnc_path.unlink(missing_ok=True)
        self.mgi_path.unlink(missing_ok=True)
        self.transcriptomic_path.unlink(missing_ok=True)
        self.hgnc_path.parent.rmdir()

    def test_missing_slope_is_not_reported_as_zero_direction(self):
        approved, aliases, _ = m.load_hgnc()
        mouse_to_human, _ = m.load_one_to_one_orthology()
        records, _ = m.load_tage(approved, aliases, mouse_to_human)
        record = records["SOD2"][0]
        self.assertIsNone(record["slope"])
        self.assertIsNone(record["direction"])


if __name__ == "__main__":
    unittest.main()
