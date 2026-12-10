#!/usr/bin/env python3
"""Validate the reduced source-traceable Human Aging Atlas release."""

from __future__ import annotations

import csv
import gzip
import hashlib
import html
import json
import math
import os
import re
from pathlib import Path
from typing import Any
from urllib.parse import urlparse

import pandas as pd

from build_data import add_evidence_urls
from source_loaders import (
    attach_reactome_metabolites,
    attach_reactome_proteins,
    load_chebi,
    load_hgnc,
    load_metaboage,
    natural_key,
    load_reactome,
    load_uniprot,
)
from v4_gene_sources import build_v4_gene_sources, genage_source_url, longevity_source_url
from v4_gene_sources import ORGANAGE_PATH


PROJECT_DIR = Path(__file__).resolve().parent.parent
WORKSPACE = PROJECT_DIR.parent
DATA_DIR = PROJECT_DIR / "data"
DOWNLOADS = Path(
    os.environ.get(
        "HAA_SOURCE_ROOT",
        WORKSPACE / "outputs" / "atlas_dataset_downloads" / "files",
    )
).expanduser().resolve()
PUBLIC_ATLAS = Path(
    os.environ.get("HAA_LEGACY_ATLAS_ROOT", WORKSPACE / "aging-evidence-atlas")
).expanduser().resolve()
ORGANAGE_COMMIT = "59303fd0dccc191be1ff34bf0bbf5efd8b90387a"
EXPECTED_TYPES = {"gene", "cpg", "protein", "metabolite", "pathway"}
EXPECTED_MODULES = {
    "genomics",
    "epigenomics",
    "transcriptomics",
    "proteomics",
    "metabolomics",
    "pathways",
}
EXPECTED_COUNTS = {
    "gene": 1966,
    "cpg": 984,
    "protein": 575,
    "metabolite": 270,
    "pathway": 1154,
}
FORBIDDEN_GENERATED_PHRASES = (
    "HGNC classifies",
    "Encoding-gene function summary",
    "Variant not reported",
)


def fail(message: str) -> None:
    raise AssertionError(message)


def load_json(path: Path) -> Any:
    def reject_constant(value: str) -> None:
        fail(f"{path}: non-finite JSON number {value}")

    return json.loads(
        path.read_text(encoding="utf-8"),
        parse_constant=reject_constant,
    )


def require_fields(record: dict[str, Any], fields: tuple[str, ...], context: str) -> None:
    missing = [
        field
        for field in fields
        if record.get(field) in (None, "", [], {})
    ]
    if missing:
        fail(f"{context}: missing {', '.join(missing)}")


def require_url(url: Any, context: str) -> None:
    parsed = urlparse(str(url or ""))
    if parsed.scheme != "https" or not parsed.netloc:
        fail(f"{context}: invalid source URL {url!r}")


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def checksum_source_path(path: str) -> Path:
    prefixes = {
        "legacy_atlas/": PUBLIC_ATLAS,
        "atlas_dataset_downloads/files/": DOWNLOADS,
        "organage/": ORGANAGE_PATH.parent,
        "human-aging-atlas-v3-internal/": PROJECT_DIR,
        "human-aging-atlas-v4/": PROJECT_DIR,
    }
    for prefix, root in prefixes.items():
        if path.startswith(prefix):
            return root / path.removeprefix(prefix)
    fail(f"unrecognized manifest source path: {path}")


def require_reactome_pathway_url(
    url: Any,
    pathway_id: str,
    context: str,
) -> None:
    require_url(url, context)
    expected = f"https://reactome.org/content/detail/{pathway_id}"
    if str(url).rstrip("/") != expected:
        fail(f"{context}: expected readable pathway URL {expected!r}, got {url!r}")


def require_reactome_entity_url(
    url: Any,
    pathway_id: str,
    entity_id: str,
    context: str,
) -> None:
    require_url(url, context)
    parsed = urlparse(str(url))
    if (
        parsed.netloc != "reactome.org"
        or parsed.path.rstrip("/") != "/PathwayBrowser"
        or f"/{pathway_id}" not in parsed.fragment
        or f"SEL={entity_id}" not in parsed.fragment
    ):
        fail(
            f"{context}: expected Reactome PathwayBrowser URL selecting "
            f"{entity_id} in {pathway_id}, got {url!r}"
        )


def walk(value: Any):
    if isinstance(value, dict):
        yield value
        for child in value.values():
            yield from walk(child)
    elif isinstance(value, list):
        for child in value:
            yield from walk(child)


def scalar_values(value: Any):
    if isinstance(value, dict):
        for child in value.values():
            yield from scalar_values(child)
    elif isinstance(value, list):
        for child in value:
            yield from scalar_values(child)
    else:
        yield value


def validate_json_release() -> int:
    paths = sorted(PROJECT_DIR.rglob("*.json"))
    for path in paths:
        payload = load_json(path)
        for value in scalar_values(payload):
            if isinstance(value, float) and not math.isfinite(value):
                fail(f"{path}: non-finite JSON number")
            if (
                path.is_relative_to(DATA_DIR)
                and isinstance(value, str)
                and (value.startswith("/Users/") or "file://" in value)
            ):
                fail(f"{path}: local filesystem path published")
    return len(paths)


def source_scalar(value: Any) -> Any:
    if isinstance(value, dict) and "value" in value:
        value = value["value"]
    try:
        return None if pd.isna(value) else value
    except (TypeError, ValueError):
        return value


def normalized_text(value: Any) -> str:
    value = source_scalar(value)
    if value is None:
        return ""
    if isinstance(value, float) and value.is_integer():
        value = int(value)
    return str(value).strip()


def plain_text(value: Any) -> str:
    text = html.unescape(normalized_text(value))
    text = re.sub(r"<[^>]+>", " ", text)
    return re.sub(r"\s+", " ", text).strip()


def require_source_value(
    actual: Any,
    expected: Any,
    context: str,
) -> None:
    if isinstance(actual, dict):
        expected_text = normalized_text(expected)
        display = normalized_text(actual.get("display"))
        qualifier = normalized_text(actual.get("qualifier"))
        if display == expected_text:
            return
        if qualifier == "upper_bound" and expected_text.startswith("<"):
            require_source_value(
                actual.get("value"),
                expected_text.removeprefix("<"),
                context,
            )
            return
    actual = source_scalar(actual)
    expected = source_scalar(expected)
    if actual is None and expected is None:
        return
    try:
        actual_number = float(actual)
        expected_number = float(expected)
    except (TypeError, ValueError):
        if normalized_text(actual) != normalized_text(expected):
            fail(
                f"{context}: published {actual!r} differs from source "
                f"{expected!r}"
            )
        return
    if not math.isclose(
        actual_number,
        expected_number,
        rel_tol=1e-10,
        abs_tol=0.0,
    ):
        fail(
            f"{context}: published {actual!r} differs from source "
            f"{expected!r}"
        )


def source_row(
    frame: pd.DataFrame,
    row_number: Any,
    first_data_row: int,
    context: str,
) -> pd.Series:
    index = int(row_number) - first_data_row
    if index < 0 or index >= len(frame):
        fail(f"{context}: source row {row_number} is out of range")
    return frame.iloc[index]


def read_tsv_rows(path: Path) -> dict[int, list[str]]:
    with path.open(encoding="utf-8") as handle:
        return {
            row_number: row
            for row_number, row in enumerate(
                csv.reader(handle, delimiter="\t"),
                1,
            )
        }


def uniprot_function(value: Any) -> str:
    text = normalized_text(value)
    text = re.sub(r"^FUNCTION:\s*", "", text)
    text = re.sub(r"\s*\{[^{}]*\}\.?", "", text)
    return re.sub(r"\s+", " ", text).strip()


def uniprot_recommended_name(value: Any) -> str:
    text = normalized_text(value)
    match = re.match(r"^(.+?)(?=\s+\(|$)", text)
    return (match.group(1) if match else text).strip()


def validate_source_replay(
    entities: dict[str, dict[str, dict[str, Any]]],
) -> None:
    genage = pd.read_csv(
        DOWNLOADS / "01_GenAge" / "human_genes" / "genage_human.csv"
    )
    longevity = pd.read_csv(
        DOWNLOADS
        / "02_LongevityMap"
        / "longevity_genes"
        / "longevity.csv"
    )
    epigenetic_path = (
        DOWNLOADS / "03_cAge" / "13073_2023_1161_MOESM4_ESM.xlsx"
    )
    epigenetic = {
        sheet: pd.read_excel(
            epigenetic_path,
            sheet_name=sheet,
            header=2,
        )
        for sheet in ("S1", "S3", "S4")
    }
    epigenetic_titles = {
        sheet: plain_text(
            pd.read_excel(
                epigenetic_path,
                sheet_name=sheet,
                header=None,
                nrows=1,
            ).iat[0, 0]
        )
        for sheet in ("S1", "S3")
    }
    transcriptomic = pd.read_excel(
        DOWNLOADS / "05_tAge" / "41586_2026_10542_MOESM4_ESM.xlsx",
        sheet_name="(R) Human aging multi-tissue",
    )
    organage = pd.read_csv(ORGANAGE_PATH)
    metaboage = pd.read_excel(
        DOWNLOADS / "13_MetaboAge" / "variation-data.xlsx"
    )

    reactome_root = DOWNLOADS / "16_Reactome"
    reactome_rows = {
        name: read_tsv_rows(reactome_root / name)
        for name in (
            "NCBI2Reactome_PE_Pathway.txt",
            "UniProt2Reactome_PE_Pathway.txt",
            "ChEBI2Reactome_PE_Pathway.txt",
        )
    }
    reactome_snapshot = load_json(
        PROJECT_DIR / "source_snapshots" / "reactome_pathways.json"
    ).get("records", {})

    protein_ids = set(entities["protein"])
    uniprot_rows: dict[str, dict[str, str]] = {}
    with gzip.open(
        DOWNLOADS / "27_UniProt" / "uniprot_human_9606.tsv.gz",
        "rt",
        encoding="utf-8",
    ) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            if row.get("Entry") in protein_ids:
                uniprot_rows[row["Entry"]] = row

    metabolite_ids = set(entities["metabolite"])
    chebi_rows: dict[str, dict[str, str]] = {}
    with gzip.open(
        DOWNLOADS / "14_ChEBI" / "compounds.tsv.gz",
        "rt",
        encoding="utf-8",
    ) as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            chebi_id = row.get("chebi_accession") or f"CHEBI:{row['id']}"
            if chebi_id in metabolite_ids:
                chebi_rows[chebi_id] = row

    for symbol, gene in entities["gene"].items():
        evidence = gene.get("evidence", {})
        genage_record = evidence.get("genAgeHuman")
        if genage_record:
            row = source_row(
                genage,
                genage_record["sourceRow"],
                2,
                f"{symbol} GenAge",
            )
            require_source_value(
                genage_record.get("sourceSymbol"),
                row.get("symbol"),
                f"{symbol} GenAge symbol",
            )
            require_source_value(
                genage_record.get("genAgeId"),
                row.get("GenAge ID"),
                f"{symbol} GenAge ID",
            )
            for field, source_field in (
                ("entrezGeneId", "entrez gene id"),
                ("uniprotEntry", "uniprot"),
            ):
                require_source_value(
                    genage_record.get(field),
                    row.get(source_field),
                    f"{symbol} GenAge {field}",
                )
            expected_basis = [
                item.strip()
                for item in normalized_text(row.get("why")).split(",")
                if item.strip()
            ]
            if genage_record.get("evidenceBasis") != expected_basis:
                fail(f"{symbol}: GenAge evidence basis differs from source")

        for record in evidence.get("longevityMap", []):
            row = source_row(
                longevity,
                record["sourceRow"],
                2,
                f"{symbol} LongevityMap",
            )
            for field, source_field in (
                ("reportId", "id"),
                ("association", "Association"),
                ("population", "Population"),
                ("variants", "Variant(s)"),
                ("sourceSymbol", "Gene(s)"),
                ("pubmedId", "PubMed"),
            ):
                require_source_value(
                    record.get(field),
                    row.get(source_field),
                    f"{symbol} LongevityMap {field}",
                )

        for key in ("epigeneticAge", "epigeneticMortality"):
            for record in evidence.get(key, []):
                row = source_row(
                    epigenetic[record["sourceSheet"]],
                    record["sourceRow"],
                    4,
                    f"{symbol} {key}",
                )
                require_source_value(
                    record.get("cpg"),
                    row.get("CpG"),
                    f"{symbol} {key} CpG",
                )
                for field, source_field in (
                    ("cpgChromosome", "Chrom"),
                    ("cpgPosition", "Position"),
                    ("standardError", "SE"),
                    ("pValue", "p"),
                ):
                    require_source_value(
                        record.get(field),
                        row.get(source_field),
                        f"{symbol} {key} {field}",
                    )
                source_symbols = set(
                    re.findall(r"[A-Za-z0-9-]+", normalized_text(row.get("Gene")))
                )
                mapped_symbols = {
                    item.get("sourceSymbol")
                    for item in record.get("geneAnnotations", [])
                }
                if not mapped_symbols.issubset(source_symbols):
                    fail(f"{symbol} {key}: gene annotation differs from source")
                if key == "epigeneticAge":
                    require_source_value(
                        record.get("beta"),
                        row.get("Beta"),
                        f"{symbol} {key} beta",
                    )
                else:
                    for field, source_field in (
                        ("logHazardRatio", "logHR"),
                        ("zStatistic", "Z"),
                        ("hazardRatio", "HR"),
                        ("hazardRatioCiLow", "HR_CI95_Low"),
                        ("hazardRatioCiHigh", "HR_CI95_High"),
                    ):
                        require_source_value(
                            record.get(field),
                            row.get(source_field),
                            f"{symbol} {key} {field}",
                        )
                    sensitivity = record.get("sensitivityAnalysis")
                    if not sensitivity:
                        fail(f"{symbol} {key}: missing sensitivity analysis")
                    sensitivity_row = source_row(
                        epigenetic["S4"],
                        sensitivity["sourceRow"],
                        4,
                        f"{symbol} {key} sensitivity",
                    )
                    require_source_value(
                        record.get("cpg"),
                        sensitivity_row.get("CpG"),
                        f"{symbol} {key} sensitivity CpG",
                    )
                    for field, source_field in (
                        ("logHazardRatio", "logHR"),
                        ("standardError", "SE"),
                        ("zStatistic", "Z"),
                        ("hazardRatio", "HR"),
                        ("hazardRatioCiLow", "HR_CI95_Low"),
                        ("hazardRatioCiHigh", "HR_CI95_High"),
                        ("pValue", "p"),
                    ):
                        require_source_value(
                            sensitivity.get(field),
                            sensitivity_row.get(source_field),
                            f"{symbol} {key} sensitivity {field}",
                        )

        for record in evidence.get("transcriptomic", []):
            row = source_row(
                transcriptomic,
                record["sourceRow"],
                2,
                f"{symbol} transcriptomics",
            )
            for field, source_field in (
                ("sourceSymbol", "Gene.symbol"),
                ("slope", "Slope"),
                ("standardError", "SE"),
                ("pearsonCorrelation", "Pearson.corr"),
                ("pValue", "P.Value"),
                ("adjustedPValue", "P.Adjusted"),
            ):
                require_source_value(
                    record.get(field),
                    row.get(source_field),
                    f"{symbol} transcriptomics {field}",
                )

        for record in evidence.get("organAge", []):
            row = source_row(
                organage,
                record["sourceRow"],
                2,
                f"{symbol} OrganAge",
            )
            for field, source_field in (
                ("organ", "organ"),
                ("seqId", "seq_id"),
                ("targetName", "target_name"),
                ("targetFullName", "target_full_name"),
                ("sourceSymbol", "gene_symbol"),
                ("entrezGeneId", "entrez_gene_id"),
                ("hgncId", "hgnc_id"),
                ("selectedModels", "selected_models"),
                ("modelCount", "model_count"),
                ("meanNonzeroCoefficient", "mean_nonzero_coefficient"),
                ("coefficientDirection", "coefficient_direction"),
                ("modelFamily", "model_family"),
                ("sourceCommit", "source_commit"),
            ):
                require_source_value(
                    record.get(field),
                    row.get(source_field),
                    f"{symbol} OrganAge {field}",
                )
            if record.get("sourceCommit") != ORGANAGE_COMMIT:
                fail(f"{symbol}: unpinned OrganAge source")

    for protein_id, protein in entities["protein"].items():
        source = uniprot_rows.get(protein_id)
        if not source:
            fail(f"{protein_id}: missing from UniProtKB source file")
        require_source_value(
            protein.get("entryName"),
            source.get("Entry Name"),
            f"{protein_id} UniProtKB entry name",
        )
        source_function = uniprot_function(source.get("Function [CC]"))
        source_name = uniprot_recommended_name(source.get("Protein names"))
        require_source_value(
            protein.get("name"),
            source_name,
            f"{protein_id} UniProtKB recommended name",
        )
        if protein.get("descriptionSource") == "UniProtKB Function annotation":
            if not source_function:
                fail(f"{protein_id}: function description has no source function")
            require_source_value(
                protein.get("function"),
                source_function,
                f"{protein_id} UniProtKB function",
            )
        elif protein.get("descriptionSource") == "UniProtKB recommended protein name":
            if source_function:
                fail(f"{protein_id}: recommended-name fallback hides a source function")
            require_source_value(
                protein.get("description"),
                source_name,
                f"{protein_id} UniProtKB description fallback",
            )
        else:
            fail(f"{protein_id}: unsupported UniProtKB description source")
        for record in protein.get("organAgeEvidence", []):
            row = source_row(
                organage,
                record["sourceRow"],
                2,
                f"{protein_id} OrganAge",
            )
            for field, source_field in (
                ("organ", "organ"),
                ("seqId", "seq_id"),
                ("targetName", "target_name"),
                ("targetFullName", "target_full_name"),
                ("sourceSymbol", "gene_symbol"),
                ("entrezGeneId", "entrez_gene_id"),
                ("hgncId", "hgnc_id"),
                ("selectedModels", "selected_models"),
                ("modelCount", "model_count"),
                ("meanNonzeroCoefficient", "mean_nonzero_coefficient"),
                ("coefficientDirection", "coefficient_direction"),
                ("modelFamily", "model_family"),
                ("sourceCommit", "source_commit"),
            ):
                require_source_value(
                    record.get(field),
                    row.get(source_field),
                    f"{protein_id} OrganAge {field}",
                )

    for cpg_id, cpg in entities["cpg"].items():
        for item in cpg.get("sourceDescriptions", []):
            require_source_value(
                item.get("text"),
                epigenetic_titles.get(item.get("sourceSheet")),
                f"{cpg_id} source description",
            )
        for record in cpg.get("agingEvidence", []):
            row = source_row(
                epigenetic[record["sourceSheet"]],
                record["sourceRow"],
                4,
                f"{cpg_id} {record['source']}",
            )
            for field, source_field in (
                ("effect", "Beta" if record["source"] == "cAge" else "HR"),
                ("standardError", "SE"),
                ("pValue", "p"),
            ):
                require_source_value(
                    record.get(field),
                    row.get(source_field),
                    f"{cpg_id} {record['source']} {field}",
                )
            require_source_value(
                cpg_id,
                row.get("CpG"),
                f"{cpg_id} {record['source']} identifier",
            )
            if record["source"] == "bAge":
                for field, source_field in (
                    ("hazardRatioCiLow", "HR_CI95_Low"),
                    ("hazardRatioCiHigh", "HR_CI95_High"),
                ):
                    require_source_value(
                        record.get(field),
                        row.get(source_field),
                        f"{cpg_id} bAge {field}",
                    )
                sensitivity = record.get("sensitivityAnalysis")
                if not sensitivity:
                    fail(f"{cpg_id}: missing bAge sensitivity analysis")
                sensitivity_row = source_row(
                    epigenetic["S4"],
                    sensitivity["sourceRow"],
                    4,
                    f"{cpg_id} bAge sensitivity",
                )
                for field, source_field in (
                    ("logHazardRatio", "logHR"),
                    ("standardError", "SE"),
                    ("zStatistic", "Z"),
                    ("hazardRatio", "HR"),
                    ("hazardRatioCiLow", "HR_CI95_Low"),
                    ("hazardRatioCiHigh", "HR_CI95_High"),
                    ("pValue", "p"),
                ):
                    require_source_value(
                        sensitivity.get(field),
                        sensitivity_row.get(source_field),
                        f"{cpg_id} bAge sensitivity {field}",
                    )

    for metabolite_id, metabolite in entities["metabolite"].items():
        source = chebi_rows.get(metabolite_id)
        if not source:
            fail(f"{metabolite_id}: missing from ChEBI source file")
        require_source_value(
            metabolite.get("name"),
            plain_text(source.get("name")),
            f"{metabolite_id} ChEBI name",
        )
        require_source_value(
            metabolite.get("description"),
            plain_text(source.get("definition")),
            f"{metabolite_id} ChEBI definition",
        )
        for record in metabolite.get("agingEvidence", []):
            row = source_row(
                metaboage,
                record["sourceRow"],
                2,
                f"{metabolite_id} MetaboAge",
            )
            for field, source_field in (
                ("metaboliteName", "Metabolite"),
                ("method", "Method"),
                ("value", "Mean value/beta value"),
                (
                    "uncertainty",
                    "Standard deviation (+-)/standard error",
                ),
                ("unit", "Unit of measurment"),
                ("ageGroup", "(NEW) Age group"),
                ("gender", "Gender"),
                ("sample", "Tipe of sample used in study"),
                ("pmid", "Study  PMID reference"),
            ):
                expected = row.get(source_field)
                if field == "pmid":
                    pmid_match = re.search(r"\d+", normalized_text(expected))
                    expected = pmid_match.group(0) if pmid_match else None
                require_source_value(
                    record.get(field),
                    expected,
                    f"{metabolite_id} MetaboAge {field}",
                )

    for pathway_id, pathway in entities["pathway"].items():
        snapshot = reactome_snapshot.get(pathway_id)
        if snapshot:
            expected_description = (
                plain_text(snapshot.get("summary"))
                or plain_text(snapshot.get("name"))
            )
            require_source_value(
                pathway.get("description"),
                expected_description,
                f"{pathway_id} Reactome description",
            )
        elif pathway.get("descriptionSource") != "Reactome pathway name":
            fail(f"{pathway_id}: unsourced Reactome description fallback")
        for entity_type, members, source_file in (
            ("gene", pathway.get("genes", []), "NCBI2Reactome_PE_Pathway.txt"),
            (
                "protein",
                pathway.get("proteins", []),
                "UniProt2Reactome_PE_Pathway.txt",
            ),
            (
                "metabolite",
                pathway.get("metabolites", []),
                "ChEBI2Reactome_PE_Pathway.txt",
            ),
        ):
            for member in members:
                row = reactome_rows[source_file].get(member["sourceRow"])
                if not row or len(row) < 8:
                    fail(
                        f"{pathway_id} {entity_type}: invalid Reactome "
                        f"source row {member.get('sourceRow')}"
                    )
                expected_id = (
                    member["sourceIdentifier"]
                    if entity_type == "gene"
                    else member["id"]
                )
                source_id = row[0]
                if entity_type == "metabolite" and not source_id.startswith(
                    "CHEBI:"
                ):
                    source_id = f"CHEBI:{source_id}"
                require_source_value(
                    expected_id,
                    source_id,
                    f"{pathway_id} {entity_type} identifier",
                )
                require_source_value(
                    member.get("physicalEntityId"),
                    row[1],
                    f"{pathway_id} {entity_type} physical entity",
                )
                require_source_value(
                    pathway_id,
                    row[3],
                    f"{pathway_id} {entity_type} pathway",
                )
                require_source_value(
                    row[7],
                    "Homo sapiens",
                    f"{pathway_id} {entity_type} species",
                )
def load_entities(manifest: dict[str, Any]) -> dict[str, dict[str, dict[str, Any]]]:
    entities: dict[str, dict[str, dict[str, Any]]] = {}
    for entity_type, config in manifest["entities"].items():
        records: dict[str, dict[str, Any]] = {}
        for chunk in config["chunks"]:
            records.update(load_json(DATA_DIR / "chunks" / chunk))
        if len(records) != config["count"]:
            fail(f"{entity_type}: manifest count differs from chunks")
        if set(records) != set(config["idToChunk"]):
            fail(f"{entity_type}: id-to-chunk index differs from chunk records")
        entities[entity_type] = records
    return entities


def validate_gene_evidence(symbol: str, gene: dict[str, Any]) -> None:
    evidence = gene.get("evidence", {})
    genage = evidence.get("genAgeHuman")
    if genage:
        require_fields(
            genage,
            ("genAgeId", "evidenceBasis", "sourceUrl"),
            f"{symbol} GenAge",
        )
        require_url(genage["sourceUrl"], f"{symbol} GenAge")
        if genage["sourceUrl"] != genage_source_url(genage.get("sourceSymbol")):
            fail(f"{symbol}: GenAge URL does not use the source symbol")
    for row in evidence.get("longevityMap", []):
        require_fields(
            row,
            ("reportId", "association", "sourceUrl"),
            f"{symbol} LongevityMap",
        )
        require_url(row["sourceUrl"], f"{symbol} LongevityMap")
        if row["sourceUrl"] != longevity_source_url(row["reportId"]):
            fail(f"{symbol}: LongevityMap URL does not match the source ID")
        if row.get("pubmedUrl"):
            require_url(row["pubmedUrl"], f"{symbol} LongevityMap publication")
    for key in ("epigeneticAge", "epigeneticMortality"):
        for row in evidence.get(key, []):
            require_fields(
                row,
                (
                    "cpg",
                    "endpoint",
                    "model",
                    "pValue",
                    "sourceSheet",
                    "sourceRow",
                    "sourceUrl",
                    "publicationUrl",
                ),
                f"{symbol} {key}",
            )
            require_url(row["sourceUrl"], f"{symbol} {key}")
            require_url(
                row["publicationUrl"],
                f"{symbol} {key} publication",
            )
    for row in evidence.get("transcriptomic", []):
        require_fields(
            row,
            (
                "organism",
                "cohort",
                "endpoint",
                "model",
                "slope",
                "adjustedPValue",
                "sourceSymbol",
                "sourceSheet",
                "sourceRow",
                "sourceUrl",
                "publicationUrl",
            ),
            f"{symbol} transcriptomics",
        )
        if row["organism"] != "Human":
            fail(f"{symbol}: non-human transcriptomic record retained")
        if any(key.lower().startswith("sourcemouse") for key in row):
            fail(f"{symbol}: cross-species mapping field retained")
        require_url(row["sourceUrl"], f"{symbol} transcriptomics")
        require_url(
            row["publicationUrl"],
            f"{symbol} transcriptomics publication",
        )
    for row in evidence.get("msigdb", []):
        require_fields(
            row,
            (
                "sourceSet",
                "sourceIdentifier",
                "sourceSymbol",
                "direction",
                "organism",
                "sourceUrl",
            ),
            f"{symbol} MSigDB",
        )
        if row["organism"] != "Human":
            fail(f"{symbol}: non-human MSigDB record retained")
        require_url(row["sourceUrl"], f"{symbol} MSigDB")
    for row in evidence.get("organAge", []):
        require_fields(
            row,
            (
                "organism",
                "organ",
                "targetName",
                "selectedModels",
                "sourceCommit",
                "sourceRow",
                "sourceUrl",
                "publicationUrl",
            ),
            f"{symbol} OrganAge",
        )
        if row["organism"] != "Human":
            fail(f"{symbol}: non-human OrganAge record retained")
        require_url(row["sourceUrl"], f"{symbol} OrganAge")
        require_url(
            row["publicationUrl"],
            f"{symbol} OrganAge publication",
        )


def independent_pathway_support(
    pathway: dict[str, Any],
    genes: dict[str, dict[str, Any]],
    proteins: dict[str, dict[str, Any]],
    metabolites: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    gene_symbols = {
        row["symbol"]
        for row in pathway.get("genes", [])
        if row.get("symbol") in genes
    }
    support: list[dict[str, Any]] = []
    for key, label in (
        ("genomics", "Genomics"),
        ("epigenomics", "Epigenomics"),
        ("transcriptomics", "Transcriptomics"),
    ):
        members = sorted(
            symbol
            for symbol in gene_symbols
            if key
            in genes[symbol].get("coverage", {}).get(
                "retainedModalities", []
            )
        )
        if members:
            support.append(
                {
                    "key": key,
                    "label": label,
                    "memberCount": len(members),
                    "memberIds": members,
                }
            )
    protein_ids = sorted(
        {
            row["id"]
            for row in pathway.get("proteins", [])
            if row.get("id") in proteins
        },
        key=natural_key,
    )
    if protein_ids:
        support.append(
            {
                "key": "proteomics",
                "label": "Proteomics",
                "memberCount": len(protein_ids),
                "memberIds": protein_ids,
            }
        )
    metabolite_ids = sorted(
        {
            row["id"]
            for row in pathway.get("metabolites", [])
            if row.get("id") in metabolites
        },
        key=natural_key,
    )
    if metabolite_ids:
        support.append(
            {
                "key": "metabolomics",
                "label": "Metabolomics",
                "memberCount": len(metabolite_ids),
                "memberIds": metabolite_ids,
            }
        )
    return support


def validate_complete_v4_selection(
    entities: dict[str, dict[str, dict[str, Any]]],
    source_report: dict[str, Any],
) -> None:
    expected_genes, expected_cpgs, expected_audit, expected_report = (
        build_v4_gene_sources()
    )
    expected_report = json.loads(json.dumps(expected_report))
    add_evidence_urls(expected_genes)
    if set(entities["gene"]) != set(expected_genes):
        fail("published gene identifiers differ from the source-selected union")
    if set(entities["cpg"]) != set(expected_cpgs):
        fail("published CpG identifiers differ from the top-500 endpoint selections")
    for symbol, expected in expected_genes.items():
        actual = entities["gene"][symbol]
        for field in ("annotation", "coverage", "evidence"):
            if actual.get(field) != expected.get(field):
                fail(f"{symbol}: published {field} differs from source replay")
    for cpg_id, expected in expected_cpgs.items():
        if entities["cpg"][cpg_id] != expected:
            fail(f"{cpg_id}: published CpG record differs from source replay")

    for key, value in expected_report.items():
        if key == "pathways":
            continue
        if source_report.get(key) != value:
            fail(f"source-selection report differs for {key}")

    _, by_entrez = load_hgnc()
    all_pathways, _ = load_reactome(set(expected_genes), by_entrez)
    expected_proteins, _ = load_uniprot(
        set(expected_genes), expected_genes
    )
    expected_proteins = {
        accession: protein
        for accession, protein in expected_proteins.items()
        if expected_genes[protein["geneSymbol"]]
        .get("evidence", {})
        .get("organAge")
        and protein.get("description")
    }
    attach_reactome_proteins(all_pathways, expected_proteins)
    compounds, name_lookup = load_chebi()
    attach_reactome_metabolites(all_pathways, compounds)
    aging_metabolites = load_metaboage(compounds, name_lookup)
    expected_metabolites = {
        entity_id: compounds[entity_id]
        for entity_id in aging_metabolites
        if entity_id in compounds and compounds[entity_id].get("definition")
    }
    expected_pathways = {
        pathway_id: pathway
        for pathway_id, pathway in all_pathways.items()
        if len(
            independent_pathway_support(
                pathway,
                expected_genes,
                expected_proteins,
                expected_metabolites,
            )
        )
        >= 2
    }
    all_support = {
        pathway_id: independent_pathway_support(
            pathway,
            expected_genes,
            expected_proteins,
            expected_metabolites,
        )
        for pathway_id, pathway in all_pathways.items()
    }
    support_distribution: dict[str, int] = {}
    for support in all_support.values():
        if support:
            key = str(len(support))
            support_distribution[key] = support_distribution.get(key, 0) + 1
    expected_pathway_report = {
        "humanReactomePathways": len(all_pathways),
        "withAtLeastOneRetainedModality": sum(
            bool(support) for support in all_support.values()
        ),
        "priorityRule": (
            "At least two independent retained aging-evidence modalities "
            "through direct human Reactome mappings"
        ),
        "publishedPathways": len(expected_pathways),
        "supportDistribution": dict(sorted(support_distribution.items())),
        "allReactomeDirectCoverage": {
            "genes": len(
                {
                    row["symbol"]
                    for pathway in all_pathways.values()
                    for row in pathway.get("genes", [])
                    if row.get("symbol") in expected_genes
                }
            ),
            "proteins": len(
                {
                    row["id"]
                    for pathway in all_pathways.values()
                    for row in pathway.get("proteins", [])
                    if row.get("id") in expected_proteins
                }
            ),
            "metabolites": len(
                {
                    row["id"]
                    for pathway in all_pathways.values()
                    for row in pathway.get("metabolites", [])
                    if row.get("id") in expected_metabolites
                }
            ),
        },
        "publishedPriorityPathwayCoverage": {
            "genes": len(
                {
                    row["symbol"]
                    for pathway in expected_pathways.values()
                    for row in pathway.get("genes", [])
                    if row.get("symbol") in expected_genes
                }
            ),
            "proteins": len(
                {
                    row["id"]
                    for pathway in expected_pathways.values()
                    for row in pathway.get("proteins", [])
                    if row.get("id") in expected_proteins
                }
            ),
            "metabolites": len(
                {
                    row["id"]
                    for pathway in expected_pathways.values()
                    for row in pathway.get("metabolites", [])
                    if row.get("id") in expected_metabolites
                }
            ),
        },
        "pathwaysByModality": {
            key: sum(
                any(item["key"] == key for item in support)
                for pathway_id, support in all_support.items()
                if pathway_id in expected_pathways
            )
            for key in (
                "genomics",
                "epigenomics",
                "transcriptomics",
                "proteomics",
                "metabolomics",
            )
        },
    }
    if source_report.get("pathways") != expected_pathway_report:
        fail("pathway selection report differs from independent source replay")
    for entity_type, expected in (
        ("protein", expected_proteins),
        ("metabolite", expected_metabolites),
        ("pathway", expected_pathways),
    ):
        if set(entities[entity_type]) != set(expected):
            missing = sorted(set(expected) - set(entities[entity_type]))[:5]
            extra = sorted(set(entities[entity_type]) - set(expected))[:5]
            fail(
                f"{entity_type}: source replay identifier mismatch; "
                f"missing={missing}, extra={extra}"
            )

    for pathway_id, pathway in entities["pathway"].items():
        expected_support = independent_pathway_support(
            expected_pathways[pathway_id],
            expected_genes,
            expected_proteins,
            expected_metabolites,
        )
        if pathway.get("modalitySupport") != expected_support:
            fail(f"{pathway_id}: modality support differs from direct source replay")
        if pathway.get("modalityCount") != len(expected_support):
            fail(f"{pathway_id}: modality count is incorrect")

    if len(expected_audit) != EXPECTED_COUNTS["gene"]:
        fail("source replay did not produce the expected gene audit")
    mtor = entities["pathway"].get("R-HSA-165159")
    if not mtor:
        fail("MTOR signalling is absent from the objective pathway selection")
    mtor_modalities = {row["key"] for row in mtor["modalitySupport"]}
    if mtor_modalities != {
        "genomics",
        "epigenomics",
        "transcriptomics",
    }:
        fail(f"MTOR signalling support is unexpected: {mtor_modalities}")


def validate() -> dict[str, int]:
    json_files = validate_json_release()
    manifest = load_json(DATA_DIR / "manifest.json")
    collections = load_json(DATA_DIR / "collections.json")
    search_index = load_json(DATA_DIR / "search-index.json")
    quality = load_json(DATA_DIR / "quality-report.json")
    audit = load_json(DATA_DIR / "selection-audit.json")
    source_report = load_json(DATA_DIR / "source-selection-report.json")
    home_summary = load_json(DATA_DIR / "home-summary.json")
    entities = load_entities(manifest)

    if manifest.get("schemaVersion") != 12:
        fail("V4 release must use schema version 12")
    if manifest.get("pathwaySelection", {}).get(
        "minimumIndependentModalities"
    ) != 2:
        fail("pathway modality threshold is not recorded as two")

    for source in manifest.get("sourceChecksums", []):
        source_path = str(source.get("path", ""))
        if Path(source_path).is_absolute() or "/Users/" in source_path:
            fail(f"absolute local source path published: {source_path}")
        resolved_source = checksum_source_path(source_path)
        if not resolved_source.exists():
            fail(f"manifest source is missing: {source_path}")
        if file_sha256(resolved_source) != source.get("sha256"):
            fail(f"manifest source checksum differs: {source_path}")

    if set(entities) != EXPECTED_TYPES:
        fail(f"entity types are {set(entities)}, expected {EXPECTED_TYPES}")
    module_keys = {row["key"] for row in collections["modules"]}
    if module_keys != EXPECTED_MODULES:
        fail(f"module keys are {module_keys}, expected {EXPECTED_MODULES}")
    if any("reaction" in path.name.lower() for path in (DATA_DIR / "chunks").iterdir()):
        fail("reaction chunk exists in reduced release")
    actual_counts = {
        entity_type: len(records)
        for entity_type, records in entities.items()
    }
    if actual_counts != EXPECTED_COUNTS:
        fail(f"entity counts are {actual_counts}, expected {EXPECTED_COUNTS}")
    if len(audit) != EXPECTED_COUNTS["gene"]:
        fail("selection audit must contain every published gene")
    if [row["releaseRank"] for row in audit] != list(
        range(1, EXPECTED_COUNTS["gene"] + 1)
    ):
        fail("selection audit ranks are not complete")

    index_keys = {(row["type"], row["id"]) for row in search_index}
    entity_keys = {
        (entity_type, entity_id)
        for entity_type, records in entities.items()
        for entity_id in records
    }
    if index_keys != entity_keys:
        fail("search index and entity records differ")
    if len(search_index) != sum(EXPECTED_COUNTS.values()):
        fail("search index does not contain every published entity")

    if home_summary.get("entityCounts") != actual_counts:
        fail("home summary counts differ from entity chunks")

    for row in search_index:
        entity = entities[row["type"]][row["id"]]
        if row.get("chunk") != manifest["entities"][row["type"]][
            "idToChunk"
        ][row["id"]]:
            fail(f"{row['type']} {row['id']}: incorrect search-index chunk")
        if row.get("name") != (entity.get("name") or row["id"]):
            fail(f"{row['type']} {row['id']}: search-index name differs")
        if row.get("description") != entity.get("description"):
            fail(
                f"{row['type']} {row['id']}: search-index description differs"
            )
        expected_modules = (
            [layer["key"] for layer in entity.get("evidenceLayers", [])]
            if row["type"] == "gene"
            else {
                "cpg": ["epigenomics"],
                "protein": ["proteomics"],
                "metabolite": ["metabolomics"],
                "pathway": ["pathways"],
            }[row["type"]]
        )
        if row.get("modules") != expected_modules:
            fail(f"{row['type']} {row['id']}: search-index modules differ")
        if row["type"] == "gene":
            transcriptomic = entity.get("evidence", {}).get(
                "transcriptomic", []
            )
            indexed = row.get("details", {}).get("transcriptomic")
            if transcriptomic:
                if not indexed:
                    fail(
                        f"gene {row['id']}: transcriptomic search fields missing"
                    )
                source_record = transcriptomic[0]
                expected_transcriptomic = {
                    "endpoint": source_record.get("endpoint"),
                    "slope": source_record.get("slope"),
                    "standardError": source_record.get("standardError"),
                    "pearsonCorrelation": source_record.get(
                        "pearsonCorrelation"
                    ),
                    "adjustedPValue": source_record.get("adjustedPValue"),
                    "sourceUrl": source_record.get("sourceUrl"),
                    "publicationUrl": source_record.get("publicationUrl"),
                }
                if indexed != expected_transcriptomic:
                    fail(
                        f"gene {row['id']}: transcriptomic search fields differ"
                    )
            elif indexed is not None:
                fail(
                    f"gene {row['id']}: unexpected transcriptomic search fields"
                )

    for entity_type in (
        "gene",
        "cpg",
        "protein",
        "metabolite",
        "pathway",
    ):
        coverage = quality["sourceDescriptionCoverage"][entity_type]
        if coverage["withDescription"] != coverage["total"]:
            fail(f"{entity_type}: incomplete source description coverage")

    genes = entities["gene"]
    proteins = entities["protein"]
    cpgs = entities["cpg"]
    metabolites = entities["metabolite"]
    pathways = entities["pathway"]

    for symbol, gene in genes.items():
        require_fields(
            gene,
            (
                "symbol",
                "name",
                "description",
                "descriptionSource",
                "summarySource",
                "annotation",
                "evidenceLayers",
                "connections",
            ),
            symbol,
        )
        source = gene["summarySource"]
        require_fields(source, ("label", "url"), f"{symbol} description source")
        if source["label"] not in {
            "NCBI Gene summary",
            "HGNC approved gene description",
        }:
            fail(f"{symbol}: unsupported gene description source")
        require_url(source["url"], f"{symbol} description")
        annotation = gene["annotation"]
        require_fields(
            annotation,
            (
                "approvedName",
                "hgncId",
                "humanEntrezId",
                "chromosomeLocation",
                "hgncUrl",
            ),
            f"{symbol} annotation",
        )
        require_url(annotation["hgncUrl"], f"{symbol} HGNC")
        validate_gene_evidence(symbol, gene)
        connections = gene["connections"]
        if gene.get("evidence", {}).get("organAge") and not connections.get(
            "proteins"
        ):
            fail(f"{symbol}: OrganAge evidence lacks a retained protein entity")
        for protein_id in connections.get("proteins", []):
            if protein_id not in proteins:
                fail(f"{symbol}: unresolved protein {protein_id}")
            if proteins[protein_id].get("geneSymbol") != symbol:
                fail(f"{symbol}: protein {protein_id} maps to another gene")
        for cpg_id in connections.get("cpgs", []):
            if cpg_id not in cpgs:
                fail(f"{symbol}: unresolved CpG {cpg_id}")
            mapped = {row["symbol"] for row in cpgs[cpg_id]["geneMappings"]}
            if symbol not in mapped:
                fail(f"{symbol}: CpG {cpg_id} lacks reciprocal mapping")
        for pathway in connections.get("pathways", []):
            pathway_id = pathway["id"]
            if pathway_id not in pathways:
                fail(f"{symbol}: unresolved pathway {pathway_id}")
            require_fields(
                pathway,
                (
                    "physicalEntityId",
                    "mappingScope",
                    "sourceFile",
                    "sourceRow",
                    "sourceUrl",
                    "pathwayUrl",
                    "browserUrl",
                ),
                f"{symbol} pathway {pathway_id}",
            )
            require_reactome_entity_url(
                pathway["sourceUrl"],
                pathway_id,
                pathway["physicalEntityId"],
                f"{symbol} pathway entity",
            )
            require_reactome_entity_url(
                pathway["browserUrl"],
                pathway_id,
                pathway["physicalEntityId"],
                f"{symbol} pathway browser",
            )
            require_reactome_pathway_url(
                pathway["pathwayUrl"],
                pathway_id,
                f"{symbol} pathway page",
            )
            members = {row["symbol"] for row in pathways[pathway_id]["genes"]}
            if symbol not in members:
                fail(f"{symbol}: pathway {pathway_id} lacks reciprocal gene")

    for cpg_id, cpg in cpgs.items():
        require_fields(
            cpg,
            (
                "name",
                "description",
                "descriptionSource",
                "sourceDescriptions",
                "agingEvidence",
                "url",
            ),
            cpg_id,
        )
        require_url(cpg["url"], cpg_id)
        for item in cpg["sourceDescriptions"]:
            require_fields(
                item,
                (
                    "source",
                    "sourceSheet",
                    "text",
                    "sourceUrl",
                    "publicationUrl",
                ),
                f"{cpg_id} source description",
            )
            require_url(
                item["sourceUrl"],
                f"{cpg_id} source description table",
            )
            require_url(
                item["publicationUrl"],
                f"{cpg_id} source description publication",
            )
        for mapping in cpg["geneMappings"]:
            if mapping["symbol"] not in genes:
                fail(f"{cpg_id}: unresolved gene {mapping['symbol']}")
            require_url(mapping["sourceUrl"], f"{cpg_id} gene mapping")
        for row in cpg["agingEvidence"]:
            require_fields(
                row,
                (
                    "source",
                    "endpoint",
                    "model",
                    "effectType",
                    "effect",
                    "pValue",
                    "sourceSheet",
                    "sourceRow",
                    "sourceUrl",
                    "publicationUrl",
                ),
                f"{cpg_id} evidence",
            )
            require_url(row["sourceUrl"], f"{cpg_id} evidence")
            require_url(
                row["publicationUrl"],
                f"{cpg_id} evidence publication",
            )

    for protein_id, protein in proteins.items():
        require_fields(
            protein,
            (
                "name",
                "geneSymbol",
                "description",
                "descriptionSource",
                "url",
                "organAgeEvidence",
            ),
            protein_id,
        )
        require_url(protein["url"], protein_id)
        if protein["descriptionSource"] not in {
            "UniProtKB Function annotation",
            "UniProtKB recommended protein name",
        }:
            fail(f"{protein_id}: unsupported UniProtKB description source")
        if (
            protein["descriptionSource"] == "UniProtKB Function annotation"
            and not protein.get("function")
        ):
            fail(f"{protein_id}: function annotation is empty")
        if protein["geneSymbol"] not in genes:
            fail(f"{protein_id}: unresolved encoding gene")
        for pathway in protein.get("pathways", []):
            if pathway["id"] not in pathways:
                fail(f"{protein_id}: unresolved pathway {pathway['id']}")
            require_fields(
                pathway,
                ("sourceUrl", "pathwayUrl", "browserUrl"),
                f"{protein_id} pathway {pathway['id']}",
            )
            member = next(
                row
                for row in pathways[pathway["id"]]["proteins"]
                if row["id"] == protein_id
            )
            require_reactome_entity_url(
                pathway["sourceUrl"],
                pathway["id"],
                member["physicalEntityId"],
                f"{protein_id} pathway entity",
            )
            require_reactome_pathway_url(
                pathway["pathwayUrl"],
                pathway["id"],
                f"{protein_id} pathway page",
            )
            pathway_proteins = {
                row["id"] for row in pathways[pathway["id"]]["proteins"]
            }
            if protein_id not in pathway_proteins:
                fail(f"{protein_id}: pathway lacks reciprocal protein")
        for row in protein.get("organAgeEvidence", []):
            require_url(row["sourceUrl"], f"{protein_id} OrganAge")
            require_url(
                row.get("publicationUrl"),
                f"{protein_id} OrganAge publication",
            )

    for metabolite_id, metabolite in metabolites.items():
        require_fields(
            metabolite,
            (
                "name",
                "description",
                "descriptionSource",
                "url",
                "agingEvidence",
            ),
            metabolite_id,
        )
        require_url(metabolite["url"], metabolite_id)
        if metabolite["descriptionSource"] != "ChEBI definition":
            fail(f"{metabolite_id}: metabolite lacks a ChEBI definition")
        for pathway in metabolite.get("pathways", []):
            if pathway["id"] not in pathways:
                fail(f"{metabolite_id}: unresolved pathway {pathway['id']}")
            require_fields(
                pathway,
                ("sourceUrl", "pathwayUrl", "browserUrl"),
                f"{metabolite_id} pathway {pathway['id']}",
            )
            member = next(
                row
                for row in pathways[pathway["id"]]["metabolites"]
                if row["id"] == metabolite_id
            )
            require_reactome_entity_url(
                pathway["sourceUrl"],
                pathway["id"],
                member["physicalEntityId"],
                f"{metabolite_id} pathway entity",
            )
            require_reactome_pathway_url(
                pathway["pathwayUrl"],
                pathway["id"],
                f"{metabolite_id} pathway page",
            )
            pathway_metabolites = {
                row["id"] for row in pathways[pathway["id"]]["metabolites"]
            }
            if metabolite_id not in pathway_metabolites:
                fail(f"{metabolite_id}: pathway lacks reciprocal metabolite")
        for row in metabolite.get("agingEvidence", []):
            require_fields(
                row,
                (
                    "source",
                    "metaboliteName",
                    "sourceFile",
                    "sourceSheet",
                    "sourceRow",
                    "sourceUrl",
                ),
                f"{metabolite_id} MetaboAge",
            )
            require_url(row["sourceUrl"], f"{metabolite_id} MetaboAge")
            if row.get("pmid"):
                require_url(
                    row.get("publicationUrl"),
                    f"{metabolite_id} MetaboAge publication",
                )

    for pathway_id, pathway in pathways.items():
        require_fields(
            pathway,
            (
                "name",
                "description",
                "descriptionSource",
                "source",
                "species",
                "url",
                "recordUrl",
                "modalitySupport",
                "modalityCount",
            ),
            pathway_id,
        )
        if pathway["source"] != "Reactome" or pathway["species"] != "Homo sapiens":
            fail(f"{pathway_id}: invalid pathway source or species")
        if pathway["descriptionSource"] not in {
            "Reactome summation",
            "Reactome pathway name",
        }:
            fail(f"{pathway_id}: invalid description source")
        require_reactome_pathway_url(pathway["url"], pathway_id, pathway_id)
        require_reactome_pathway_url(
            pathway["recordUrl"],
            pathway_id,
            f"{pathway_id} record",
        )
        for member in pathway["genes"]:
            if member["symbol"] not in genes:
                fail(f"{pathway_id}: unresolved gene {member['symbol']}")
            if member.get("mappingScope") != "Direct Reactome physical-entity mapping":
                fail(f"{pathway_id}: indirect gene mapping retained")
            require_reactome_entity_url(
                member["sourceUrl"],
                pathway_id,
                member["physicalEntityId"],
                f"{pathway_id} gene",
            )
        for member in pathway.get("proteins", []):
            if member["id"] not in proteins:
                fail(f"{pathway_id}: unresolved protein {member['id']}")
            require_reactome_entity_url(
                member["sourceUrl"],
                pathway_id,
                member["physicalEntityId"],
                f"{pathway_id} protein",
            )
        for member in pathway.get("metabolites", []):
            if member["id"] not in metabolites:
                fail(f"{pathway_id}: unresolved metabolite {member['id']}")
            require_reactome_entity_url(
                member["sourceUrl"],
                pathway_id,
                member["physicalEntityId"],
                f"{pathway_id} metabolite",
            )

    for record in walk(entities):
        if "reaction" in {key.lower() for key in record}:
            fail("reaction field retained in published entity")
        for value in record.values():
            if (
                isinstance(value, str)
                and "reactome.org/ContentService/" in value
            ):
                fail(f"raw Reactome API URL retained in published entity: {value}")
            if isinstance(value, str) and any(
                phrase.lower() in value.lower()
                for phrase in FORBIDDEN_GENERATED_PHRASES
            ):
                fail(f"generated placeholder phrase retained: {value[:100]}")

    validate_complete_v4_selection(entities, source_report)
    validate_source_replay(entities)

    return {
        "genes": len(genes),
        "cpgs": len(cpgs),
        "proteins": len(proteins),
        "metabolites": len(metabolites),
        "pathways": len(pathways),
        "searchRecords": len(search_index),
        "jsonFiles": json_files,
        "sourceChecksums": len(manifest.get("sourceChecksums", [])),
    }


if __name__ == "__main__":
    print(json.dumps(validate(), indent=2))
