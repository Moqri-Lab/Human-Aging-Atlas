#!/usr/bin/env python3
"""Build the V4 human gene and CpG source records from retained evidence."""

from __future__ import annotations

import csv
import json
import math
import os
import re
import urllib.parse
from collections import Counter, defaultdict
from pathlib import Path
from typing import Any

import pandas as pd


PROJECT_DIR = Path(__file__).resolve().parent.parent
WORKSPACE = PROJECT_DIR.parent
DOWNLOADS = Path(
    os.environ.get(
        "HAA_SOURCE_ROOT",
        WORKSPACE / "outputs" / "atlas_dataset_downloads" / "files",
    )
).expanduser().resolve()
LEGACY_ATLAS = Path(
    os.environ.get("HAA_LEGACY_ATLAS_ROOT", WORKSPACE / "aging-evidence-atlas")
).expanduser().resolve()
SNAPSHOT_DIR = PROJECT_DIR / "source_snapshots"
CURATION_WORKBOOK = (
    SNAPSHOT_DIR / "Human Aging and Longevity Atlas Datasets_Extended Version.xlsx"
)
EPIGENETIC_PATH = DOWNLOADS / "03_cAge" / "13073_2023_1161_MOESM4_ESM.xlsx"
TRANSCRIPTOMIC_PATH = DOWNLOADS / "05_tAge" / "41586_2026_10542_MOESM4_ESM.xlsx"
GENAGE_PATH = DOWNLOADS / "01_GenAge" / "human_genes" / "genage_human.csv"
LONGEVITY_PATH = DOWNLOADS / "02_LongevityMap" / "longevity_genes" / "longevity.csv"
ORGANAGE_PATH = Path(
    os.environ.get(
        "HAA_ORGANAGE_FEATURES",
        LEGACY_ATLAS / "build" / "derived" / "organage_features.csv",
    )
).expanduser().resolve()
HGNC_PATH = DOWNLOADS / "26_HGNC" / "hgnc_complete_set.txt"
MGI_PATH = DOWNLOADS / "29_MGI_homology" / "HOM_MouseHumanSequence.rpt"

EPIGENETIC_DATA_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1186%2Fs13073-023-01161-y/MediaObjects/"
    "13073_2023_1161_MOESM4_ESM.xlsx"
)
EPIGENETIC_PUBLICATION_URL = "https://doi.org/10.1186/s13073-023-01161-y"
TRANSCRIPTOMIC_DATA_URL = (
    "https://media.springernature.com/original/springer-static/esm/"
    "art%3A10.1038%2Fs41586-026-10542-3/MediaObjects/"
    "41586_2026_10542_MOESM4_ESM.xlsx"
)
TRANSCRIPTOMIC_PUBLICATION_URL = "https://doi.org/10.1038/s41586-026-10542-3"
ORGANAGE_COMMIT = "59303fd0dccc191be1ff34bf0bbf5efd8b90387a"
ORGANAGE_MODEL_ROOT_URL = (
    "https://github.com/hamiltonoh/organage/tree/"
    f"{ORGANAGE_COMMIT}/src/organage/data/ml_models/KADRC/"
    "Zprot_stableassayps_perf95"
)
ORGANAGE_PUBLICATION_URL = "https://doi.org/10.1038/s41586-023-06802-1"
MGI_URL = "https://www.informatics.jax.org/downloads/reports/HOM_MouseHumanSequence.rpt"
MSIGDB_URLS = {
    "DEMAGALHAES_AGING_UP": (
        "https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/"
        "DEMAGALHAES_AGING_UP.html?ex=1"
    ),
    "DEMAGALHAES_AGING_DN": (
        "https://www.gsea-msigdb.org/gsea/msigdb/human/geneset/"
        "DEMAGALHAES_AGING_DN.html?ex=1"
    ),
}

CPG_LIMIT_PER_ENDPOINT = 500
TAGE_MAPPED_GENE_LIMIT = 500


def clean(value: Any) -> Any:
    if value is None:
        return None
    if hasattr(value, "item") and not isinstance(value, str):
        try:
            value = value.item()
        except (ValueError, AttributeError):
            pass
    if isinstance(value, str):
        value = value.strip()
        return value or None
    if isinstance(value, bool):
        return value
    if isinstance(value, int):
        return int(value)
    if isinstance(value, float):
        if math.isnan(value) or math.isinf(value):
            return None
        return int(value) if value.is_integer() else float(value)
    try:
        if pd.isna(value):
            return None
    except (TypeError, ValueError):
        pass
    return value


def number(value: Any) -> float | None:
    value = clean(value)
    if isinstance(value, (int, float)):
        return float(value)
    if not isinstance(value, str):
        return None
    match = re.fullmatch(r"<\s*([0-9.]+(?:e[+-]?\d+)?)", value, re.I)
    if match:
        return float(match.group(1))
    try:
        return float(value)
    except ValueError:
        return None


def probability(value: Any) -> dict[str, Any]:
    raw = clean(value)
    parsed = number(raw)
    qualifier = "exact"
    if isinstance(raw, str) and raw.startswith("<"):
        qualifier = "upper_bound"
    elif parsed == 0:
        qualifier = "reported_zero"
    return {"value": parsed, "display": str(raw), "qualifier": qualifier}


def split_pipe(value: Any) -> list[str]:
    text = clean(value)
    if not isinstance(text, str):
        return []
    return [part.strip() for part in text.split("|") if part.strip()]


def gene_tokens(value: Any) -> list[str]:
    text = clean(value)
    if not isinstance(text, str):
        return []
    output: list[str] = []
    for token in re.split(r"[;,]", text):
        token = token.strip().strip("\"'")
        if token and token not in output:
            output.append(token)
    return output


def load_hgnc() -> tuple[
    dict[str, dict[str, str]], dict[str, str], dict[str, str]
]:
    frame = pd.read_csv(HGNC_PATH, sep="\t", dtype=str, low_memory=False).fillna("")
    frame = frame[frame["status"].eq("Approved")]
    approved: dict[str, dict[str, str]] = {}
    aliases: dict[str, str] = {}
    by_entrez: dict[str, str] = {}
    for row in frame.to_dict(orient="records"):
        symbol = row["symbol"].upper()
        approved[symbol] = row
        aliases[symbol] = symbol
        if row.get("entrez_id"):
            by_entrez[row["entrez_id"]] = symbol
        for field in ("alias_symbol", "prev_symbol"):
            for alias in split_pipe(row.get(field)):
                aliases.setdefault(alias.upper(), symbol)
    return approved, aliases, by_entrez


def resolve_symbol(
    value: Any,
    approved: dict[str, dict[str, str]],
    aliases: dict[str, str],
) -> tuple[str | None, str | None]:
    text = clean(value)
    if not isinstance(text, str):
        return None, None
    key = text.upper()
    if key in approved:
        return key, "approved_symbol"
    if key in aliases:
        return aliases[key], "HGNC_alias_or_previous_symbol"
    return None, None


def annotation_for(symbol: str, row: dict[str, str]) -> dict[str, Any]:
    location = clean(row.get("location"))
    chromosome_match = re.match(r"^(\d+|X|Y|MT)", str(location or ""))
    hgnc_id = clean(row.get("hgnc_id"))
    encoded_id = urllib.parse.quote(str(hgnc_id or ""))
    entrez_id = clean(row.get("entrez_id"))
    return {
        "approvedName": clean(row.get("name")),
        "hgncId": hgnc_id,
        "chromosomeLocation": location,
        "chromosome": chromosome_match.group(1) if chromosome_match else None,
        "locusGroup": clean(row.get("locus_group")),
        "locusType": clean(row.get("locus_type")),
        "humanEntrezId": entrez_id,
        "ensemblGeneId": clean(row.get("ensembl_gene_id")),
        "uniprotIds": split_pipe(row.get("uniprot_ids")),
        "aliases": split_pipe(row.get("alias_symbol")),
        "previousSymbols": split_pipe(row.get("prev_symbol")),
        "hgncUrl": (
            "https://www.genenames.org/data/gene-symbol-report/#!/hgnc_id/"
            f"{encoded_id}"
        ),
        "ncbiUrl": (
            f"https://www.ncbi.nlm.nih.gov/gene/{entrez_id}"
            if entrez_id
            else None
        ),
    }


def load_one_to_one_orthology() -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    frame = pd.read_csv(MGI_PATH, sep="\t", dtype=str)
    candidates: list[dict[str, Any]] = []
    excluded = 0
    for class_key, group in frame.groupby("DB Class Key", sort=False):
        human = group[group["NCBI Taxon ID"].eq("9606")]
        mouse = group[group["NCBI Taxon ID"].eq("10090")]
        if len(human) != 1 or len(mouse) != 1:
            excluded += 1
            continue
        h, m = human.iloc[0], mouse.iloc[0]
        if not clean(h.get("Symbol")) or not clean(m.get("EntrezGene ID")):
            continue
        candidates.append(
            {
                "homologyClassId": str(class_key),
                "humanSymbol": clean(h.get("Symbol")),
                "humanEntrezId": clean(h.get("EntrezGene ID")),
                "mouseSymbol": clean(m.get("Symbol")),
                "mouseEntrezId": clean(m.get("EntrezGene ID")),
            }
        )
    human_counts = Counter(row["humanSymbol"].upper() for row in candidates)
    mouse_counts = Counter(str(row["mouseEntrezId"]) for row in candidates)
    unique = [
        row
        for row in candidates
        if human_counts[row["humanSymbol"].upper()] == 1
        and mouse_counts[str(row["mouseEntrezId"])] == 1
    ]
    return {str(row["mouseEntrezId"]): row for row in unique}, {
        "sourceRows": len(frame),
        "oneToOnePairs": len(unique),
        "excludedNonOneToOneClasses": excluded,
        "excludedAmbiguousPairs": len(candidates) - len(unique),
        "sourceUrl": MGI_URL,
    }


def selected_curation_symbols(
    sheet: str,
    approved: dict[str, dict[str, str]],
    aliases: dict[str, str],
) -> tuple[set[str], dict[str, Any]]:
    frame = pd.read_excel(CURATION_WORKBOOK, sheet_name=sheet)
    if sheet == "GenAge":
        # Every row here is already a GenAge-curated human aging gene; the
        # Include column just reflects whether a reference count had been
        # filled in yet, and 21 genes added in GenAge's 2024 update never
        # got that count backfilled. Keep all of them, but still refuse to
        # silently keep a row that carries no evidence at all, so a future
        # row that is genuinely unsupported gets caught instead of slipping
        # through the same way these 21 did.
        no_evidence = frame[frame["Pubmed"].isna() & frame["why"].isna()]
        if len(no_evidence):
            raise RuntimeError(
                "GenAge rows with no Pubmed ID and no reason recorded: "
                + ", ".join(no_evidence["Gene"].astype(str))
            )
        retained = pd.Series(True, index=frame.index)
    else:
        retained = pd.to_numeric(frame["Include"], errors="coerce").eq(1)
    symbols: set[str] = set()
    unresolved: list[str] = []
    for value in frame.loc[retained, "Gene"]:
        symbol, _ = resolve_symbol(value, approved, aliases)
        if symbol:
            symbols.add(symbol)
        elif clean(value):
            unresolved.append(str(clean(value)))
    return symbols, {
        "sourceRows": len(frame),
        "retainedRows": int(retained.sum()),
        "mappedGenes": len(symbols),
        "unresolvedSymbols": sorted(set(unresolved)),
    }


def genage_source_url(source_symbol: str) -> str:
    if not source_symbol:
        raise ValueError("GenAge source symbol is missing")
    return "https://genomics.senescence.info/genes/entry.php?hgnc=" + urllib.parse.quote(str(source_symbol), safe="")


def longevity_source_url(report_id: Any) -> str:
    identifier = str(report_id or "").strip()
    if re.fullmatch(r"[0-9]+", identifier):
        identifier = "G" + identifier
    elif not re.fullmatch(r"G[0-9]+", identifier):
        raise ValueError(f"Unexpected LongevityMap report ID: {report_id!r}")
    return "https://genomics.senescence.info/longevity/entry.php?id=" + identifier


def load_genage(
    selected: set[str],
    approved: dict[str, dict[str, str]],
    aliases: dict[str, str],
) -> tuple[dict[str, dict[str, Any]], dict[str, Any]]:
    frame = pd.read_csv(GENAGE_PATH)
    records: dict[str, dict[str, Any]] = {}
    for source_index, row in frame.iterrows():
        symbol, method = resolve_symbol(row.get("symbol"), approved, aliases)
        if not symbol or symbol not in selected:
            continue
        records[symbol] = {
            "recordId": f"genage:human:{source_index + 2}",
            "sourceKey": "genAge",
            "sourceFile": GENAGE_PATH.name,
            "sourceRow": int(source_index + 2),
            "organism": "Human",
            "genAgeId": clean(row.get("GenAge ID")),
            "sourceSymbol": clean(row.get("symbol")),
            "symbolMapping": method,
            "geneName": clean(row.get("name")),
            "entrezGeneId": clean(row.get("entrez gene id")),
            "uniprotEntry": clean(row.get("uniprot")),
            "evidenceBasis": [
                item.strip()
                for item in str(row.get("why", "")).split(",")
                if item.strip()
            ],
            "sourceUrl": genage_source_url(clean(row.get("symbol"))),
        }
    return records, {"sourceRows": len(frame), "retainedGenes": len(records)}


def load_longevity(
    selected: set[str],
    approved: dict[str, dict[str, str]],
    aliases: dict[str, str],
) -> tuple[dict[str, list[dict[str, Any]]], dict[str, Any]]:
    raw = pd.read_csv(LONGEVITY_PATH)
    curated = pd.read_excel(CURATION_WORKBOOK, sheet_name="LongevityMap")
    if len(raw) != len(curated):
        raise RuntimeError("LongevityMap source and curation row counts differ")
    retained = pd.to_numeric(curated["Include"], errors="coerce").eq(1)
    records: dict[str, list[dict[str, Any]]] = defaultdict(list)
    mismatch_rows: list[int] = []
    unresolved_rows: list[int] = []
    for source_index in raw.index[retained]:
        row = raw.loc[source_index]
        if str(clean(row.get("Gene(s)"))) != str(clean(curated.loc[source_index].get("Gene"))):
            mismatch_rows.append(int(source_index + 2))
            continue
        symbol, method = resolve_symbol(row.get("Gene(s)"), approved, aliases)
        if not symbol:
            unresolved_rows.append(int(source_index + 2))
            continue
        if symbol not in selected:
            continue
        report_id = clean(row.get("id"))
        pubmed = clean(row.get("PubMed"))
        records[symbol].append(
            {
                "recordId": f"longevity:{report_id or source_index + 1}",
                "sourceKey": "longevityMap",
                "sourceFile": LONGEVITY_PATH.name,
                "sourceRow": int(source_index + 2),
                "reportId": report_id,
                "sourceSymbol": clean(row.get("Gene(s)")),
                "symbolMapping": method,
                "association": clean(row.get("Association")),
                "population": clean(row.get("Population")),
                "variants": clean(row.get("Variant(s)")),
                "pubmedId": pubmed,
                "pubmedUrl": (
                    f"https://pubmed.ncbi.nlm.nih.gov/{pubmed}/" if pubmed else None
                ),
                "sourceUrl": longevity_source_url(report_id),
            }
        )
    for rows in records.values():
        rows.sort(key=lambda item: (str(item.get("pubmedId") or ""), item["sourceRow"]))
    return dict(records), {
        "sourceRows": len(raw),
        "curationRetainedRows": int(retained.sum()),
        "retainedRecords": sum(len(rows) for rows in records.values()),
        "retainedGenes": len(records),
        "rowMismatches": mismatch_rows,
        "unresolvedRows": unresolved_rows,
    }


def load_selected_cpgs(
    approved: dict[str, dict[str, str]],
    aliases: dict[str, str],
) -> tuple[
    dict[str, dict[str, Any]],
    dict[str, list[dict[str, Any]]],
    dict[str, list[dict[str, Any]]],
    dict[str, Any],
]:
    specifications = {
        "cAge": ("S1", "Chronological age", "Beta coefficient"),
        "bAge": ("S3", "All-cause mortality", "Hazard ratio"),
    }
    frames = {
        source: pd.read_excel(EPIGENETIC_PATH, sheet_name=sheet, header=2)
        for source, (sheet, _, _) in specifications.items()
    }
    source_titles = {
        source: str(
            clean(
                pd.read_excel(
                    EPIGENETIC_PATH,
                    sheet_name=sheet,
                    header=None,
                    nrows=1,
                ).iat[0, 0]
            )
            or ""
        )
        for source, (sheet, _, _) in specifications.items()
    }
    sensitivity_frame = pd.read_excel(EPIGENETIC_PATH, sheet_name="S4", header=2)
    sensitivity_by_cpg = {
        str(clean(row.get("CpG"))): (int(index + 4), row.to_dict())
        for index, row in sensitivity_frame.iterrows()
        if clean(row.get("CpG"))
    }
    cpgs: dict[str, dict[str, Any]] = {}
    age_by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    mortality_by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    endpoint_reports: dict[str, Any] = {}

    for source, (sheet, endpoint, effect_type) in specifications.items():
        frame = frames[source].copy()
        frame["_numeric_p"] = frame["p"].map(number)
        selected = frame.sort_values("_numeric_p", kind="stable").head(
            CPG_LIMIT_PER_ENDPOINT
        )
        mapped_symbols: set[str] = set()
        unannotated = 0
        for source_index, row in selected.iterrows():
            cpg_id = str(clean(row.get("CpG")))
            resolved: dict[str, list[dict[str, str]]] = defaultdict(list)
            for source_symbol in gene_tokens(row.get("Gene")):
                symbol, method = resolve_symbol(source_symbol, approved, aliases)
                if symbol:
                    resolved[symbol].append(
                        {"sourceSymbol": source_symbol, "mapping": method}
                    )
            if not resolved:
                unannotated += 1
            mapped_symbols.update(resolved)
            cpg = cpgs.setdefault(
                cpg_id,
                {
                    "id": cpg_id,
                    "entityType": "cpg",
                    "name": cpg_id,
                    "chromosome": clean(row.get("Chrom")),
                    "position": clean(row.get("Position")),
                    "genomeBuild": "GRCh38",
                    "geneMappings": [],
                    "agingEvidence": [],
                    "sourceDescriptions": [],
                    "provenance": [],
                    "url": EPIGENETIC_DATA_URL,
                },
            )
            source_text = source_titles[source]
            if not any(item["source"] == source for item in cpg["sourceDescriptions"]):
                cpg["sourceDescriptions"].append(
                    {
                        "source": source,
                        "sourceSheet": sheet,
                        "text": source_text,
                        "sourceUrl": EPIGENETIC_DATA_URL,
                        "publicationUrl": EPIGENETIC_PUBLICATION_URL,
                    }
                )
                cpg["provenance"].append(
                    {
                        "source": source,
                        "relationship": endpoint,
                        "sourceUrl": EPIGENETIC_DATA_URL,
                    }
                )
            for symbol, mappings in resolved.items():
                if not any(item["symbol"] == symbol for item in cpg["geneMappings"]):
                    cpg["geneMappings"].append(
                        {
                            "symbol": symbol,
                            "mapping": "Source gene annotation",
                            "sourceAnnotations": mappings,
                            "sourceUrl": EPIGENETIC_DATA_URL,
                        }
                    )
            record: dict[str, Any] = {
                "recordId": f"epigenetic:{source}:{source_index + 4}:{cpg_id}",
                "sourceKey": "epigenetic",
                "source": source,
                "sourceSheet": sheet,
                "sourceRow": int(source_index + 4),
                "organism": "Human",
                "endpoint": endpoint,
                "model": "Primary EWAS",
                "cpg": cpg_id,
                "cpgChromosome": clean(row.get("Chrom")),
                "cpgPosition": clean(row.get("Position")),
                "geneAnnotations": [item for rows in resolved.values() for item in rows],
                "effectType": effect_type,
                "standardError": clean(row.get("SE")),
                "pValue": probability(row.get("p")),
                "sourceUrl": EPIGENETIC_DATA_URL,
                "publicationUrl": EPIGENETIC_PUBLICATION_URL,
            }
            if source == "cAge":
                record["beta"] = clean(row.get("Beta"))
                record["effect"] = clean(row.get("Beta"))
            else:
                record.update(
                    {
                        "logHazardRatio": clean(row.get("logHR")),
                        "standardError": clean(row.get("SE")),
                        "zStatistic": clean(row.get("Z")),
                        "hazardRatio": clean(row.get("HR")),
                        "hazardRatioCiLow": clean(row.get("HR_CI95_Low")),
                        "hazardRatioCiHigh": clean(row.get("HR_CI95_High")),
                        "effect": clean(row.get("HR")),
                    }
                )
                sensitivity = sensitivity_by_cpg.get(cpg_id)
                if sensitivity:
                    sensitivity_row, values = sensitivity
                    record["sensitivityAnalysis"] = {
                        "sourceSheet": "S4",
                        "sourceRow": sensitivity_row,
                        "model": "Relatedness-adjusted sensitivity model",
                        "logHazardRatio": clean(values.get("logHR")),
                        "standardError": clean(values.get("SE")),
                        "zStatistic": clean(values.get("Z")),
                        "hazardRatio": clean(values.get("HR")),
                        "hazardRatioCiLow": clean(values.get("HR_CI95_Low")),
                        "hazardRatioCiHigh": clean(values.get("HR_CI95_High")),
                        "pValue": probability(values.get("p")),
                    }
            cpg["agingEvidence"].append(record)
            for symbol in resolved:
                per_gene = dict(record)
                per_gene["recordId"] = f"{record['recordId']}:{symbol}"
                per_gene["geneAnnotations"] = resolved[symbol]
                target = age_by_gene if source == "cAge" else mortality_by_gene
                target[symbol].append(per_gene)

        endpoint_reports[source] = {
            "sourceRows": len(frame),
            "selectedRows": len(selected),
            "uniqueCpGs": int(selected["CpG"].nunique()),
            "mappedGenes": len(mapped_symbols),
            "rowsWithoutApprovedGeneAnnotation": unannotated,
            "lastSelectedSourceRow": int(selected.index[-1] + 4),
            "lastSelectedPValue": probability(selected.iloc[-1]["p"]),
        }

    for cpg in cpgs.values():
        cpg["geneMappings"].sort(key=lambda item: item["symbol"])
        cpg["agingEvidence"].sort(key=lambda item: (item["source"], item["sourceRow"]))
        cpg["sourceDescriptions"].sort(key=lambda item: item["source"])
        cpg["provenance"].sort(key=lambda item: item["source"])
        cpg["description"] = " ".join(
            item["text"] for item in cpg["sourceDescriptions"]
        )
        cpg["descriptionSource"] = " and ".join(
            f"{item['sourceSheet']} source table title"
            for item in cpg["sourceDescriptions"]
        )
    all_mapped = set(age_by_gene) | set(mortality_by_gene)
    return cpgs, dict(age_by_gene), dict(mortality_by_gene), {
        "selectionRule": "Top 500 rows per endpoint by source-reported P value; stable source order resolves ties.",
        "endpoints": endpoint_reports,
        "selectedEndpointRows": CPG_LIMIT_PER_ENDPOINT * 2,
        "uniqueCpGs": len(cpgs),
        "uniqueMappedGenes": len(all_mapped),
    }


def load_tage(
    approved: dict[str, dict[str, str]],
    aliases: dict[str, str],
    mouse_to_human: dict[str, dict[str, Any]],
) -> tuple[dict[str, list[dict[str, Any]]], dict[str, Any]]:
    sheet = "(R) Human aging multi-tissue"
    frame = pd.read_excel(TRANSCRIPTOMIC_PATH, sheet_name=sheet)
    frame = frame.assign(
        _adjusted_p=pd.to_numeric(frame["P.Adjusted"], errors="coerce")
    ).sort_values("_adjusted_p", kind="stable")
    records: dict[str, list[dict[str, Any]]] = defaultdict(list)
    unresolved: list[dict[str, Any]] = []
    selected_rows: list[int] = []
    for source_index, row in frame.iterrows():
        mouse_entrez = clean(row.get("Entrez.ID"))
        ortholog = mouse_to_human.get(str(mouse_entrez)) if mouse_entrez else None
        symbol = None
        if ortholog:
            symbol, _ = resolve_symbol(ortholog["humanSymbol"], approved, aliases)
        if not symbol:
            unresolved.append(
                {
                    "sourceRow": int(source_index + 2),
                    "sourceSymbol": clean(row.get("Gene.symbol")),
                    "sourceEntrezId": mouse_entrez,
                }
            )
            continue
        if symbol in records:
            continue
        slope = clean(row.get("Slope"))
        record = {
            "recordId": f"transcriptomic:R:{source_index + 2}",
            "sourceKey": "transcriptomic",
            "sourceSheet": sheet,
            "sourceRow": int(source_index + 2),
            "sourceRank": len(selected_rows) + len(unresolved) + 1,
            "organism": "Human",
            "cohort": "Multi-tissue",
            "endpoint": "Chronological age",
            "model": "Unadjusted",
            "sourceMouseSymbol": clean(row.get("Gene.symbol")),
            "sourceMouseEntrezId": mouse_entrez,
            "humanSymbol": symbol,
            "orthologyClassId": ortholog["homologyClassId"],
            "slope": slope,
            "direction": (
                "Positive" if slope and slope > 0 else "Negative" if slope and slope < 0 else "Zero"
            ),
            "standardError": clean(row.get("SE")),
            "pearsonCorrelation": clean(row.get("Pearson.corr")),
            "pValue": probability(row.get("P.Value")),
            "adjustedPValue": probability(row.get("P.Adjusted")),
            "sourceUrl": TRANSCRIPTOMIC_DATA_URL,
            "publicationUrl": TRANSCRIPTOMIC_PUBLICATION_URL,
        }
        records[symbol].append(record)
        selected_rows.append(int(source_index + 2))
        if len(records) == TAGE_MAPPED_GENE_LIMIT:
            break
    if len(records) != TAGE_MAPPED_GENE_LIMIT:
        raise RuntimeError("Could not obtain 500 mapped tAge genes")
    last_symbol = next(reversed(records))
    last_record = records[last_symbol][0]
    return dict(records), {
        "sourceRows": len(frame),
        "selectionRule": "First 500 successfully HGNC-mapped human tAge rows ranked by adjusted P value.",
        "selectedMappedGenes": len(records),
        "sourceRowsTraversed": len(selected_rows) + len(unresolved),
        "unresolvedBeforeCutoff": unresolved,
        "lastSelectedGene": last_symbol,
        "lastSelectedSourceRow": last_record["sourceRow"],
        "lastSelectedAdjustedPValue": last_record["adjustedPValue"],
    }


def parse_msigdb_snapshot(
    set_name: str,
    approved: dict[str, dict[str, str]],
    aliases: dict[str, str],
) -> tuple[dict[str, list[dict[str, Any]]], dict[str, Any]]:
    path = SNAPSHOT_DIR / "msigdb" / f"{set_name}.html"
    text = path.read_text(encoding="latin1")
    table_match = re.search(
        r"<div id=\"geneListing\".*?<table.*?</table>", text, flags=re.S
    )
    if not table_match:
        raise RuntimeError(f"{set_name}: member table not found")
    table = table_match.group(0)
    rows: list[dict[str, Any]] = []
    for row_html in re.findall(r"<tr[^>]*>.*?</tr>", table, flags=re.S):
        cells = re.findall(r"<td[^>]*>(.*?)</td>", row_html, flags=re.S)
        if not cells:
            continue
        source_id_match = re.search(r">?\s*([0-9]+)\s*<?", cells[0])
        source_id = source_id_match.group(1) if source_id_match else None
        symbol_match = re.search(
            r"title='view Ensembl entry for gene symbol'>([^<]+)</a>", row_html
        )
        source_symbol = symbol_match.group(1).strip() if symbol_match else None
        symbol, mapping = resolve_symbol(source_symbol, approved, aliases)
        rows.append(
            {
                "sourceIdentifier": source_id,
                "sourceSymbol": source_symbol,
                "symbol": symbol,
                "symbolMapping": mapping,
            }
        )
    direction = "Upregulated with age" if set_name.endswith("_UP") else "Downregulated with age"
    by_gene: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for row in rows:
        if not row["symbol"]:
            continue
        by_gene[row["symbol"]].append(
            {
                "recordId": f"msigdb:{set_name}:{row['sourceIdentifier']}",
                "sourceKey": "msigdb",
                "sourceSet": set_name,
                "sourceIdentifier": row["sourceIdentifier"],
                "sourceSymbol": row["sourceSymbol"],
                "symbolMapping": row["symbolMapping"],
                "direction": direction,
                "organism": "Human",
                "sourceUrl": MSIGDB_URLS[set_name],
            }
        )
    return dict(by_gene), {
        "setName": set_name,
        "sourceUrl": MSIGDB_URLS[set_name],
        "sourceIdentifiers": len(rows),
        "mappedRows": sum(bool(row["symbol"]) for row in rows),
        "mappedGenes": len(by_gene),
        "unmappedSourceIdentifiers": [
            row["sourceIdentifier"] for row in rows if not row["symbol"]
        ],
    }


def load_msigdb(
    approved: dict[str, dict[str, str]], aliases: dict[str, str]
) -> tuple[dict[str, list[dict[str, Any]]], dict[str, Any]]:
    combined: dict[str, list[dict[str, Any]]] = defaultdict(list)
    reports = []
    for set_name in MSIGDB_URLS:
        records, report = parse_msigdb_snapshot(set_name, approved, aliases)
        reports.append(report)
        for symbol, rows in records.items():
            combined[symbol].extend(rows)
    return dict(combined), {
        "sets": reports,
        "sourceIdentifiers": sum(row["sourceIdentifiers"] for row in reports),
        "mappedGenes": len(combined),
    }


def load_organage(
    approved: dict[str, dict[str, str]], aliases: dict[str, str]
) -> tuple[dict[str, list[dict[str, Any]]], dict[str, Any]]:
    frame = pd.read_csv(ORGANAGE_PATH)
    records: dict[str, list[dict[str, Any]]] = defaultdict(list)
    unresolved: list[int] = []
    for source_index, row in frame.iterrows():
        symbol, mapping = resolve_symbol(row.get("gene_symbol"), approved, aliases)
        if not symbol:
            unresolved.append(int(source_index + 2))
            continue
        organ = clean(row.get("organ"))
        records[symbol].append(
            {
                "recordId": f"organage:{organ}:{clean(row.get('seq_id'))}",
                "sourceKey": "organAge",
                "sourceFile": ORGANAGE_PATH.name,
                "sourceRow": int(source_index + 2),
                "organism": "Human",
                "organ": organ,
                "seqId": clean(row.get("seq_id")),
                "targetName": clean(row.get("target_name")),
                "targetFullName": clean(row.get("target_full_name")),
                "sourceSymbol": clean(row.get("gene_symbol")),
                "symbolMapping": mapping,
                "entrezGeneId": clean(row.get("entrez_gene_id")),
                "hgncId": clean(row.get("hgnc_id")),
                "selectedModels": int(row.get("selected_models")),
                "modelCount": int(row.get("model_count")),
                "meanNonzeroCoefficient": clean(row.get("mean_nonzero_coefficient")),
                "coefficientDirection": clean(row.get("coefficient_direction")),
                "modelFamily": clean(row.get("model_family")),
                "sourceCommit": clean(row.get("source_commit")),
                "sourceUrl": f"{ORGANAGE_MODEL_ROOT_URL}/{urllib.parse.quote(str(organ or ''))}",
                "publicationUrl": ORGANAGE_PUBLICATION_URL,
            }
        )
    for rows in records.values():
        rows.sort(key=lambda item: (-item["selectedModels"], item["organ"] or ""))
    return dict(records), {
        "sourceRows": len(frame),
        "sourceGenes": int(frame["gene_symbol"].nunique()),
        "mappedGenes": len(records),
        "retainedRecords": sum(len(rows) for rows in records.values()),
        "unresolvedRows": unresolved,
    }


def gene_metrics(gene: dict[str, Any]) -> dict[str, Any]:
    evidence = gene["evidence"]
    source_flags = {
        "GenAge": bool(evidence.get("genAgeHuman")),
        "LongevityMap": bool(evidence.get("longevityMap")),
        "cAge": bool(evidence.get("epigeneticAge")),
        "bAge": bool(evidence.get("epigeneticMortality")),
        "tAge": bool(evidence.get("transcriptomic")),
        "MSigDB": bool(evidence.get("msigdb")),
        "OrganAge": bool(evidence.get("organAge")),
    }
    modality_flags = {
        "genomics": source_flags["GenAge"] or source_flags["LongevityMap"],
        "epigenomics": source_flags["cAge"] or source_flags["bAge"],
        "transcriptomics": source_flags["tAge"] or source_flags["MSigDB"],
        "proteomics": source_flags["OrganAge"],
    }
    record_count = (
        int(source_flags["GenAge"])
        + len(evidence.get("longevityMap", []))
        + len(evidence.get("epigeneticAge", []))
        + len(evidence.get("epigeneticMortality", []))
        + len(evidence.get("transcriptomic", []))
        + len(evidence.get("msigdb", []))
        + len(evidence.get("organAge", []))
    )
    return {
        "modalityCount": sum(modality_flags.values()),
        "sourceCount": sum(source_flags.values()),
        "recordCount": record_count,
        "sources": [key for key, present in source_flags.items() if present],
        "modalities": [key for key, present in modality_flags.items() if present],
    }


def build_v4_gene_sources() -> tuple[
    dict[str, dict[str, Any]],
    dict[str, dict[str, Any]],
    list[dict[str, Any]],
    dict[str, Any],
]:
    approved, aliases, _ = load_hgnc()
    mouse_to_human, orthology_report = load_one_to_one_orthology()
    genage_symbols, genage_curation = selected_curation_symbols(
        "GenAge", approved, aliases
    )
    longevity_symbols, longevity_curation = selected_curation_symbols(
        "LongevityMap", approved, aliases
    )
    genage, genage_report = load_genage(genage_symbols, approved, aliases)
    longevity, longevity_report = load_longevity(
        longevity_symbols, approved, aliases
    )
    cpgs, cage, bage, epigenetic_report = load_selected_cpgs(approved, aliases)
    tage, tage_report = load_tage(approved, aliases, mouse_to_human)
    msigdb, msigdb_report = load_msigdb(approved, aliases)
    organage, organage_report = load_organage(approved, aliases)

    symbols = (
        set(genage)
        | set(longevity)
        | set(cage)
        | set(bage)
        | set(tage)
        | set(msigdb)
        | set(organage)
    )
    missing_hgnc = sorted(symbol for symbol in symbols if symbol not in approved)
    if missing_hgnc:
        raise RuntimeError(f"Selected genes missing HGNC records: {missing_hgnc}")

    genes: dict[str, dict[str, Any]] = {}
    for symbol in sorted(symbols):
        evidence = {
            "genAgeHuman": genage.get(symbol),
            "longevityMap": longevity.get(symbol, []),
            "epigeneticAge": cage.get(symbol, []),
            "epigeneticMortality": bage.get(symbol, []),
            "transcriptomic": tage.get(symbol, []),
            "msigdb": msigdb.get(symbol, []),
            "organAge": organage.get(symbol, []),
        }
        evidence = {key: value for key, value in evidence.items() if value}
        gene = {
            "symbol": symbol,
            "annotation": annotation_for(symbol, approved[symbol]),
            "summary": None,
            "summarySource": None,
            "evidence": evidence,
        }
        metrics = gene_metrics(gene)
        gene["coverage"] = {
            "retainedSources": metrics["sources"],
            "retainedModalities": metrics["modalities"],
        }
        genes[symbol] = gene

    ranked = sorted(
        genes,
        key=lambda symbol: (
            -gene_metrics(genes[symbol])["modalityCount"],
            -gene_metrics(genes[symbol])["sourceCount"],
            -gene_metrics(genes[symbol])["recordCount"],
            symbol,
        ),
    )
    audit = [
        {
            "releaseRank": rank,
            "symbol": symbol,
            "selectionBasis": "Union of retained source-defined aging evidence",
            **gene_metrics(genes[symbol]),
        }
        for rank, symbol in enumerate(ranked, 1)
    ]
    reports = {
        "selectionRules": {
            "genomics": "All HGNC-mapped genes retained by the curated GenAge and LongevityMap criteria.",
            "epigenomics": epigenetic_report["selectionRule"],
            "transcriptomics": tage_report["selectionRule"] + " The two retained MSigDB aging-expression signatures are added as source-defined gene sets.",
            "proteomics": "All HGNC-mapped encoding genes represented by retained OrganAge model features.",
        },
        "genAgeCuration": genage_curation,
        "longevityMapCuration": longevity_curation,
        "genAge": genage_report,
        "longevityMap": longevity_report,
        "epigenomics": epigenetic_report,
        "tAge": tage_report,
        "msigdb": msigdb_report,
        "organAge": organage_report,
        "orthology": orthology_report,
        "unifiedGeneCount": len(genes),
        "geneModalityDistribution": dict(
            sorted(Counter(gene_metrics(gene)["modalityCount"] for gene in genes.values()).items())
        ),
        "transcriptomicEvidenceGenes": len(set(tage) | set(msigdb)),
        "tAgeMsigdbOverlap": len(set(tage) & set(msigdb)),
    }
    return genes, cpgs, audit, reports
