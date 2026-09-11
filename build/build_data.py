#!/usr/bin/env python3
"""Build the source-traceable static release of the Human Aging Atlas."""

from __future__ import annotations

import json
import shutil
from collections import Counter
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

from v4_gene_sources import (
    CURATION_WORKBOOK,
    EPIGENETIC_PATH,
    GENAGE_PATH,
    LONGEVITY_PATH,
    MGI_PATH,
    MSIGDB_URLS,
    ORGANAGE_PATH,
    TRANSCRIPTOMIC_PATH,
    build_v4_gene_sources,
)
from source_loaders import (
    ASSETS_DIR,
    CHUNK_SIZE,
    CHUNKS_DIR,
    DATA_DIR,
    DOWNLOADS,
    EPIGENETIC_DATA_URL,
    EPIGENETIC_PUBLICATION_URL,
    ORGANAGE_COMMIT,
    ORGANAGE_MODEL_ROOT_URL,
    ORGANAGE_PUBLICATION_URL,
    PUBLIC_ATLAS,
    SNAPSHOT_DIR,
    TRANSCRIPTOMIC_DATA_URL,
    TRANSCRIPTOMIC_PUBLICATION_URL,
    add_gene_evidence_cpgs,
    attach_reactome_metabolites,
    attach_reactome_proteins,
    clean,
    compact_dict,
    dump_json,
    evidence_layer_summary,
    gene_selection_metrics,
    load_chebi,
    load_hgnc,
    load_metaboage,
    load_public_genes,
    load_reactome,
    load_snapshot,
    load_uniprot,
    natural_key,
    prune_gene_record,
    rank_gene_candidates,
    sha256,
    source_definitions,
)


SCHEMA_VERSION = 12
PATHWAY_MODALITY_MINIMUM = 2
MODULES = (
    {
        "key": "genomics",
        "label": "Genomics",
        "primaryType": "gene",
        "sources": ["GenAge", "LongevityMap"],
        "description": "Curated aging genes and human longevity associations.",
    },
    {
        "key": "epigenomics",
        "label": "Epigenomics",
        "primaryType": "cpg",
        "sources": ["cAge", "bAge"],
        "description": "Gene-annotated CpG sites associated with age or mortality.",
    },
    {
        "key": "transcriptomics",
        "label": "Transcriptomics",
        "primaryType": "gene",
        "sources": ["tAge", "MSigDB"],
        "description": (
            "Human tAge associations and retained MSigDB aging-expression "
            "UP and DN gene sets."
        ),
    },
    {
        "key": "proteomics",
        "label": "Proteomics",
        "primaryType": "protein",
        "sources": ["OrganAge", "UniProtKB"],
        "description": (
            "Human protein records with OrganAge evidence and "
            "source-backed UniProtKB identity."
        ),
    },
    {
        "key": "metabolomics",
        "label": "Metabolomics",
        "primaryType": "metabolite",
        "sources": ["MetaboAge DB", "ChEBI"],
        "description": "MetaboAge metabolites with source identity and directly mapped pathway context.",
    },
    {
        "key": "pathways",
        "label": "Pathways",
        "primaryType": "pathway",
        "sources": ["Reactome"],
        "description": (
            "Candidate pathways supported by at least two retained aging-"
            "evidence modalities through direct human Reactome mappings."
        ),
    },
)


def choose_genes(
    genes: dict[str, dict[str, Any]],
    ranked: list[tuple[str, dict[str, Any]]],
) -> tuple[list[str], list[dict[str, Any]]]:
    ranked_symbols = [symbol for symbol, _ in ranked]
    priority = [
        symbol for symbol in PRIORITY_GENE_SYMBOLS if symbol in ranked_symbols
    ]
    selected = set(priority)
    for symbol in ranked_symbols:
        if len(selected) >= GENE_LIMIT:
            break
        selected.add(symbol)
    selected_symbols = [
        symbol for symbol in ranked_symbols if symbol in selected
    ]
    if len(selected_symbols) != GENE_LIMIT:
        raise RuntimeError(
            f"Expected {GENE_LIMIT} genes, found {len(selected_symbols)}"
        )
    audit = []
    priority_set = set(priority)
    for rank, symbol in enumerate(selected_symbols, 1):
        audit.append(
            {
                "releaseRank": rank,
                "symbol": symbol,
                "selectionBasis": (
                    "Priority aging and longevity reference gene"
                    if symbol in priority_set
                    else "Evidence-breadth ranking"
                ),
                **gene_selection_metrics(genes[symbol]),
            }
        )
    return selected_symbols, audit


def apply_gene_descriptions(
    genes: dict[str, dict[str, Any]],
    hgnc_by_symbol: dict[str, dict[str, str]],
) -> None:
    cache_path = SNAPSHOT_DIR / "ncbi_gene_source_cache.json"
    ncbi_records = json.loads(cache_path.read_text(encoding="utf-8"))
    for symbol, gene in genes.items():
        annotation = gene.get("annotation", {})
        entrez_id = clean(annotation.get("humanEntrezId"))
        ncbi = ncbi_records.get(entrez_id or "", {})
        summary = clean(ncbi.get("summary"))
        if summary:
            source_url = (
                f"https://www.ncbi.nlm.nih.gov/gene/{entrez_id}"
                if entrez_id
                else annotation.get("ncbiUrl")
            )
            gene["summary"] = summary
            gene["summarySource"] = {
                "label": "NCBI Gene summary",
                "url": source_url,
                "humanEntrezId": entrez_id,
            }
            continue

        source_name = (
            clean(ncbi.get("description"))
            or clean(hgnc_by_symbol.get(symbol, {}).get("name"))
            or clean(annotation.get("approvedName"))
        )
        if not source_name:
            raise RuntimeError(f"{symbol}: no source-backed gene description")
        gene["summary"] = source_name
        gene["summarySource"] = {
            "label": "HGNC approved gene description",
            "url": annotation.get("hgncUrl"),
        }


def add_evidence_urls(genes: dict[str, dict[str, Any]]) -> None:
    for symbol, gene in genes.items():
        evidence = gene.get("evidence", {})
        genage = evidence.get("genAgeHuman")
        if genage:
            genage["sourceUrl"] = (
                "https://genomics.senescence.info/genes/entry.php?"
                f"hgnc={symbol}"
            )
            genage.pop("geneName", None)
        for record in evidence.get("longevityMap", []):
            record["sourceUrl"] = (
                "https://genomics.senescence.info/longevity/entry.php?"
                f"id={record['reportId']}"
            )
        for key in ("epigeneticAge", "epigeneticMortality"):
            for record in evidence.get(key, []):
                record["sourceUrl"] = EPIGENETIC_DATA_URL
                record["publicationUrl"] = EPIGENETIC_PUBLICATION_URL
        for record in evidence.get("transcriptomic", []):
            record["sourceUrl"] = TRANSCRIPTOMIC_DATA_URL
            record["publicationUrl"] = TRANSCRIPTOMIC_PUBLICATION_URL
            source_symbol = record.pop("sourceMouseSymbol", None)
            if source_symbol:
                record["sourceSymbol"] = source_symbol
            for field in (
                "sourceMouseEntrezId",
                "orthologyClassId",
            ):
                record.pop(field, None)
        for record in evidence.get("organAge", []):
            if record.get("sourceCommit") != ORGANAGE_COMMIT:
                raise RuntimeError(
                    f"{symbol}: unexpected OrganAge source commit "
                    f"{record.get('sourceCommit')}"
                )
            organ = str(record.get("organ") or "").replace(" ", "%20")
            record["sourceUrl"] = f"{ORGANAGE_MODEL_ROOT_URL}/{organ}"
            record["publicationUrl"] = ORGANAGE_PUBLICATION_URL


def deduplicate_links(
    rows: list[dict[str, Any]],
) -> list[dict[str, Any]]:
    return sorted(
        {row["id"]: row for row in rows}.values(),
        key=lambda row: (row.get("name", ""), natural_key(row["id"])),
    )


def field_coverage(records: dict[str, dict[str, Any]]) -> dict[str, Any]:
    fields = Counter(
        key
        for record in records.values()
        for key, value in record.items()
        if value not in (None, "", [], {})
    )
    total = len(records)
    return {
        field: {
            "present": count,
            "total": total,
            "fraction": round(count / total, 4) if total else 0,
        }
        for field, count in sorted(fields.items())
    }


def manifest_source_path(path: Path) -> str:
    for root, label in (
        (DOWNLOADS, "atlas_dataset_downloads/files"),
        (ORGANAGE_PATH.parent, "organage"),
        (PUBLIC_ATLAS, "legacy_atlas"),
        (
            Path(__file__).resolve().parent.parent,
            "human-aging-atlas-v4",
        ),
    ):
        try:
            return str(Path(label) / path.relative_to(root))
        except ValueError:
            continue
    return path.name


def pathway_support(
    pathway: dict[str, Any],
    genes: dict[str, dict[str, Any]],
    proteins: dict[str, dict[str, Any]],
    metabolites: dict[str, dict[str, Any]],
) -> list[dict[str, Any]]:
    """Return independent retained modalities directly represented in a pathway."""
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


def filter_entity_pathways(
    rows: list[dict[str, Any]], retained: set[str]
) -> list[dict[str, Any]]:
    return deduplicate_links(
        [row for row in rows if row.get("id") in retained]
    )


def build() -> dict[str, Any]:
    if DATA_DIR.exists():
        shutil.rmtree(DATA_DIR)
    DATA_DIR.mkdir(parents=True)
    CHUNKS_DIR.mkdir(parents=True)
    ASSETS_DIR.mkdir(parents=True, exist_ok=True)
    logo_path = ASSETS_DIR / "atlas-logo.png"
    if not logo_path.exists():
        shutil.copy2(
            PUBLIC_ATLAS / "assets" / "atlas-logo.png",
            logo_path,
        )

    genes, cpgs, selection_audit, source_selection = (
        build_v4_gene_sources()
    )
    selected_symbols = sorted(genes)
    selected = set(genes)
    hgnc_by_symbol, by_entrez = load_hgnc()
    apply_gene_descriptions(genes, hgnc_by_symbol)
    add_evidence_urls(genes)

    all_pathways, gene_pathways = load_reactome(selected, by_entrez)
    proteins, gene_proteins = load_uniprot(selected, genes)
    proteins = {
        accession: protein
        for accession, protein in proteins.items()
        if genes[protein["geneSymbol"]]
        .get("evidence", {})
        .get("organAge")
        and protein.get("description")
    }
    gene_proteins = {
        symbol: [
            accession
            for accession in accessions
            if accession in proteins
        ]
        for symbol, accessions in gene_proteins.items()
    }
    attach_reactome_proteins(all_pathways, proteins)
    for protein in proteins.values():
        symbol = protein["geneSymbol"]
        protein["pathways"] = deduplicate_links(
            protein.get("pathways", [])
        )
        protein["organAgeEvidence"] = genes[symbol].get(
            "evidence", {}
        ).get("organAge", [])

    compounds, metabolite_name_lookup = load_chebi()
    attach_reactome_metabolites(
        all_pathways,
        compounds,
    )
    aging_metabolites = load_metaboage(
        compounds,
        metabolite_name_lookup,
    )
    metabolites = {
        entity_id: compounds[entity_id]
        for entity_id in sorted(aging_metabolites, key=natural_key)
        if entity_id in compounds
        and compounds[entity_id].get("definition")
    }
    pathway_support_distribution: Counter[int] = Counter()
    all_supported_pathway_count = 0
    priority_pathways: dict[str, dict[str, Any]] = {}
    for pathway_id, pathway in all_pathways.items():
        pathway["modalitySupport"] = pathway_support(
            pathway, genes, proteins, metabolites
        )
        modality_count = len(pathway["modalitySupport"])
        if modality_count:
            all_supported_pathway_count += 1
            pathway_support_distribution[modality_count] += 1
        if modality_count >= PATHWAY_MODALITY_MINIMUM:
            pathway["modalityCount"] = modality_count
            pathway["selectionRule"] = (
                "Direct Reactome mappings from at least two independent "
                "retained aging-evidence modalities"
            )
            priority_pathways[pathway_id] = pathway
    pathways = priority_pathways
    retained_pathway_ids = set(pathways)

    for protein in proteins.values():
        protein["pathways"] = filter_entity_pathways(
            protein.get("pathways", []), retained_pathway_ids
        )
    for metabolite in metabolites.values():
        metabolite["pathways"] = filter_entity_pathways(
            metabolite.get("pathways", []), retained_pathway_ids
        )

    gene_cpgs: dict[str, list[str]] = {}
    for cpg_id, cpg in cpgs.items():
        for mapping in cpg.get("geneMappings", []):
            gene_cpgs.setdefault(mapping["symbol"], []).append(cpg_id)

    for pathway in pathways.values():
        pathway["genes"] = [
            {
                **member,
                "name": genes[member["symbol"]]
                .get("annotation", {})
                .get("approvedName"),
                "evidenceLayers": evidence_layer_summary(
                    genes[member["symbol"]]
                ),
            }
            for member in sorted(
                {
                    row["symbol"]: row
                    for row in pathway.get("genes", [])
                    if row["symbol"] in genes
                }.values(),
                key=lambda row: row["symbol"],
            )
        ]
        pathway["proteins"] = sorted(
            {
                row["id"]: row
                for row in pathway.get("proteins", [])
                if row["id"] in proteins
            }.values(),
            key=lambda row: natural_key(row["id"]),
        )
        pathway["metabolites"] = sorted(
            {
                row["id"]: row
                for row in pathway.get("metabolites", [])
                if row["id"] in metabolites
            }.values(),
            key=lambda row: (row.get("name", ""), natural_key(row["id"])),
        )

    gene_details: dict[str, dict[str, Any]] = {}
    for symbol in selected_symbols:
        gene = genes[symbol]
        protein_ids = sorted(
            {
                accession
                for accession in gene_proteins.get(symbol, [])
                if accession in proteins
            },
            key=natural_key,
        )
        pathway_links = deduplicate_links(
            [
                row
                for row in gene_pathways.get(symbol, [])
                if row["id"] in pathways
            ]
        )
        summary_source = gene["summarySource"]
        gene_details[symbol] = {
            **gene,
            "id": symbol,
            "entityType": "gene",
            "name": gene["annotation"]["approvedName"],
            "description": gene["summary"],
            "descriptionSource": summary_source["label"],
            "evidenceLayers": evidence_layer_summary(gene),
            "connections": {
                "proteins": protein_ids,
                "cpgs": sorted(
                    set(gene_cpgs.get(symbol, [])),
                    key=natural_key,
                ),
                "pathways": pathway_links,
            },
            "provenance": [
                {
                    "source": summary_source["label"],
                    "relationship": "Gene description",
                    "sourceUrl": summary_source["url"],
                },
                {
                    "source": "HGNC",
                    "relationship": "Approved human gene identity",
                    "sourceUrl": gene["annotation"]["hgncUrl"],
                },
            ],
        }

    entities: dict[str, dict[str, dict[str, Any]]] = {
        "gene": gene_details,
        "cpg": cpgs,
        "protein": proteins,
        "metabolite": metabolites,
        "pathway": pathways,
    }

    source_selection["pathways"] = {
        "humanReactomePathways": len(all_pathways),
        "withAtLeastOneRetainedModality": all_supported_pathway_count,
        "priorityRule": (
            "At least two independent retained aging-evidence modalities "
            "through direct human Reactome mappings"
        ),
        "publishedPathways": len(pathways),
        "supportDistribution": {
            str(key): value
            for key, value in sorted(pathway_support_distribution.items())
        },
        "allReactomeDirectCoverage": {
            "genes": len(
                {
                    row["symbol"]
                    for pathway in all_pathways.values()
                    for row in pathway.get("genes", [])
                    if row.get("symbol") in genes
                }
            ),
            "proteins": len(
                {
                    row["id"]
                    for pathway in all_pathways.values()
                    for row in pathway.get("proteins", [])
                    if row.get("id") in proteins
                }
            ),
            "metabolites": len(
                {
                    row["id"]
                    for pathway in all_pathways.values()
                    for row in pathway.get("metabolites", [])
                    if row.get("id") in metabolites
                }
            ),
        },
        "publishedPriorityPathwayCoverage": {
            "genes": len(
                {
                    row["symbol"]
                    for pathway in pathways.values()
                    for row in pathway.get("genes", [])
                }
            ),
            "proteins": len(
                {
                    row["id"]
                    for pathway in pathways.values()
                    for row in pathway.get("proteins", [])
                }
            ),
            "metabolites": len(
                {
                    row["id"]
                    for pathway in pathways.values()
                    for row in pathway.get("metabolites", [])
                }
            ),
        },
        "pathwaysByModality": {
            key: sum(
                any(item["key"] == key for item in pathway["modalitySupport"])
                for pathway in pathways.values()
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

    manifest_entities: dict[str, dict[str, Any]] = {}
    search_index: list[dict[str, Any]] = []
    for entity_type, records in entities.items():
        ordered_ids = sorted(records, key=natural_key)
        chunks: list[str] = []
        id_to_chunk: dict[str, str] = {}
        for index in range(0, len(ordered_ids), CHUNK_SIZE):
            chunk_ids = ordered_ids[index : index + CHUNK_SIZE]
            chunk_name = f"{entity_type}-{index // CHUNK_SIZE:03d}.json"
            dump_json(
                CHUNKS_DIR / chunk_name,
                {entity_id: records[entity_id] for entity_id in chunk_ids},
            )
            chunks.append(chunk_name)
            for entity_id in chunk_ids:
                id_to_chunk[entity_id] = chunk_name
        manifest_entities[entity_type] = {
            "count": len(records),
            "chunks": chunks,
            "idToChunk": id_to_chunk,
        }

        for entity_id, record in records.items():
            aliases: list[str] = []
            layers: list[dict[str, Any]] = []
            modules: list[str] = []
            details: dict[str, Any] = {}
            if entity_type == "gene":
                annotation = record["annotation"]
                transcriptomic_records = record["evidence"].get(
                    "transcriptomic", []
                )
                transcriptomic_record = (
                    transcriptomic_records[0]
                    if transcriptomic_records
                    else None
                )
                aliases = (
                    annotation.get("aliases", [])
                    + annotation.get("previousSymbols", [])
                )
                layers = record["evidenceLayers"]
                modules = [layer["key"] for layer in layers]
                details = {
                    "location": annotation.get("chromosomeLocation"),
                    "sourceUrl": record["summarySource"]["url"],
                    "transcriptomic": (
                        {
                            "endpoint": transcriptomic_record.get(
                                "endpoint"
                            ),
                            "slope": transcriptomic_record.get("slope"),
                            "standardError": transcriptomic_record.get(
                                "standardError"
                            ),
                            "pearsonCorrelation": transcriptomic_record.get(
                                "pearsonCorrelation"
                            ),
                            "adjustedPValue": transcriptomic_record.get(
                                "adjustedPValue"
                            ),
                            "sourceUrl": transcriptomic_record.get(
                                "sourceUrl"
                            ),
                            "publicationUrl": transcriptomic_record.get(
                                "publicationUrl"
                            ),
                        }
                        if transcriptomic_record
                        else None
                    ),
                    "evidenceSourceUrls": {
                        **(
                            {
                                "GenAge": record["evidence"][
                                    "genAgeHuman"
                                ]["sourceUrl"]
                            }
                            if record["evidence"].get("genAgeHuman")
                            else {}
                        ),
                        **(
                            {
                                "LongevityMap": record["evidence"][
                                    "longevityMap"
                                ][0]["sourceUrl"]
                            }
                            if record["evidence"].get("longevityMap")
                            else {}
                        ),
                        **(
                            {
                                "tAge": record["evidence"][
                                    "transcriptomic"
                                ][0]["sourceUrl"]
                            }
                            if record["evidence"].get("transcriptomic")
                            else {}
                        ),
                        **(
                            {
                                "MSigDB": record["evidence"]["msigdb"][0][
                                    "sourceUrl"
                                ]
                            }
                            if record["evidence"].get("msigdb")
                            else {}
                        ),
                    },
                }
            elif entity_type == "cpg":
                modules = ["epigenomics"]
                layers = [
                    {
                        "key": "epigenomics",
                        "sources": sorted(
                            {
                                row["source"]
                                for row in record["agingEvidence"]
                            }
                        ),
                    }
                ]
                aliases = [
                    row["symbol"] for row in record["geneMappings"]
                ]
                details = {
                    "geneSymbols": aliases,
                    "geneCount": len(aliases),
                    "agingRecordCount": len(record["agingEvidence"]),
                    "endpoints": sorted(
                        {
                            row["endpoint"]
                            for row in record["agingEvidence"]
                        }
                    ),
                    "sourceUrl": record["url"],
                }
            elif entity_type == "protein":
                modules = ["proteomics"]
                aliases = [
                    record.get("entryName", ""),
                    record.get("geneSymbol", ""),
                ]
                if record.get("organAgeEvidence"):
                    layers = [
                        {"key": "proteomics", "sources": ["OrganAge"]}
                    ]
                details = {
                    "geneSymbol": record.get("geneSymbol"),
                    "organAgeRecordCount": len(
                        record.get("organAgeEvidence", [])
                    ),
                    "pathwayCount": len(record.get("pathways", [])),
                    "hasOrganAgeEvidence": bool(
                        record.get("organAgeEvidence")
                    ),
                    "hasPathways": bool(record.get("pathways")),
                    "sourceUrl": record["url"],
                }
            elif entity_type == "metabolite":
                modules = ["metabolomics"]
                aliases = record.get("synonyms", [])[:30]
                if record.get("agingEvidence"):
                    layers = [
                        {
                            "key": "metabolomics",
                            "sources": ["MetaboAge DB"],
                        }
                    ]
                details = {
                    "agingRecordCount": len(
                        record.get("agingEvidence", [])
                    ),
                    "pathwayCount": len(record.get("pathways", [])),
                    "hasAgingEvidence": bool(record.get("agingEvidence")),
                    "hasPathways": bool(record.get("pathways")),
                    "sourceUrl": record["url"],
                }
            elif entity_type == "pathway":
                modules = ["pathways"]
                layers = [
                    {
                        "key": item["key"],
                        "sources": [
                            f"{item['memberCount']} direct "
                            f"{item['label'].lower()} member"
                            f"{'s' if item['memberCount'] != 1 else ''}"
                        ],
                    }
                    for item in record.get("modalitySupport", [])
                ]
                aliases = [
                    member["symbol"]
                    for member in record.get("genes", [])
                ]
                details = {
                    "geneCount": len(record.get("genes", [])),
                    "proteinCount": len(record.get("proteins", [])),
                    "metaboliteCount": len(record.get("metabolites", [])),
                    "memberTypes": [
                        label
                        for label, rows in (
                            ("Genes", record.get("genes", [])),
                            ("Proteins", record.get("proteins", [])),
                            ("Metabolites", record.get("metabolites", [])),
                        )
                        if rows
                    ],
                    "modalityCount": record.get("modalityCount"),
                    "modalitySupport": record.get("modalitySupport", []),
                    "sourceUrl": record["recordUrl"],
                }

            search_index.append(
                compact_dict(
                    {
                        "id": entity_id,
                        "type": entity_type,
                        "name": record.get("name") or entity_id,
                        "description": record.get("description"),
                        "aliases": [item for item in aliases if item],
                        "evidenceLayers": layers,
                        "modules": modules,
                        "details": details,
                        "chunk": id_to_chunk[entity_id],
                    }
                )
            )

    collections = {
        "modules": list(MODULES),
        "sources": source_definitions(),
    }
    dump_json(DATA_DIR / "collections.json", collections, pretty=True)
    dump_json(DATA_DIR / "search-index.json", search_index)
    dump_json(DATA_DIR / "selection-audit.json", selection_audit, pretty=True)
    dump_json(
        DATA_DIR / "source-selection-report.json",
        source_selection,
        pretty=True,
    )
    dump_json(
        DATA_DIR / "home-summary.json",
        {
            "entityCounts": {
                entity_type: len(records)
                for entity_type, records in entities.items()
            }
        },
        pretty=True,
    )
    dump_json(
        DATA_DIR / "quality-report.json",
        {
            "generatedAt": datetime.now(UTC).isoformat(timespec="seconds"),
            "fieldCoverage": {
                entity_type: field_coverage(records)
                for entity_type, records in entities.items()
            },
            "sourceDescriptionCoverage": {
                entity_type: {
                    "withDescription": sum(
                        bool(record.get("description"))
                        for record in records.values()
                    ),
                    "total": len(records),
                }
                for entity_type, records in entities.items()
                if entity_type
                in {"gene", "cpg", "protein", "metabolite", "pathway"}
            },
        },
        pretty=True,
    )

    source_paths = [
        CURATION_WORKBOOK,
        GENAGE_PATH,
        LONGEVITY_PATH,
        EPIGENETIC_PATH,
        TRANSCRIPTOMIC_PATH,
        ORGANAGE_PATH,
        DOWNLOADS / "13_MetaboAge" / "variation-data.xlsx",
        DOWNLOADS / "14_ChEBI" / "compounds.tsv.gz",
        DOWNLOADS / "14_ChEBI" / "names.tsv.gz",
        DOWNLOADS / "14_ChEBI" / "chemical_data.tsv.gz",
        DOWNLOADS / "16_Reactome" / "ReactomePathways.txt",
        DOWNLOADS / "16_Reactome" / "NCBI2Reactome_PE_Pathway.txt",
        DOWNLOADS / "16_Reactome" / "UniProt2Reactome_PE_Pathway.txt",
        DOWNLOADS / "16_Reactome" / "ChEBI2Reactome_PE_Pathway.txt",
        DOWNLOADS / "26_HGNC" / "hgnc_complete_set.txt",
        DOWNLOADS / "27_UniProt" / "uniprot_human_9606.tsv.gz",
        MGI_PATH,
        SNAPSHOT_DIR / "ncbi_gene_source_cache.json",
        SNAPSHOT_DIR / "reactome_pathways.json",
        *[
            SNAPSHOT_DIR / "msigdb" / f"{name}.html"
            for name in MSIGDB_URLS
        ],
    ]
    manifest = {
        "schemaVersion": SCHEMA_VERSION,
        "generatedAt": datetime.now(UTC).isoformat(timespec="seconds"),
        "releaseType": "Q2 source-traceable static reference",
        "geneSelection": {
            "publishedCount": len(gene_details),
            "selectionRule": (
                "Union of HGNC-normalized human genes supported by retained "
                "GenAge, LongevityMap, cAge/bAge, tAge, MSigDB, or OrganAge "
                "evidence."
            ),
            "auditFile": "selection-audit.json",
            "sourceSelectionReport": "source-selection-report.json",
        },
        "pathwaySelection": {
            "publishedCount": len(pathways),
            "minimumIndependentModalities": PATHWAY_MODALITY_MINIMUM,
            "selectionRule": source_selection["pathways"]["priorityRule"],
        },
        "modules": list(MODULES),
        "entities": manifest_entities,
        "sourceChecksums": [
            {"path": manifest_source_path(path), "sha256": sha256(path)}
            for path in source_paths
            if path.exists()
        ],
        "scientificRules": [
            "Only human aging evidence is retained.",
            "Descriptions are copied or deterministically cleaned from cited sources; no generated scientific prose is published.",
            "Gene, protein, and metabolite pathway links require direct human Reactome physical-entity mappings.",
            "Published candidate pathways require support from at least two independent retained aging-evidence modalities.",
            "No gene-metabolite relationship is inferred from pathway co-membership.",
            "CpG gene annotation does not establish regulation or causality.",
            "Pathway context is not counted as an independent aging association.",
            "Empty sections are omitted and do not imply biological absence.",
            "No universal importance, causal, or clinical-actionability score is assigned.",
        ],
    }
    dump_json(DATA_DIR / "manifest.json", manifest, pretty=True)
    return {
        entity_type: len(records)
        for entity_type, records in entities.items()
    } | {"searchRecords": len(search_index)}


if __name__ == "__main__":
    print(json.dumps(build(), indent=2))
