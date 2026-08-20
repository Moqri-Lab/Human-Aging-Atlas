# Human Aging Atlas

**Current release: V4 (August 2026)**

The Human Aging Atlas is a source-traceable reference for examining human
aging evidence across multiple biological layers. V4 brings aging-associated
genes, CpG sites, proteins, metabolites, and pathways into one searchable
interface while preserving the source and evidence type behind each record.

## Clinical and scientific purpose

Aging biology is measured in different ways, and evidence from one layer does
not automatically establish evidence in another. The Atlas therefore keeps
curated genomic evidence, epigenetic associations, transcriptomic
associations, proteomic age-model features, metabolomic measurements, and
pathway annotations distinct. This allows researchers and clinical
investigators to compare evidence without treating all observations as
equivalent.

The Atlas is intended to support evidence review, hypothesis generation,
cross-omic comparison, and prioritization of pathways for further study. It
does not assign clinical actionability, establish causality, or replace review
of the underlying studies. CpG-to-gene annotations identify the gene reported
by the source; they do not prove regulation. Pathway membership provides
biological context and does not by itself imply a direct interaction or a
causal mechanism.

V4 prioritizes pathways supported by at least two retained evidence
modalities. This reproducible rule identifies pathways represented across more
than one type of aging evidence, but it is not a clinical score or a formal
pathway-enrichment result.

## V4 evidence framework

The current static release contains:

- 1,966 HGNC-normalized human genes
- 984 unique CpG sites selected from 500 cAge and 500 bAge source rows
- 575 UniProtKB proteins represented in OrganAge
- 270 ChEBI-resolved metabolites represented in MetaboAge DB
- 1,154 human Reactome pathways supported by at least two retained modalities
- 4,949 searchable entity records

The six searchable evidence areas are:

- Genomics: GenAge and LongevityMap
- Epigenomics: cAge and bAge
- Transcriptomics: 500 successfully mapped human tAge genes and the retained
  MSigDB aging-expression UP/DN signatures
- Proteomics: OrganAge evidence with UniProtKB protein identity
- Metabolomics: MetaboAge DB evidence with ChEBI identity
- Pathways: direct human Reactome mappings supported by at least two retained
  aging-evidence modalities

Gene, protein, and metabolite pathway links come directly from the
corresponding Reactome physical-entity mapping files. Shared pathway membership
is not converted into a gene-metabolite relationship. Public mapped-entity
links open the Reactome Pathway Browser with the source entity selected, and
pathway links open the readable Reactome pathway page. Reactome ContentService
URLs are used only during source ingestion and are never published as website
verification links.

Gene descriptions come from NCBI Gene and fall back to the exact HGNC approved
name when NCBI does not provide a summary. CpG descriptions are the exact
titles of the applicable source workbook tables. Protein descriptions come
from UniProtKB Function annotations. When UniProtKB does not provide a
Function annotation, the exact recommended protein name is used and identified
as such; no explanatory text is generated. Metabolite descriptions come from
ChEBI; metabolites without a ChEBI definition are not published. Pathway
descriptions come from Reactome ContentService summations or the exact
Reactome pathway name.

## Rebuild and validate

Use the workspace Python runtime:

```bash
python3 build/fetch_source_descriptions.py
python3 build/build_data.py
python3 build/validate_data.py
```

The first command refreshes the local NCBI Gene and Reactome description
snapshots. The website itself does not call external APIs at runtime.

The build writes:

- `data/selection-audit.json`: deterministic source-defined gene union
- `data/source-selection-report.json`: source-specific selection and pathway
  support counts
- `data/quality-report.json`: field and description coverage
- `data/manifest.json`: release rules, source checksums, and chunk index

Validation independently rebuilds the retained GenAge, LongevityMap, cAge,
bAge, tAge, MSigDB, OrganAge, and MetaboAge selections from local source
snapshots. It checks every published entity identifier, retained source row,
UniProtKB function or recommended-name fallback, ChEBI definition, Reactome
description, direct Reactome mapping, and pathway modality count. A mismatch
stops the build.

## Website and data model

V4 is a static, browser-based release and does not require a database or call
external APIs at runtime. Each page is generated from validated JSON records.
The same entity and relationship model can later be served from normalized
Parquet tables, PostgreSQL, and an API without changing the scientific meaning
of the displayed fields.

The source workbooks and downloaded reference files remain the evidence of
record. Generated JSON files are presentation artifacts and can be reproduced
from the retained source snapshots by the build scripts above.

**Live website:** https://moqri-lab.org/Human-Aging-Atlas/

## Contributors

Developed by the Moqri Lab for the Human Aging Atlas project. V4 development
and data engineering: Rey Zafarnejad, PhD, MS.

## Run locally

Double-click `Open Human Aging Atlas.command`, or serve this folder with a
local static HTTP server. The production backend can later generate the same
records from normalized Parquet tables and PostgreSQL.
