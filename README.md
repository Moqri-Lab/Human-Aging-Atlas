# Human Aging Atlas

**Website: [moqri-lab.org/Human-Aging-Atlas](https://moqri-lab.org/Human-Aging-Atlas/)**

**Current release: V4 (September 2026)**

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

The Pathways page can be filtered by one or more evidence layers. When several
layers are selected, a pathway must contain every selected layer. The
Supporting modalities column can also be sorted by evidence-layer count.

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

Python 3.11 or later is required. Create an isolated environment and install the
two build dependencies:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The scientific JSON build uses pandas and openpyxl. The Word handoff generator
also uses python-docx and requires Pandoc on the system. The checked-in JSON
files are the validated release used by the website. A full
scientific rebuild additionally requires the checksummed source bundle listed
in `data/manifest.json`. Point the scripts to that bundle with
`HAA_SOURCE_ROOT`. The OrganAge-derived feature table can be supplied with
`HAA_ORGANAGE_FEATURES`. `HAA_LEGACY_ATLAS_ROOT` is only a fallback location
for the OrganAge feature table and the logo when either is not supplied in the
current checkout.

```bash
export HAA_SOURCE_ROOT=/path/to/atlas_dataset_downloads/files
export HAA_ORGANAGE_FEATURES=/path/to/organage_features.csv
export HAA_LEGACY_ATLAS_ROOT=/path/to/legacy_atlas
```

Rebuild and validate with:

```bash
python build/fetch_source_descriptions.py
python build/build_data.py
python build/validate_data.py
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

## Project handoff

The complete public-repository continuation specification documents the
scientific rules, source-selection logic, generated JSON contracts, interface,
validation, deployment, known limitations, and safe workflow for future
contributors and AI assistants:

- [Markdown handoff](<docs/Human Aging Atlas Complete Project Handoff and Continuation Prompt.md>)
- [Word handoff](<docs/Human Aging Atlas Complete Project Handoff and Continuation Prompt.docx>)

The Markdown file is canonical. Regenerate the Word version after editing it:

```bash
python docs/build_handoff_docx.py
```

This documentation command requires Pandoc in addition to the packages in
`requirements.txt`.

## Contributors

Developed by the Moqri Lab for the Human Aging Atlas project. V4 development
and data engineering: Rey Zafarnejad, PhD, MS.

## Run locally

Double-click `Open Human Aging Atlas.command` on macOS, or serve this folder
with a local static HTTP server:

```bash
python3 -m http.server 8000 --bind 127.0.0.1
```

Open `http://127.0.0.1:8000/#/atlas`. The production backend can later generate
the same records from normalized Parquet tables and PostgreSQL.
