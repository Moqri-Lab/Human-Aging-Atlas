# Human Aging Atlas Complete Project Handoff and Continuation Prompt

**Repository:** https://github.com/Moqri-Lab/Human-Aging-Atlas

**Live website:** https://moqri-lab.org/Human-Aging-Atlas/

**Release covered:** V4, September 2026 interface update

**Author:** Rey Zafarnejad, PhD, MS

## Purpose of this document

This document is a complete continuation brief for the public Human Aging
Atlas repository. It is written for both a new project contributor and an AI
coding assistant. A contributor should be able to give this document and the
public repository URL to an AI system, ask it to inspect the repository, and
continue the project without access to the original workstation or prior chat
history.

The public `main` branch is the source of truth. The checked-in static website
and generated JSON files are the current release. This document explains the
scientific scope, data-selection rules, record structure, application code,
validation, deployment, known limitations, and safe workflow for future
changes.

The main conclusion is simple: do not treat this as a generic gene website or
as an inferred knowledge graph. It is a source-traceable static reference that
keeps different forms of aging evidence distinct and exposes only supported
identities and direct source mappings. Any future change must preserve that
meaning.

## Continuation instruction for an AI assistant

Use the following instruction when starting a new task:

> Continue the Human Aging Atlas from the public repository at
> https://github.com/Moqri-Lab/Human-Aging-Atlas. Treat the current `main`
> branch, its README, its validation report, its generated manifest, and this
> handoff as the source of truth. Inspect the complete repository and run the
> existing validation before editing. Preserve the distinction between aging
> evidence, entity identity, and direct pathway context. Do not invent
> scientific descriptions, relationships, identifiers, statistics, or source
> links. Do not manually edit generated JSON when a build-script change is
> required. Keep all published evidence human, source-traceable, and
> reproducible. Make the smallest change that satisfies the request, test it on
> desktop and mobile, rerun the scientific validator when data or rendering
> logic changes, and report exactly what changed and what remains uncertain.

Before making any change, the AI should:

1. Clone or update the public repository.
2. Read `README.md`, `docs/V4_VALIDATION_REPORT.md`, this handoff, the build
   scripts, `data/manifest.json`, and `data/source-selection-report.json`.
3. Run `git status --short` and preserve all existing uncommitted work.
4. Determine whether the request is an interface-only change or a scientific
   data change.
5. Run the relevant baseline checks before editing.
6. Never push, deploy, or change release data unless the project owner asks for
   that action.

## Project summary

The Human Aging Atlas is a searchable, source-traceable reference for human
aging evidence across six areas:

- Genomics
- Epigenomics
- Transcriptomics
- Proteomics
- Metabolomics
- Pathways

The current release publishes genes, CpG sites, proteins, metabolites, and
pathways. It preserves the source and evidence type behind each record. It does
not combine all observations into a universal evidence score. It does not
claim causality, clinical actionability, direct regulation, or physical
interaction unless the source record directly supports that relationship.

The release is a static website. The browser downloads a compact search index
and loads detailed records from JSON chunks only when a user opens an entity.
There is no runtime database, API, user account, or server-side computation.
This design makes the current release fast and deployable through GitHub Pages.

The longer-term architecture may use normalized Parquet tables, PostgreSQL,
and an API. That future backend should reproduce the current entity and
relationship contracts rather than changing their scientific meaning.

## Scientific interpretation rules

These rules are non-negotiable unless the scientific team formally changes the
scope:

1. Only human aging evidence is published.
2. Evidence types remain distinct. A gene can have genomic, epigenomic,
   transcriptomic, or proteomic support, but those labels are not equivalent.
3. CpG-to-gene annotation identifies the gene named by the source. It does not
   prove that the CpG regulates the gene.
4. Gene, protein, and metabolite pathway links require direct human Reactome
   physical-entity mappings.
5. Shared pathway membership is not converted into a gene-protein,
   gene-metabolite, protein-metabolite, or causal relationship.
6. Pathway context is not counted as a separate aging association.
7. A published pathway must have direct support from at least two independent
   retained aging-evidence modalities.
8. The pathway rule is a reproducible prioritization rule. It is not formal
   pathway enrichment, a clinical score, or a measure of causal importance.
9. Missing source fields and absent direct mappings remain absent. They must
   not be filled with generated text or inferred relationships.
10. Scientific descriptions are copied or deterministically cleaned from the
    cited source. LLM-generated scientific prose is not published.
11. Empty sections are omitted from entity pages. Their absence does not prove
    biological absence.
12. No universal importance, causal, or clinical-actionability score is
    assigned.

## Current release counts

The V4 scientific data were generated on 20 August 2026. The September 2026
interface update does not change these scientific counts.

| Entity | Published records | Meaning |
| --- | ---: | --- |
| Human genes | 1,966 | HGNC-normalized union of genes retained from at least one aging-evidence source |
| CpG sites | 984 | Unique sites in the selected 500 cAge and 500 bAge rows after deduplication |
| Proteins | 575 | UniProtKB accessions represented by retained OrganAge features |
| Metabolites | 270 | MetaboAge DB records resolved to ChEBI and supplied with a ChEBI definition |
| Pathways | 1,154 | Human Reactome pathways supported by at least two retained modalities |
| Search records | 4,949 | One compact search record for every published entity |

The complete validator covers 210 JSON files and 21 source checksums. The 210
files comprise the generated data JSON, all entity chunk files, and JSON source
snapshots read by validation.

## Evidence sources and roles

| Area | Aging evidence | Identity or annotation | Role in the Atlas |
| --- | --- | --- | --- |
| Genomics | GenAge; LongevityMap | HGNC; NCBI Gene | Curated human aging genes and qualifying human longevity associations |
| Epigenomics | cAge; bAge | Source CpG annotations; HGNC normalization | Age- and mortality-associated CpG sites and their source-annotated genes |
| Transcriptomics | Human tAge; MSigDB aging UP and DN sets | HGNC | Human gene-expression evidence related to aging |
| Proteomics | OrganAge | UniProtKB | Organ-specific proteomic age-model features and protein identity |
| Metabolomics | MetaboAge DB | ChEBI | Reported age-associated metabolite measurements and chemical identity |
| Pathways | Direct Reactome mappings | Reactome | Human pathway context for retained genes, proteins, and metabolites |

Source links and roles are also stored in `data/collections.json` and rendered
on the Sources page.

## Objective source selection

### GenAge

The build reads the human GenAge source and applies the retained curation list
from the extended Atlas workbook. It publishes 286 HGNC-mapped genes from 307
source rows. Unresolved symbols are not substituted.

### LongevityMap

The build reads 550 LongevityMap rows and applies the retained curation
criteria from the extended Atlas workbook. It retains 252 records across 143
genes. Four retained source rows contain unresolved LOC identifiers and are
recorded in the audit rather than mapped to guessed symbols.

### cAge and bAge

The epigenomic selection uses source-reported P values. It takes the top 500
cAge rows and top 500 bAge rows, using stable source order to resolve ties.
These 1,000 selected rows represent 984 unique CpG sites and 555 unique mapped
genes.

The last selected cAge P value is `3.98e-148`. The last selected bAge P value is
`2.07993008893003e-10`. The release keeps CpGs that lack an approved gene
annotation; it does not create a gene mapping for them.

### Human tAge

The transcriptomic selection ranks the human multi-tissue tAge table by the
source-reported adjusted P value. It traverses source rows until it obtains 500
successfully HGNC-mapped human genes. The build traversed 501 rows because one
row before the cutoff, `Usp32`, could not be resolved through the retained
mapping. The last selected mapped gene is `EXOSC9`, with adjusted P value
`7.46080311385188e-44`.

### MSigDB aging-expression signatures

The release retains `DEMAGALHAES_AGING_UP` and
`DEMAGALHAES_AGING_DN`. The two source pages contain 73 identifiers. Seventy
map to current approved human genes: 54 in the UP set and 16 in the DN set.
Eight overlap with the tAge selection. The union of tAge and MSigDB therefore
contains 562 transcriptomic-evidence genes.

### OrganAge

The release preserves all 611 retained model-feature rows. They represent 571
encoding genes and 575 UniProtKB accessions. Protein pages are published only
for accessions linked to retained OrganAge evidence and supplied with a
source-backed UniProtKB Function annotation or exact recommended protein name.

### MetaboAge DB

Metabolite selection is not an LLM judgment and is not derived from pathway
membership. The build reads the retained MetaboAge DB measurement records,
resolves names to ChEBI, and publishes the 270 resolved metabolites that have a
source-backed ChEBI definition. Pathways are attached afterward through direct
ChEBI-to-Reactome mappings.

### Unified gene index

The gene index is the set union of approved human genes supported by retained
GenAge, LongevityMap, cAge/bAge annotations, human tAge, MSigDB aging
signatures, or OrganAge encoding-gene evidence. After HGNC normalization and
deduplication, the release contains 1,966 genes.

The modality distribution is:

| Retained modality count per gene | Genes |
| ---: | ---: |
| 1 | 1,866 |
| 2 | 97 |
| 3 | 3 |

This distribution describes retained evidence breadth. It is not a ranking of
biological importance.

## Pathway construction

The build reads 2,883 human Reactome pathways and the direct physical-entity
mapping files for NCBI Gene, UniProtKB, and ChEBI identifiers.

For each pathway, modality support is derived as follows:

- Genomics support: at least one directly mapped retained gene with GenAge or
  LongevityMap evidence.
- Epigenomics support: at least one directly mapped retained gene linked by
  source annotation to a selected cAge or bAge CpG.
- Transcriptomics support: at least one directly mapped retained gene with
  human tAge or retained MSigDB evidence.
- Proteomics support: at least one directly mapped retained OrganAge protein.
- Metabolomics support: at least one directly mapped retained MetaboAge
  metabolite.

Of the 2,883 human Reactome pathways, 1,754 have at least one retained
modality. The release publishes 1,154 that have at least two modalities.

| Supporting modalities | Published or evaluated pathways |
| ---: | ---: |
| 1 | 600, evaluated but not published |
| 2 | 485 |
| 3 | 429 |
| 4 | 216 |
| 5 | 24 |

Within the 1,154 published pathways, 982 have genomic support, 775 have
epigenomic support, 818 have transcriptomic support, 503 have proteomic
support, and 163 have metabolomic support. These values overlap because a
pathway can have several modalities.

Direct coverage within the published pathway set is 1,346 genes, 413 proteins,
and 40 metabolites. Entities without a direct mapping to a published pathway
remain in their own evidence collection; no indirect pathway is added.

`MTOR signalling` (`R-HSA-165159`) is an objective validation example. It is
selected without manual insertion because direct retained mappings provide
genomic, epigenomic, and transcriptomic support.

## Reactions decision

Earlier prototypes exposed reaction records from Rhea and Reactome as a
separate searchable entity and as an intermediate connection between proteins,
metabolites, and pathways. The team intentionally removed reaction pages,
reaction navigation, and reaction JSON from the reduced V4 release.

The current release links retained genes, proteins, and metabolites directly to
Reactome pathways using the corresponding direct physical-entity mapping
files. This keeps the user-facing model smaller and avoids implying that a
pathway co-member participates in a specific reaction.

Do not reintroduce reactions casually. A future reaction module would require:

- a defined scientific question;
- stable reaction identifiers;
- directly validated participants;
- readable source pages rather than raw API JSON;
- explicit distinction between participant, catalyst, regulator, and pathway
  membership;
- validation that every published relationship is visible in the cited source.

The current validator rejects reaction chunks in the reduced release.

## Repository map

| Path | Purpose | Edit policy |
| --- | --- | --- |
| `README.md` | Public scientific and technical overview | Update when release behavior, counts, or workflow changes |
| `index.html` | Static application shell and cache-busted asset references | Edit for document metadata or asset-version changes |
| `app.js` | Routing, search, filtering, tables, entity pages, source links, and client state | Edit for interface behavior; preserve scientific labels |
| `styles.css` | Responsive visual system | Edit for layout and styling; test desktop and mobile |
| `assets/atlas-logo.png` | Atlas logo and favicon source | Replace only with approved project artwork |
| `Open Human Aging Atlas.command` | macOS local launcher | Keep path-independent and tied to the current build marker |
| `requirements.txt` | Reproducible Python build dependencies | Change only when build imports change |
| `.github/workflows/deploy-pages.yml` | GitHub Pages deployment | Keep static artifact contents aligned with runtime files |
| `.nojekyll` | Prevents Jekyll processing | Keep in the deployed artifact |
| `.gitignore` | Excludes local caches and server artifacts | Do not use it to hide required release files |
| `build/build_data.py` | Main scientific build and JSON writer | Data-pipeline changes belong here or in loaders |
| `build/v4_gene_sources.py` | HGNC normalization and retained gene/CpG source selection | Preserve objective source rules and audit outputs |
| `build/source_loaders.py` | Reactome, UniProtKB, ChEBI, MetaboAge, and shared loaders | Preserve direct mapping semantics |
| `build/fetch_source_descriptions.py` | Optional NCBI Gene and Reactome snapshot refresh | Makes network calls; review diffs before rebuilding |
| `build/validate_data.py` | Independent release and source-replay validator | Strengthen when adding fields; do not weaken to pass bad data |
| `data/manifest.json` | Schema, release rules, chunk index, counts, and source checksums | Generated; never edit manually |
| `data/search-index.json` | Compact record for every searchable entity | Generated; loaded at startup |
| `data/collections.json` | Evidence modules and source directory | Generated; rendered by Methods and Sources |
| `data/home-summary.json` | Published entity counts | Generated |
| `data/selection-audit.json` | One row per published gene and its source/modalities | Generated |
| `data/source-selection-report.json` | Source-selection and pathway-support counts | Generated; primary audit summary |
| `data/quality-report.json` | Field and description coverage | Generated |
| `data/chunks/*.json` | Detailed entity records in groups of 25 | Generated; loaded on demand |
| `source_snapshots/*.json` | Source-backed description snapshots used by the build | Refresh through the designated script |
| `source_snapshots/*.xlsx` | Retained curation workbook snapshot | Source input; do not edit in place |
| `source_snapshots/msigdb/*.html` | Retained MSigDB source pages | Source input; do not hand-edit |
| `docs/V4_VALIDATION_REPORT.md` | Human-readable scientific validation summary | Update with a scientific release |
| `docs/Human Aging Atlas Complete Project Handoff and Continuation Prompt.md` | This continuation specification | Update after material architecture or workflow changes |
| `docs/Human Aging Atlas Complete Project Handoff and Continuation Prompt.docx` | Rendered handoff for sharing | Regenerate from the canonical Markdown file |
| `docs/build_handoff_docx.py` | Reproducible Markdown-to-Word handoff builder | Requires python-docx and Pandoc |

The data chunk inventory is 79 gene chunks, 40 CpG chunks, 23 protein chunks,
11 metabolite chunks, and 47 pathway chunks. Each chunk contains at most 25
records, keyed by stable entity identifier.

## Runtime architecture

The site uses plain HTML, CSS, and JavaScript. There is no framework build
step. Runtime behavior is controlled by `app.js`.

At startup, `initialize()` loads:

1. `data/manifest.json`
2. `data/collections.json`
3. `data/search-index.json`

The application then parses the URL hash and renders the matching page. Detail
records are loaded only when needed. `loadEntity()` uses the manifest's
`idToChunk` map to locate the entity chunk, fetches it, and stores it in an
in-memory `Map` cache.

The primary routes are:

| Route | Result |
| --- | --- |
| `#/atlas` | Atlas home, connected-evidence diagram, global search, and gene table |
| `#/module/genomics` | Genomic evidence collection |
| `#/module/epigenomics` | CpG evidence collection |
| `#/module/transcriptomics` | Transcriptomic evidence gene collection |
| `#/module/proteomics` | Protein collection |
| `#/module/metabolomics` | Metabolite collection |
| `#/module/pathways` | Prioritized pathway collection and evidence-layer filter |
| `#/gene/{symbol}` | Gene detail page |
| `#/cpg/{cg-id}` | CpG detail page |
| `#/protein/{accession}` | Protein detail page |
| `#/metabolite/{CHEBI-id}` | Metabolite detail page |
| `#/pathway/{Reactome-id}` | Pathway detail page |
| `#/methods` | Scientific selection and interpretation methods |
| `#/sources` | Source directory |

Entity detail pages include a thin search bar, Back control, and Atlas home
link so users are not trapped in a detail view. The left navigation highlights
the current evidence area.

## Search behavior

`data/search-index.json` contains one compact record per published entity. The
global search considers the stable identifier, approved name, description, and
aliases. Exact identifier matches rank before identifier-prefix matches, which
rank before general text matches.

Each search record contains:

- `type`
- `id`
- `name`
- `description`
- `aliases`, when applicable
- `modules`
- `evidenceLayers`
- `chunk`
- compact `details` used by index tables

The full entity record remains in its chunk. Do not place all detail fields in
the search index because that would increase startup size and duplicate the
scientific record.

## Pathway evidence-layer filter

The September 2026 interface update adds a filter to the Pathways module. It is
implemented in `app.js` by `PATHWAY_FILTER_LAYERS`,
`pathwayEvidenceFilter()`, `updatePathwayFilterUi()`, and
`bindPathwayFilter()`.

Behavior:

- The default is `All pathways` and displays all 1,154 published pathways.
- Users can select Genomics, Epigenomics, Transcriptomics, Proteomics, and
  Metabolomics.
- One selected layer shows pathways containing that layer.
- Several selected layers use AND logic: every selected layer must be present.
- Search text and layer filters are combined.
- Counts next to the filter choices are recalculated from the current text
  search result set.
- Changing the filter resets pagination.
- Selecting `All pathways` clears specific layer filters.
- The Supporting modalities table header sorts by modality count; its first
  click sorts from highest to lowest.
- Filter state is client-side session state. It is not stored in the URL and
  does not change scientific JSON.

Validated filter counts without a text search are:

| Selection | Pathways |
| --- | ---: |
| All pathways | 1,154 |
| Genomics | 982 |
| Epigenomics | 775 |
| Transcriptomics | 818 |
| Proteomics | 503 |
| Metabolomics | 163 |
| Genomics and Proteomics | 402 |
| Proteomics and Metabolomics | 82 |

## Entity record contracts

Generated records are JSON objects keyed by entity ID. Fields that are not
supported by the source should be absent or empty according to the established
schema; they must not contain invented placeholders.

### Gene record

Required top-level fields include:

- `id`, `symbol`, `name`, and `entityType`
- `annotation`
- `summary`, `summarySource`, `description`, and `descriptionSource`
- `evidence`
- `coverage`
- `evidenceLayers`
- `connections`
- `provenance`

`annotation` can contain HGNC ID and URL, NCBI Gene ID and URL, approved name,
aliases, previous symbols, chromosome, cytogenetic location, Ensembl Gene ID,
UniProt IDs, locus group, and locus type.

`evidence` can contain:

- `genAgeHuman`: curated GenAge record
- `longevityMap`: retained human longevity-association records
- `epigeneticAge`: selected cAge records linked through source gene annotation
- `epigeneticMortality`: selected bAge records linked through source gene
  annotation
- `transcriptomic`: selected human tAge record
- `msigdb`: retained UP or DN signature records
- `organAge`: retained OrganAge feature records for the encoding gene

`coverage.retainedSources` and `coverage.retainedModalities` summarize only
retained aging evidence. `connections.cpgs`, `connections.proteins`, and
`connections.pathways` point to published entities or direct pathways.

### CpG record

Required fields include:

- `id`, `name`, and `entityType`
- `chromosome`, `position`, and `genomeBuild`
- `description`, `descriptionSource`, and `sourceDescriptions`
- `agingEvidence`
- `geneMappings`
- `url` and `provenance`

Each aging-evidence row identifies cAge or bAge, endpoint, model, effect type,
effect estimate, P value, source sheet, source row, source file URL, and
publication URL. bAge rows can include a source-reported sensitivity analysis.
Gene mappings come only from the source annotation after HGNC normalization.

### Protein record

Required fields include:

- `id` as the UniProtKB accession
- `entryName`, `name`, `geneSymbol`, and `entityType`
- `description` and `descriptionSource`
- `function`, when UniProtKB supplies it
- `functionPubmedIds`, when supplied by UniProtKB
- `organAgeEvidence`
- `pathways`
- `url` and `provenance`

When UniProtKB lacks a Function annotation, the exact recommended protein name
is used as the description and labeled as that source. A protein may have no
published priority pathway; that absence is valid.

### Metabolite record

Required fields include:

- `id` as the ChEBI identifier
- `name` and `entityType`
- `definition`, `description`, and `descriptionSource`
- `synonyms`
- chemical properties when source-available: `formula`, `charge`,
  `averageMass`, and `monoisotopicMass`
- `agingEvidence`
- `pathways`
- `url` and `provenance`

Each MetaboAge evidence row retains the source metabolite name, measurement
value, uncertainty, unit, method, sample, age group, sex or gender field,
source row, publication, and download URL when available. A metabolite can be
published without a pathway if Reactome does not provide a direct mapping to a
published priority pathway.

### Pathway record

Required fields include:

- `id` as the Reactome stable ID
- `name`, `entityType`, `source`, and `species`
- `description` and `descriptionSource`
- `url` and `recordUrl`
- `selectionRule`
- `modalityCount` and `modalitySupport`
- directly mapped `genes`, `proteins`, and `metabolites`
- `provenance`

`modalitySupport` contains one object per supported layer with `key`, `label`,
`memberCount`, and `memberIds`. Gene members also carry the gene's retained
evidence layers. Member links retain mapping source file, source row, source
identifier, physical entity, evidence code, and a readable Reactome browser
URL with the mapped entity selected.

## Description provenance

Descriptions use the following hierarchy:

| Entity | Primary source | Allowed fallback |
| --- | --- | --- |
| Gene | NCBI Gene summary | Exact HGNC approved gene description |
| CpG | Exact cAge or bAge source table title | None generated |
| Protein | UniProtKB Function annotation | Exact UniProtKB recommended protein name |
| Metabolite | ChEBI definition | Record is not published without a definition |
| Pathway | Reactome summation | Exact Reactome pathway name |

The current release has a source-backed description for every published
entity. Coverage details are in `data/quality-report.json`.

## Direct mapping and link semantics

Reactome mapping objects preserve two kinds of URL:

- `pathwayUrl` opens the readable pathway page.
- `browserUrl` or `sourceUrl` opens the Pathway Browser with the directly
  mapped physical entity selected.

The website must not expose raw Reactome ContentService JSON as the primary
verification experience. ContentService is used for ingestion of pathway
summations. User-facing verification links should open readable source pages.

All published links must use HTTPS. Source-derived numerical values are linked
to their source file or source page where the interface supports it.

## Build pipeline

### Running the checked-in release

A clean clone contains everything required to run the current static website.
No Python packages are needed for this step.

```bash
git clone https://github.com/Moqri-Lab/Human-Aging-Atlas.git
cd Human-Aging-Atlas
python3 -m http.server 8000 --bind 127.0.0.1
```

Open `http://127.0.0.1:8000/#/atlas`.

On macOS, `Open Human Aging Atlas.command` provides the same workflow and
selects an available local port.

### Python environment for scientific builds

The build requires Python 3.11 or later because it uses `datetime.UTC` and
modern type syntax.

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
```

The scientific build uses pandas 3.0.3 and openpyxl 3.1.5. The Word handoff
generator also uses python-docx 1.2.0 and requires Pandoc on the system. The
remaining scientific-build imports are from the Python standard library.

### External source bundle

The repository contains the complete generated static release, but it does not
store the approximately gigabyte-scale raw public source bundle. A full
scientific rebuild therefore requires the source files listed in
`data/manifest.json`. The manifest stores repository-neutral relative labels
and SHA256 checksums.

Configure a source bundle without using workstation-specific paths:

```bash
export HAA_SOURCE_ROOT=/path/to/atlas_dataset_downloads/files
export HAA_ORGANAGE_FEATURES=/path/to/organage_features.csv
export HAA_LEGACY_ATLAS_ROOT=/path/to/legacy_atlas
```

`HAA_SOURCE_ROOT` must contain the documented numbered source directories.
`HAA_ORGANAGE_FEATURES` should point to the pinned derived OrganAge feature
table. `HAA_LEGACY_ATLAS_ROOT` is a fallback for that table and for the logo if
the current checkout lacks it. No private credential is required for the
checked-in release.

### Refreshing source descriptions

`build/fetch_source_descriptions.py` refreshes NCBI Gene and Reactome
description snapshots for the current source-selected gene set. It makes live
network calls and should not be run during an interface-only change.

```bash
python build/fetch_source_descriptions.py
```

Review the changed snapshots before building. A source refresh can change
scientific display text even when selection rules are unchanged.

### Building JSON

```bash
python build/build_data.py
```

The build:

1. rebuilds source-defined gene and CpG selections;
2. normalizes approved human genes through HGNC;
3. attaches source-backed gene descriptions;
4. builds direct human Reactome gene mappings;
5. builds UniProtKB protein entities and OrganAge evidence;
6. builds ChEBI metabolite entities and MetaboAge evidence;
7. attaches direct Reactome protein and metabolite mappings;
8. computes pathway modality support;
9. retains pathways with at least two modalities;
10. writes chunked entity JSON, search index, manifest, audit, source report,
    quality report, and home summary.

`build/build_data.py` deletes and recreates the generated `data` directory.
Never run it casually in a working tree with unreviewed generated-data changes.

### Validating

```bash
python build/validate_data.py
```

Validation is independent of the presentation rendering. It rebuilds the
retained source selections and checks:

- valid finite JSON values;
- no published absolute local paths;
- exact entity counts;
- one search record per entity;
- chunk index integrity;
- source checksums;
- source rows and identifiers;
- human-only records;
- required source URLs;
- description provenance;
- gene evidence fields;
- UniProtKB function or exact-name fallback;
- ChEBI definitions;
- direct Reactome mappings;
- pathway modality support and threshold;
- the objective mTOR validation record;
- absence of reaction chunks;
- forbidden unsupported phrases.

The expected successful summary is:

```json
{
  "genes": 1966,
  "cpgs": 984,
  "proteins": 575,
  "metabolites": 270,
  "pathways": 1154,
  "searchRecords": 4949,
  "jsonFiles": 210,
  "sourceChecksums": 21
}
```

If these values change, do not update the expected counts first. Investigate
the source, selection, mapping, and generated-data diff. Update expected counts
only after the scientific change is understood and approved.

## Validation coverage and explicit absences

The current quality report records:

- 723 of 984 CpGs have at least one approved gene mapping.
- 413 of 575 proteins connect directly to a published priority pathway.
- 40 of 270 metabolites connect directly to a published priority pathway.
- 1,346 of 1,966 genes connect directly to a published priority pathway.
- 531 of 575 proteins have a UniProtKB Function annotation.
- 44 proteins use the exact recommended protein name as the documented
  fallback.
- 1,076 pathways use a Reactome summation.
- 78 pathways use the exact Reactome pathway name because a summation is not
  supplied.

These are intentional, source-defined absences. Do not create inferred records
to make every page look equally populated.

## Interface components

### Shared shell

`shell()` constructs the sticky header, top navigation, shared evidence rail,
main content area, and footer. `sharedRail()` highlights the active evidence
area. `compactSearch()` is used in the header. `entityPageSearch()` adds the
thin search control to detail pages. `contextNavigation()` supplies Back and
Atlas home controls.

### Atlas home

`renderAtlas()` renders the title, connected-evidence diagram, global search,
and sortable gene table. The table can show the complete 1,966-gene index. The
connected-evidence diagram is a navigation aid, not a causal model.

### Module pages

`renderModule()` initializes module state and renders a search panel.
`renderModuleResults()` filters, sorts, paginates, and renders the collection.
`moduleTableDefinition()` defines the table columns and row cells for each
evidence area.

### Entity pages

`renderGene()`, `renderCpg()`, `renderProtein()`, `renderMetabolite()`, and
`renderPathway()` render source descriptions and collapsed evidence sections.
Only the source description is open on initial load. Evidence and connection
sections use native HTML `details` elements and remain closed until the user
opens them.

`tableHtml()` provides horizontally scrollable tables and per-table Show more
controls. `detailDisclosure()`, `tableDisclosure()`, and
`groupedDisclosure()` keep disclosure behavior consistent across entity types.

## Styling and responsive behavior

`styles.css` defines a restrained academic interface with a white background,
dark blue-green text, teal interaction accents, and distinct evidence badge
colors. It uses Georgia for display headings and a system sans-serif stack for
interface text.

The primary desktop layout uses a 240-pixel evidence rail and a responsive main
content area. Tables scroll horizontally inside their own wrapper when needed.
At narrower viewports, the header and content stack, and the pathway filter
menu becomes part of the normal document flow so it cannot extend beyond the
screen.

Do not introduce oversized marketing typography, decorative gradients,
floating visual effects, or nested cards. This is a scientific reference, not
a promotional landing page.

## Deployment

GitHub Actions deploys the site from `main` through
`.github/workflows/deploy-pages.yml`.

The workflow:

1. checks out the repository;
2. configures GitHub Pages;
3. creates `_site`;
4. copies `index.html`, `app.js`, `styles.css`, `.nojekyll`, `assets`, and
   `data` into `_site`;
5. uploads the Pages artifact;
6. deploys it.

Build scripts, source snapshots, and documentation remain in the repository
but are not published as website assets.

For an interface change, update the asset cache-buster in `index.html` and
`DATA_VERSION` in `app.js` together. Commit and push only after validation and
browser testing. Then verify the GitHub Actions run and open the live custom
domain with a unique query parameter to avoid a stale browser cache.

## Required checks by change type

### Interface-only change

Run:

```bash
node --check app.js
git diff --check
python3 -m http.server 8000 --bind 127.0.0.1
```

Test the affected flow in a real browser on desktop and mobile. Confirm no
console errors and no page-level horizontal overflow. If rendering code reads
scientific fields differently, also run the full data validator.

### Build-script change without intended data change

Run:

```bash
python3 -m py_compile build/*.py
python build/validate_data.py
git diff --check
```

Do not regenerate `data` unless needed. A portability refactor should not
create scientific JSON changes.

### Scientific data or rule change

1. Record the scientific decision and source.
2. Update the appropriate loader or selection function.
3. Refresh source snapshots only if necessary.
4. Rebuild all JSON.
5. Run the full validator.
6. Compare `data/source-selection-report.json`,
   `data/selection-audit.json`, and `data/quality-report.json` with the prior
   release.
7. Inspect representative records from every affected entity type.
8. Test all module and entity routes in a browser.
9. Update README counts, validation report, manifest expectations, and this
   handoff.
10. Commit generated JSON and code together so the release is internally
    consistent.

## Browser acceptance checklist

Before release, test:

- Atlas home loads with no errors.
- Global search finds an exact stable ID and a name substring.
- The gene table sorts and Show all exposes the complete gene index.
- All six evidence modules load.
- Module search finds exact and partial names.
- The Pathways filter shows correct counts and combines selections with AND
  logic.
- Supporting modalities sorts from high to low on first click.
- A gene page opens and all disclosures start closed.
- A CpG page opens and displays source endpoint statistics.
- A protein page opens and displays OrganAge evidence.
- A metabolite page opens and displays MetaboAge evidence.
- A pathway page opens and displays modality support and direct members.
- Internal entity links open the expected route.
- External source links open readable HTTPS pages.
- Back and Atlas home controls work.
- The left rail highlights the current entity type.
- Methods and Sources render correctly.
- Desktop and mobile widths have no body-level horizontal overflow.
- Dark-mode browser extensions do not invert the protected light interface.

Representative records used in the V4 audit include `TP53`, `cg00010201`,
`O43813`, `CHEBI:13705`, and `R-HSA-68952`. These examples do not replace the
full automated validation.

## Current user-flow audit result

The September 2026 audit covered the Atlas, all six modules, all five entity
types, the pathway filter, pathway sorting, text search, Show more controls,
collapsed disclosures, source links, desktop layout, and a 390-pixel mobile
viewport.

No tested route produced a fatal error, empty application state, console error,
or page-level horizontal overflow. The pathway filter returned the expected
data-derived counts. No scientific JSON was changed for this interface update.

## Safe editing rules

- Check Git status before editing.
- Preserve uncommitted work and unrelated files.
- Use existing functions and CSS conventions before adding abstractions.
- Do not manually patch generated entity JSON.
- Do not hard-code record counts in the interface when they can be derived from
  the manifest or search index.
- Do not add a source field that is almost always empty. Investigate ingestion
  first, then either fix the loader or omit the field.
- Do not replace a missing value with prose such as unknown, insignificant, or
  not reported unless the source explicitly states it.
- Do not turn indirect pathway co-membership into a direct relationship.
- Do not expose raw source API JSON when a readable record page exists.
- Do not remove provenance or verification links to simplify a table.
- Do not modify tests or expected counts solely to make a failing build pass.
- Do not commit large downloaded source files without reviewing repository
  size and source terms.
- Do not commit credentials, tokens, personal data, or local absolute paths.
- Do not reintroduce mouse, rat, macaque, or generic rodent records into this
  human-only release.

## Known limitations

1. The site is static. Search and filtering run in the browser and there is no
   server-side query engine.
2. The full raw source bundle is not stored in the public repository because
   it is large. The checked-in release runs from a clean clone, while a full
   scientific rebuild requires the checksummed source bundle.
3. External websites can change, rate-limit requests, or reorganize pages.
   Source snapshots and checksums protect the release from silent runtime
   changes but do not guarantee permanent URL availability.
4. Pathway selection is based on direct membership and modality breadth, not a
   formal enrichment model.
5. Evidence coverage differs by entity. Sparse direct mapping is preserved
   rather than hidden or expanded through inference.
6. Filter state is not encoded in the URL, so a filtered pathway view cannot
   yet be shared as a reproducible query link.
7. The static data schema is designed to inform a future backend, but no public
   API contract is implemented yet.

## Recommended future backend contract

The current scientific model maps naturally to normalized tables:

- `entities`
- `genes`
- `cpg_sites`
- `proteins`
- `metabolites`
- `pathways`
- `evidence_records`
- `source_records`
- `entity_identifiers`
- `entity_pathway_memberships`
- `cpg_gene_annotations`
- `gene_protein_mappings`
- `publications`
- `data_releases`

Raw and normalized analytical files should be stored as validated Parquet.
PostgreSQL should serve indexed entities and relationships. An API such as
FastAPI can expose stable entity and search endpoints. The frontend can keep
the current route and field semantics while replacing static chunk loading
with API calls.

The backend must retain source-row provenance, checksums, release version,
selection rule, mapping scope, source URL, publication URL, and explicit
absence. It should never compute a direct relationship from pathway
co-membership unless that new relation type is clearly named and approved.

## Troubleshooting

### The page is blank when opened as a file

The browser blocks JSON fetches from `file://`. Start a local HTTP server and
open `http://127.0.0.1:8000/#/atlas`.

### A deployed update looks unchanged

Confirm the latest GitHub Actions Pages workflow succeeded. Check that
`index.html` references the new cache-buster and that `DATA_VERSION` matches.
Open the live URL with a new query parameter or use a private browser window.

### The validator cannot import pandas

Activate the project virtual environment and install `requirements.txt`.

### The validator cannot find source files

Set `HAA_SOURCE_ROOT` and `HAA_ORGANAGE_FEATURES` to a copy of the source
bundle that matches the SHA256 values in `data/manifest.json`.

### A source checksum fails

Do not bypass the check. Confirm the file path, source version, line endings,
and download integrity. If the source was intentionally refreshed, treat that
as a new scientific release and review all resulting diffs.

### A pathway member is not visible by searching the readable pathway page

Open the member's `browserUrl`, which selects the directly mapped physical
entity in the Reactome Pathway Browser. The pathway summation may not list
every member name in visible prose. The mapping must still match the retained
Reactome physical-entity mapping row and pass the validator.

### A source link opens raw JSON

This is a presentation defect. Keep ContentService URLs internal to ingestion
and use the readable Reactome content or Pathway Browser URL for verification.

## Release checklist

1. Confirm the requested scope and whether scientific data should change.
2. Pull `main` and check status.
3. Record baseline validator output.
4. Make the smallest coherent change.
5. Run syntax, formatting, and scientific validation checks.
6. Test desktop and mobile user flows.
7. Review all generated and source-snapshot diffs.
8. Update release metadata and documentation.
9. Commit with a specific message.
10. Push only with authorization.
11. Watch the Pages workflow to completion.
12. Verify the live custom-domain page and the requested feature.

## Final state at this handoff

The public repository contains the complete V4 static release, the source
selection and validation pipeline, generated entity data, source snapshots,
deployment workflow, validation report, and this continuation specification.

The latest interface change adds a data-derived evidence-layer filter to the
Pathways page and makes Supporting modalities sortable by evidence breadth.
The scientific JSON remains unchanged and passes the complete source-replay
validator. The repository also includes an explicit Python dependency file and
repository-neutral environment variables for locating the external scientific
source bundle.

The next contributor should begin from the public `main` branch and preserve
the scientific rules in this document. The fastest way to damage this project
is to make the interface look more complete by filling gaps with inferred
relationships or generated scientific text. The correct approach is to keep
the record smaller, explicit, and verifiable.
