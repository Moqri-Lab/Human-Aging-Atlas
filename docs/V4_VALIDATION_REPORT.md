# Human Aging Atlas V4 Release Validation Report

**Validation date:** 2026-08-20

**Release type:** Q2 source-traceable static reference
**Schema:** 12

## Release definition

V4 is built from source-defined aging evidence. It does not rank a fixed demo
panel. The gene index is the HGNC-normalized union of genes retained from
GenAge, LongevityMap, cAge, bAge, tAge, MSigDB aging-expression signatures,
and OrganAge. Pathways are published only when direct human Reactome mappings
connect the pathway to at least two retained aging-evidence modalities.

## Published records

| Entity | Published records | Validation result |
| --- | ---: | --- |
| Human genes | 1,966 | Exact match to independently rebuilt source union |
| CpG sites | 984 | Exact match to 500 cAge and 500 bAge selected rows after deduplication |
| Proteins | 575 | Exact match to retained OrganAge UniProt accessions |
| Metabolites | 270 | Exact match to retained MetaboAge records resolved to ChEBI |
| Candidate pathways | 1,154 | Exact match to Reactome pathways with at least two retained modalities |
| Search records | 4,949 | One record for every published entity |

## Source-selection replay

- GenAge: 286 HGNC-mapped genes retained from the curated selection.
- LongevityMap: 252 retained records covering 143 genes. Four retained source
  rows use unresolved LOC identifiers and are reported in the selection audit;
  no replacement symbols were inferred.
- Epigenomics: 500 cAge rows and 500 bAge rows were selected by the
  source-reported P value with stable source order for ties. They represent 984
  unique CpG sites and 555 approved genes.
- tAge: 501 ranked source rows were traversed to obtain exactly 500 successfully
  mapped human genes. One row before the cutoff (`Usp32`) could not be resolved
  through the retained one-to-one MGI-to-HGNC mapping and was not substituted.
- MSigDB: 73 source gene identifiers were read from the two retained UP/DN
  signatures; 70 map to current approved human genes. Eight overlap the tAge
  selection, producing 562 unique transcriptomic-evidence genes.
- OrganAge: all 611 retained model-feature rows were preserved, representing
  571 encoding genes and 575 UniProt accessions.
- MetaboAge: all 270 retained, ChEBI-resolved metabolites were preserved.

## Completeness and explicit absences

Every published entity has a source-backed description. Gene descriptions use
752 NCBI Gene summaries and 1,214 exact HGNC approved descriptions. Protein
descriptions use 531 UniProtKB Function annotations and 44 exact recommended
protein names where a Function annotation is absent. Reactome supplies 1,076
pathway summations; 78 pathways use the exact Reactome pathway name because no
summation is available.

Source-defined missing relationships remain absent:

- 723 of 984 CpG sites have an approved mapped gene; 261 do not. No gene was
  fabricated for those sites.
- 413 of 575 proteins connect directly to a published priority pathway; 162 do
  not.
- 40 of 270 metabolites connect directly to a published priority pathway; 230
  do not.
- 1,346 of 1,966 genes connect directly to a published priority pathway.

These are not missing website records. They are absent direct mappings under
the retained source and pathway rules.

## Pathway replay

The independent audit evaluated all 2,883 human Reactome pathways. Of these,
1,754 have at least one retained modality and 1,154 satisfy the publication
rule of at least two modalities.

| Number of supporting modalities | Pathways |
| ---: | ---: |
| 2 | 485 |
| 3 | 429 |
| 4 | 216 |
| 5 | 24 |

The mTOR signaling pathway (`R-HSA-165159`) appears without manual insertion.
Its retained direct support is Genomics (`AKT1`, `MTOR`), Epigenomics (`RPTOR`),
and Transcriptomics (`RHEB`, `RRAGC`).

## JSON and relationship checks

The strict validator passed 210 JSON files, 4,949 search records, and 21 source
checksums. It independently rebuilt all expected identifiers and compared each
published source row, description, relationship, evidence layer, pathway
member, and modality count. It also rejected non-finite values, local paths,
unsupported relationship wording, non-human published records, missing chunk
targets, and unexpected source domains.

Across the generated JSON, 96,173 URL references resolve to 17,057 distinct
external URLs. All pass scheme, domain, and source-template validation.
Representative live pages were opened for Reactome, NCBI Gene, GenAge,
UniProtKB, and ChEBI. Download endpoints and sites that restrict automated page
retrieval were validated against their checksummed local source snapshots and
the exact published URL template.

## Website checks

The static application passed JavaScript syntax validation and browser testing
at desktop and mobile viewports. Tests covered the Atlas, all six evidence
modules, all five entity page types, Methods, Sources, search, evidence sorting,
`Show all`, disclosure panels, active left-navigation state, and cross-entity
links. The Atlas displayed all 1,966 genes after `Show all`. No tested route
produced a browser error, console warning, or page-level horizontal overflow.

## Reproduce

```bash
python3 build/build_data.py
python3 build/validate_data.py
python3 -m http.server 8795 --bind 127.0.0.1
```

The local site is then available at `http://127.0.0.1:8795/#/atlas`.
