# GenAge review build for [PR #5](https://github.com/Moqri-Lab/Human-Aging-Atlas/pull/5)

This branch contains the candidate Atlas data built from `7bbc611`. The published release remains on `main`. All 21 source checksums match the baseline manifest. The source bundle is excluded.

- [Selection audit](../data/selection-audit.json)
- [Gene chunks](../data/chunks/) (gene-000.json through gene-079.json)
- [Before and after for the 21 genes](GenAge_21_before_after.csv)
- [Manifest](../data/manifest.json) and [source selection report](../data/source-selection-report.json)

The comparison uses the checked-in data at the PR head as its baseline. All 286 pre-existing GenAge records were unchanged. Eighteen genes gained pages. HTRA2, NFE2L1 and SERPINE1 gained GenAge attribution and retained their prior evidence. SERPINE1 still has one modality, genomics. All 21 pages rendered with GenAge evidence in a local browser test.

Two additional pathways meet the Atlas publication rule, R-HSA-204626 and R-HSA-3295583. No previously published genes or pathways were lost.

The original validator stops at the old gene and pathway counts. Only those two expected counts changed on this branch. With the release inputs available, `python build/validate_data.py` passed for 1,984 genes, 984 CpG sites, 575 proteins, 270 metabolites, 1,156 pathways and 4,969 search records.
