INPUTS                        pathway_curation_scripts/         OUTPUTS

internet (public files)  -->  1. download_inputs.py        -->  refs/ and atlas/
refs/ + atlas/           -->  2. select_aging_pathways.py  -->  aging_pathways_10_200.csv (108 pathways)
analyte_manifests/       -->  3. make_tables.py            -->  tables/ (6 tables, one row per assay ID)
  + refs/ + atlas/ + the 108

Run the three scripts in order from the folder that holds pathway_curation_scripts/.
  python -I pathway_curation_scripts/download_inputs.py
  python -I pathway_curation_scripts/select_aging_pathways.py
  python -I pathway_curation_scripts/make_tables.py path/to/analyte_manifests

The scripts need Python 3.9 or later, numpy, SciPy 1.11 or later and openpyxl.
download_inputs.py skips files that are already in refs/ and atlas/.