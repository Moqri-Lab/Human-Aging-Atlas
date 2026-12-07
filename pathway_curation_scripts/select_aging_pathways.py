"""Select the aging pathways for the Q3 tables, from Reactome pathways of 10 to 200 genes.

Run after download_inputs.py:  python -I select_aging_pathways.py   (Python 3 with numpy and SciPy, about 10 s)
The script repeats the October 21, 2026 selection of analyte_mapping/reference.py with its settings and seed.
Two settings change: the smallest pathway size (10 genes in place of 5), and the rule of two sources, which now
counts HAGR and MSigDB as one source. The script writes aging_pathways_10_200.csv, which make_tables.py reads.

Sections:
  1. Settings      sizes, test settings and the source of each Atlas study
  2. Reactome      pathways (all levels) with their genes and metabolites
  3. Sources       the aging genes and metabolites that each source names
  4. Test          curated genes in a pathway against random gene sets matched on hub status
  5. Two sources   pathways with members from two or more sources
  6. Select        rank, merge near-copies and keep FDR below 0.1
  7. Write         the aging pathways, strongest first
"""
import csv
import gzip
import io
import json
import zipfile
from collections import defaultdict
from pathlib import Path

import numpy as np
from scipy.sparse import csr_matrix
from scipy.stats import false_discovery_control, hypergeom

# ---------------------------------------------------------------- 1. Settings
FOLDER = Path(__file__).resolve().parents[1]  # the deliverable folder (reports/Nov-2026), one level up
REFS = FOLDER / "refs"                  # public reference files from download_inputs.py (see refs/SOURCES.tsv)
ATLAS = FOLDER / "atlas"                # Human Aging Atlas Q2 release (see atlas/SOURCES.tsv)
SMALLEST, LARGEST = 10, 200             # genes per tested pathway (October 21 run: 5 to 200)
RUNS = 20000                            # random gene sets
MIN_GROUP = 100                         # genes per hub group at least
SEED = 20261021                         # seed of the October 21 run
JACCARD = 0.7                           # shared genes at which a pathway merges into a higher-ranked one
MAX_FDR = 0.1                           # aging pathways have an FDR below 0.1
# Atlas study -> source in the rule of two sources. HAGR (GenAge, LongevityMap) and MSigDB count as one source,
# because the de Magalhães group curates both (the October 21 run counted them apart).
SOURCE_OF = {"GenAge": "HAGR or MSigDB", "LongevityMap": "HAGR or MSigDB", "MSigDB": "HAGR or MSigDB",
             "cAge": "cAge and bAge", "bAge": "cAge and bAge", "tAge": "tAge", "OrganAge": "OrganAge"}
CURATED = "HAGR or MSigDB"              # the source whose genes rank the pathways
# GenAge organism -> taxon in the Alliance orthologs
TAXON = {"Caenorhabditis elegans": "NCBITaxon:6239", "Drosophila melanogaster": "NCBITaxon:7227",
         "Mus musculus": "NCBITaxon:10090", "Saccharomyces cerevisiae": "NCBITaxon:559292"}
OUT = FOLDER / f"aging_pathways_{SMALLEST}_{LARGEST}.csv"


# ---------------------------------------------------------------- 2. Reactome
def rows(path):
    """Rows of a TSV file (gzipped or not) as dictionaries."""
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8", newline="") as f:
        yield from csv.DictReader(f, delimiter="\t")


def reactome(file):
    """Pathway -> the Entrez or ChEBI IDs that a Reactome file in refs/ lists for it."""
    members_of = defaultdict(set)
    for line in (REFS / file).read_text(encoding="utf-8").splitlines():
        molecule, pathway = line.split("\t")[:2]
        if molecule.isdigit():  # human pathways also list viral genes (MN908947.3), which have no Entrez ID
            members_of[pathway].add(molecule)
    return members_of


genes_of = reactome("NCBI2Reactome.tsv")    # R-HSA-5628897 (TP53 Regulates Metabolic Genes) -> 84 Entrez IDs
chebis_of = reactome("ChEBI2Reactome.tsv")  # pathway -> ChEBI IDs
names = {}                                  # R-HSA-5628897 -> TP53 Regulates Metabolic Genes
for line in (REFS / "ReactomePathways.tsv").read_text(encoding="utf-8").splitlines():
    pathway, name = line.split("\t")[:2]
    names[pathway] = name
universe = set().union(*genes_of.values())  # 11,766 genes in Reactome pathways
tested = sorted(p for p in genes_of if SMALLEST <= len(genes_of[p]) <= LARGEST)  # 1,677 pathways


# ---------------------------------------------------------------- 3. Sources
# HGNC: symbol -> Entrez ID ("SOD2" -> "6648"), and an old or alias symbol that points to one gene only
entrez_of = {}
older = defaultdict(set)  # old or alias symbol -> Entrez IDs
for r in rows(REFS / "hgnc_complete_set.txt"):
    entrez = r["entrez_id"].strip()
    if not entrez:  # 780 genes have no Entrez ID
        continue
    entrez_of[r["symbol"].upper()] = entrez
    for alias in (r["prev_symbol"] + "|" + r["alias_symbol"]).split("|"):
        if alias:
            older[alias.strip().upper()].add(entrez)
for alias, genes in older.items():
    if alias not in entrez_of and len(genes) == 1:  # the Atlas gene IPP -> Entrez ID 3652 (KLHL27)
        entrez_of[alias] = next(iter(genes))


def atlas(entity):
    """All Atlas records of one entity type (gene or metabolite)."""
    records = {}
    for path in ATLAS.glob(f"{entity}-*.json"):
        records.update(json.loads(path.read_text(encoding="utf-8")))
    return records


# Atlas genes: the studies that name a gene, as sources
members = defaultdict(set)  # source -> Entrez IDs, or ChEBI IDs for MetaboAge
for symbol, record in atlas("gene").items():
    entrez = entrez_of.get(symbol.strip().upper())
    if not entrez:
        continue
    for layer in record.get("evidenceLayers", []):
        for study in layer.get("sources", []):
            members[SOURCE_OF[study]].add(entrez)  # GenAge -> HAGR or MSigDB

# HAGR also names the human orthologs of its worm, fly, mouse and yeast aging genes (worm daf-2 -> IGF1R, INSRR)
human_of = defaultdict(set)  # (taxon, model gene) -> human symbols, the Alliance best orthologs
for line in (REFS / "model_to_human.tsv").read_text(encoding="utf-8").splitlines():
    taxon, model_gene, human = line.split("\t")
    human_of[taxon, model_gene.upper()].add(human)
with zipfile.ZipFile(REFS / "models_genes.zip") as archive:
    genage = archive.read("genage_models.csv").decode("latin-1")  # GenAge model organisms: 2,205 genes
for r in csv.DictReader(io.StringIO(genage)):
    taxon = TAXON.get(r["organism"])
    for human in human_of.get((taxon, r["symbol"].upper()), ()):
        entrez = entrez_of.get(human.strip().upper())
        if entrez:
            members[CURATED].add(entrez)

# MetaboAge: the forms of the Atlas metabolites that Reactome lists (ChEBI 30769, citric acid -> 16947, citrate)
FORMS = defaultdict(set)  # tautomers (11) and conjugate acids and bases (6, 7), both ways
for r in rows(REFS / "relation.tsv.gz"):
    if r["relation_type_id"] in ("6", "7", "11"):
        FORMS[r["init_id"]].add(r["final_id"])
        FORMS[r["final_id"]].add(r["init_id"])
metabolites = {chebi_id.replace("CHEBI:", "") for chebi_id in atlas("metabolite")}  # 270 metabolites
for _ in range(3):  # citric acid takes three links to reach citrate
    metabolites |= {f for c in metabolites for f in FORMS[c]}
members["MetaboAge"] = metabolites & set().union(*chebis_of.values())  # the forms that Reactome lists
curated = members[CURATED] & universe  # 1,572 curated genes


# ---------------------------------------------------------------- 4. Test
# One row per tested pathway and one column per gene, with 1 where the pathway holds the gene
genes = sorted(universe)
column = {g: i for i, g in enumerate(genes)}  # Entrez ID -> its column
pairs = [(row, column[g]) for row, p in enumerate(tested) for g in genes_of[p]]
pathway_rows, gene_columns = zip(*pairs)
matrix = csr_matrix((np.ones(len(pairs)), (pathway_rows, gene_columns)), shape=(len(tested), len(genes)))

# Hub status: the tested pathways that hold a gene (TP53: 83), in groups 1, 2, 3, 4-5, 6-7, 8-11 and so on
degree = np.asarray(matrix.sum(axis=0)).ravel()
group = np.where(degree > 0, np.floor(2 * np.log2(np.maximum(degree, 1))) + 1, 0).astype(int)  # 0: no pathway
# Merge the groups of the most connected genes, from the top down, until a group holds 100 genes
merged, pending = {}, []
labels = sorted(set(group.tolist()), reverse=True)
for label in labels:
    pending.append(label)
    if np.isin(group, pending).sum() >= MIN_GROUP or label == labels[-1]:
        for old in pending:
            merged[old] = label
        pending = []
group = np.array([merged[g] for g in group])

# A random gene set takes from each hub group as many genes as the curated genes have there
curated_mark = np.zeros(len(genes))
curated_mark[[column[g] for g in curated]] = 1
observed = matrix @ curated_mark  # curated genes per pathway: R-HSA-5628897 -> 34
draws = []                        # (genes of a hub group, curated genes in the group)
for label in np.unique(group):
    candidates = np.flatnonzero(group == label)
    count = int(curated_mark[group == label].sum())
    if count:
        draws.append((candidates, count))
rng = np.random.default_rng(SEED)
at_least = np.zeros(len(tested))  # random sets that reach the curated count
total = np.zeros(len(tested))     # sum of the random counts
random_set = np.zeros(len(genes))
for _ in range(RUNS):
    random_set[:] = 0
    for candidates, count in draws:
        random_set[rng.choice(candidates, count, replace=False)] = 1
    counts = matrix @ random_set
    at_least += counts >= observed
    total += counts
expected = total / RUNS                    # random-set mean: R-HSA-5628897 -> 19.5
matched_p = (at_least + 1) / (RUNS + 1)    # the smallest P is 1/20,001
fdr = dict(zip(tested, false_discovery_control(matched_p, method="bh")))
p_value = dict(zip(tested, matched_p))


# ---------------------------------------------------------------- 5. Two sources
# A pathway needs members from two or more sources, and two or more members in all
eligible = []
for p in tested:
    named = set()     # sources with a member in the pathway: R-HSA-5628897 -> 5 sources
    distinct = set()  # members of all sources
    for source, ids in members.items():
        if source == "MetaboAge":
            found = ids & chebis_of[p]
        else:
            found = ids & genes_of[p]
        if found:
            named.add(source)
            distinct |= found
    if len(named) >= 2 and len(distinct) >= 2:
        eligible.append(p)


# ---------------------------------------------------------------- 6. Select
# The size-only hypergeometric P value breaks ties between equal FDRs
classic = {}
for p in tested:
    found = len(genes_of[p] & curated)
    if found:
        classic[p] = hypergeom.sf(found - 1, len(universe), len(curated), len(genes_of[p]))
    else:
        classic[p] = 1.0
ranked = sorted(eligible, key=lambda p: (fdr[p], p_value[p], classic[p], p))  # strongest first

# A pathway merges into a higher-ranked kept pathway when the two share 70% of their combined genes
kept = []
for p in ranked:
    near_copy = False
    for other in kept:
        smaller = min(len(genes_of[p]), len(genes_of[other]))
        larger = max(len(genes_of[p]), len(genes_of[other]))
        if smaller < JACCARD * larger:  # too different in size to share 70%
            continue
        shared = len(genes_of[p] & genes_of[other])
        combined = len(genes_of[p] | genes_of[other])
        if shared / combined >= JACCARD:
            near_copy = True
            break
    if not near_copy:
        kept.append(p)
aging = [p for p in kept if fdr[p] < MAX_FDR]


# ---------------------------------------------------------------- 7. Write
row_of = {p: i for i, p in enumerate(tested)}  # pathway -> its row in the test arrays
with open(OUT, "w", encoding="utf-8", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["rank", "pathway_id", "pathway_name", "fdr", "observed_expected", "genes"])
    for rank, p in enumerate(aging, 1):
        ratio = observed[row_of[p]] / expected[row_of[p]]  # curated genes over the random-set mean
        writer.writerow([rank, p, names[p], f"{fdr[p]:.3g}", f"{ratio:.2f}", len(genes_of[p])])
print(f"tested {len(tested):,}, eligible {len(eligible):,}, merged {len(kept):,}, aging {len(aging)} -> {OUT.name}")
