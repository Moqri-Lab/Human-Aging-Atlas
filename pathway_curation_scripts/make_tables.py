"""Make the six Q3 tables for Columbia: one CSV per assay platform, one row per assay ID.

Run after download_inputs.py and select_aging_pathways.py:
      python -I make_tables.py [folder of Columbia's manifests]   (Python 3 with openpyxl)
Without a folder, the script reads analyte_manifests/ in the FAST folder.

Sections:
  1. Settings              paths, the aging pathways, the CpG window and the evidence columns
  2. Load reference files  Reactome, aging pathways, HGNC, UniProt, ChEBI, RefMet and GENCODE
  3. Load Atlas evidence   aging evidence by gene, protein, aptamer, CpG and ChEBI ID
  4. Add columns           the new columns of one protein, metabolite or CpG
  5. Read manifests        read each analyte of a platform and add its columns
  6. Write tables          one CSV per platform in tables/

New columns:
  identified_by    proteins: UniProt ID, gene, or no UniProt entry or gene
  molecule_name    UniProt name, RefMet name, or CpG ID
  molecule_id      UniProt ID, ChEBI ID, or CpG position
  pathways_by      proteins: UniProt ID, gene, or no Reactome pathway for UniProt ID or gene
  linked_genes     proteins and CpGs: the genes that link to Reactome, blank if none link
  linked_chebi     metabolites: the ChEBI IDs that link to Reactome, blank if none link
  linked_pathways  all Reactome pathways of the linking IDs
  aging_pathways   the linked pathways among the 108 aging pathways (AGING_PATHWAYS)
  evidence columns aging evidence from the Atlas sources
  note             why nothing links, and the notes in ASSAY_NOTES
"""
import csv
import gzip
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

import openpyxl

# ---------------------------------------------------------------- 1. Settings
FOLDER = Path(__file__).resolve().parents[1]  # the deliverable folder (reports/Nov-2026), one level up
FAST = FOLDER.parents[1]                # the FAST folder, two levels up
REFS = FOLDER / "refs"                  # public reference files from download_inputs.py (see refs/SOURCES.tsv)
ATLAS = FOLDER / "atlas"                # Human Aging Atlas Q2 release (see atlas/SOURCES.tsv)
MANIFESTS = FAST / "analyte_manifests"  # Columbia's assay lists (read only)
if len(sys.argv) > 1:                   # or the folder named in the command: python -I make_tables.py ~/manifests
    MANIFESTS = Path(sys.argv[1])
AGING_PATHWAYS = FOLDER / "aging_pathways_10_200.csv"  # from select_aging_pathways.py, pathways of 10 to 200 genes
WINDOW = 1500                          # a CpG takes the nearest protein-coding transcript start within 1,500 bases
MANIFEST = {  # manifest file of each platform
    "olink": "Proteomics/Olink/Olink Explore HT_Assay list (1).xlsx",
    "somascan": "Proteomics/Somascan/SomaScan_11K_Protein_List.csv",
    "metabolon": "Metabolomics/Metabolon/Ann.csv",
    "indipharm": "Metabolomics/IndiPharm/IndiPharm_metabolite_List.csv",
    "epicv2": "DNAm/EPICv2/EPIC-8v2-0_A2.csv",
    "epicxtra": "DNAm/EPIC-Xtra/XTRACoRSIV1_SS_20156551_A1 (1).csv",
}
# Evidence columns of each table type (in a CpG table, the gene columns describe the CpG's gene)
GENE_COLUMNS = ["GenAge_human", "LongevityMap", "MSigDB_deMagalhaes2009", "tAge_Tyshkovskiy2026"]
EVIDENCE_COLUMNS = {
    "protein": ["OrganAge_Oh2023"] + GENE_COLUMNS,
    "metabolite": ["MetaboAge_DB"],
    "cpg": ["cAge_Bernabeu2023", "bAge_Bernabeu2023"] + GENE_COLUMNS,
}
# Olink rows that name a peptide in place of a protein: name -> (UniProt ID, gene)
OLINK_FIXES = {"NT-proBNP": ("P16860", "NPPB")}  # OID44822 measures a piece of proBNP
# Notes for single assays: assay ID -> note
ASSAY_NOTES = {
    "OID41980": "HGNC now lists TXNRD3NB as a previous symbol of TXNRD3, but the assay measures another protein "
                "(Q6F5E7), so no gene is linked",
}


# ---------------------------------------------------------------- 2. Load reference files
def rows(path, delimiter=","):
    """Rows of a CSV or TSV file (gzipped or not) as dictionaries."""
    opener = gzip.open if path.name.endswith(".gz") else open
    with opener(path, "rt", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f, delimiter=delimiter)


# Reactome: ID -> pathways, for UniProt, NCBI (Entrez) and ChEBI IDs
PATHWAYS = {"UniProt": defaultdict(set), "NCBI": defaultdict(set), "ChEBI": defaultdict(set)}
for id_type, pathways in PATHWAYS.items():
    for line in (REFS / f"{id_type}2Reactome.tsv").read_text(encoding="utf-8").splitlines():
        molecule, pathway = line.split("\t")[:2]
        pathways[molecule.split("-")[0]].add(pathway)  # UniProt P04179-2 -> P04179

# The 108 aging pathways: pathway ID -> rank (1 is the strongest)
AGING_RANK = {r["pathway_id"]: int(r["rank"]) for r in rows(AGING_PATHWAYS)}

# HGNC gene lookups (examples from the SOD2 row)
ENTREZ_TO_SYMBOL = {}                 # Entrez ID "6648" -> symbol "SOD2"
SYMBOL_TO_ENTREZ = {}                 # symbol "SOD2" -> Entrez ID "6648"
UNIPROT_TO_ENTREZ = defaultdict(set)  # UniProt ID "P04179" -> Entrez IDs {"6648"}
ENSEMBL_TO_ENTREZ = defaultdict(set)  # Ensembl ID "ENSG00000291237" -> Entrez IDs {"6648"}
PROTEIN_CODING = set()                # Entrez IDs of protein-coding genes: "6648" (SOD2)
for r in rows(REFS / "hgnc_complete_set.txt", "\t"):
    entrez = r["entrez_id"]
    if not entrez:  # 780 genes have no Entrez ID
        continue
    if r["locus_group"] == "protein-coding gene":  # 19,298 genes; pseudogenes and RNA genes stay out
        PROTEIN_CODING.add(entrez)
    ENTREZ_TO_SYMBOL[entrez] = r["symbol"]
    SYMBOL_TO_ENTREZ[r["symbol"].upper()] = entrez
    for uniprot_id in r["uniprot_ids"].split("|"):  # AKAP7: UniProt IDs "O43687|Q9P0M2" -> O43687, Q9P0M2
        if uniprot_id:
            UNIPROT_TO_ENTREZ[uniprot_id].add(entrez)  # protein (UniProt ID) -> gene (Entrez ID): O43687 -> {9465}
    if r["ensembl_gene_id"]:
        ENSEMBL_TO_ENTREZ[r["ensembl_gene_id"]].add(entrez)

# UniProt: the recommended name (the text before " (" or " [Cleaved into:"), and the reviewed entries
NAME, REVIEWED = {}, set()
for r in rows(REFS / "uniprot_human_names.tsv", "\t"):
    protein_names = r["Protein names"]  # UniProt P43320: "Beta-crystallin B2 (Beta-B2 crystallin) (Beta-crystallin Bp)"
    NAME[r["Entry"]] = re.split(r" \(| \[(?:Cleaved into|Includes):", protein_names)[0]  # -> "Beta-crystallin B2"
    if r["Reviewed"] == "reviewed":
        REVIEWED.add(r["Entry"])

# ChEBI: (source, ID) -> ChEBI numbers, for HMDB, KEGG, CAS and ChemSpider IDs
CHEBI_OF = defaultdict(set)
CHEBI_SOURCE = {"35": "HMDB", "45": "KEGG", "46": "KEGG", "19": "ChemSpider"}  # ChEBI's source numbers
for r in rows(REFS / "database_accession.tsv.gz", "\t"):
    source = "CAS" if r["type"] == "CAS" else CHEBI_SOURCE.get(r["source_id"])  # None: a source no manifest uses
    if source:
        CHEBI_OF[source, r["accession_number"].strip()].add(r["compound_id"])
# UniChem adds PubChem and HMDB IDs (PubChem 311 -> ChEBI 30769, citric acid)
for source, file in (("PubChem", "unichem_pubchem.txt.gz"), ("HMDB", "unichem_hmdb.txt.gz")):
    for r in rows(REFS / file, "\t"):
        chebi, other = r.values()  # ChEBI "CHEBI:46272", PubChem "3393379"
        CHEBI_OF[source, other].add(chebi.replace("CHEBI:", ""))
# Old ChEBI ID -> current ChEBI ID
PRIMARY = {r["secondary_id"]: r["compound_id"] for r in rows(REFS / "secondary_ids.tsv.gz", "\t")}

# ChEBI forms: tautomers (11) and conjugate acids and bases (6, 7), both ways
FORMS = defaultdict(set)
for r in rows(REFS / "relation.tsv.gz", "\t"):
    if r["relation_type_id"] in ("6", "7", "11"):
        FORMS[r["init_id"]].add(r["final_id"])
        FORMS[r["final_id"]].add(r["init_id"])


def with_forms(chebi_ids):
    """The ChEBI IDs and their forms up to three links away (citric acid takes three to reach citrate)."""
    found = set(chebi_ids)
    for _ in range(3):
        found |= {f for c in found for f in FORMS[c]}
    return found


def hmdb7(value):
    """Old five-digit HMDB IDs get the current seven digits (HMDB00641 -> HMDB0000641)."""
    match = re.fullmatch(r"HMDB(\d+)", value.strip())
    return f"HMDB{int(match.group(1)):07d}" if match else ""


# RefMet: names by ChEBI, HMDB, KEGG or PubChem ID, and by exact name
REFMET = defaultdict(set)
for entry in json.loads((REFS / "refmet.json").read_text(encoding="utf-8")).values():
    for source, field in (("ChEBI", "chebi_id"), ("HMDB", "hmdb_id"), ("KEGG", "kegg_id"), ("PubChem", "pubchem_cid")):
        value = str(entry.get(field) or "").strip()
        if value:
            REFMET[source, hmdb7(value) if source == "HMDB" else value].add(entry["name"])
    REFMET["name", entry["name"].lower()].add(entry["name"])

# GENCODE v41: (chromosome, transcript start) -> Entrez ID of a protein-coding gene, because a CpG reaches Reactome
# only through the protein of its gene. A shared start goes to the first gene in A-Z order.
LEFT_OUT = re.compile(r"^(LINC|MIR)|-(AS\d*|DT)$")  # left out as in the Moqri lab's code
GENE_AT = {}
for line in (REFS / "gencode_v41_tss.tsv").read_text(encoding="utf-8").splitlines():
    chrom, start, _, gene_id, name = line.split("\t")[:5]  # _ is the strand (not needed)
    if LEFT_OUT.search(name):
        continue
    # the Ensembl ID's gene (the lowest if several), else the name's gene (SOD2)
    genes = sorted(ENSEMBL_TO_ENTREZ.get(gene_id.split(".")[0], ()), key=int)  # drop the version (.19)
    gene = genes[0] if genes else SYMBOL_TO_ENTREZ.get(name.upper())
    if gene not in PROTEIN_CODING:  # no gene, or a pseudogene or RNA gene (DDX11L1)
        continue
    site = (chrom.removeprefix("chr"), int(start))  # (chromosome "6", start 159693241)
    if site not in GENE_AT or ENTREZ_TO_SYMBOL[gene] < ENTREZ_TO_SYMBOL[GENE_AT[site]]:
        GENE_AT[site] = gene
BINS = defaultdict(list)  # (chromosome, start // WINDOW) -> transcript starts
for chrom, start in GENE_AT:
    BINS[chrom, start // WINDOW].append(start)


def nearest_gene(chrom, position):
    """Entrez ID of the nearest transcript start within WINDOW bases, or None (CpG cg06185909 -> gene CRMP1)."""
    b = position // WINDOW  # only this bin and its two neighbours can hold a start that close
    near = []  # (distance, start)
    for k in (b - 1, b, b + 1):
        for start in BINS.get((chrom, k), []):
            if abs(position - start) <= WINDOW:
                near.append((abs(position - start), start))
    if not near:
        return None
    return GENE_AT[chrom, min(near)[1]]  # the nearest, and on a tie the lower position


# ---------------------------------------------------------------- 3. Load Atlas evidence
# EVIDENCE: (kind, ID) -> {column: text}, with kind gene, protein, aptamer, cpg or chebi
def atlas(entity):
    """All Atlas records of one entity type (gene, protein, cpg or metabolite)."""
    records = {}
    for path in ATLAS.glob(f"{entity}-*.json"):
        records.update(json.loads(path.read_text(encoding="utf-8")))
    return records.items()


EVIDENCE = defaultdict(dict)

# Genes: GenAge, LongevityMap, MSigDB and tAge, each cell naming the gene
for symbol, record in atlas("gene"):
    cells = EVIDENCE["gene", record.get("annotation", {}).get("humanEntrezId")]
    sources = record.get("evidence", {})
    if "genAgeHuman" in sources:
        cells["GenAge_human"] = symbol
    if "longevityMap" in sources:
        reports = sources["longevityMap"]
        significant = sum(x.get("association") == "significant" for x in reports)
        cells["LongevityMap"] = f"{symbol} ({significant} of {len(reports)} reports significant)"
    if "msigdb" in sources:
        sets = ", ".join(sorted({x.get("sourceSet", "") for x in sources["msigdb"]}))
        cells["MSigDB_deMagalhaes2009"] = f"{symbol} ({sets})"
    if "transcriptomic" in sources:
        signs = {x.get("direction") for x in sources["transcriptomic"]}
        if signs == {"Positive"}:
            direction = "up"
        elif signs == {"Negative"}:
            direction = "down"
        else:
            direction = "mixed"
        cells["tAge_Tyshkovskiy2026"] = f"{symbol} ({direction} with age)"
# Proteins: OrganAge (Oh et al. 2023), by aptamer and by UniProt ID
for accession, record in atlas("protein"):
    for x in record.get("organAgeEvidence", []):
        text = f"{x['organ']}, weight {x['meanNonzeroCoefficient']:+.3f}, SomaScan {x['seqId']}"
        EVIDENCE["aptamer", x["seqId"]]["OrganAge_Oh2023"] = text
        cells = EVIDENCE["protein", accession]  # a protein collects all its aptamers
        if "OrganAge_Oh2023" in cells:
            cells["OrganAge_Oh2023"] += "; " + text
        else:
            cells["OrganAge_Oh2023"] = text
# CpGs: cAge (age) and bAge (mortality) of Bernabeu et al. 2023
for cpg_id, record in atlas("cpg"):
    cells = EVIDENCE["cpg", cpg_id]
    for x in record["agingEvidence"]:
        if x["source"] == "cAge":
            cells["cAge_Bernabeu2023"] = f"beta {x['beta']:+.3f}, P {x['pValue']['display']}"
        if x["source"] == "bAge":
            cells["bAge_Bernabeu2023"] = f"hazard ratio {x['hazardRatio']:.3f}, P {x['pValue']['display']}"
# Metabolites: MetaboAge DB records and their PubMed IDs
for chebi_id, record in atlas("metabolite"):
    entries = record["agingEvidence"]
    pmids = sorted({str(x["pmid"]) for x in entries if x.get("pmid")})
    EVIDENCE["chebi", chebi_id.replace("CHEBI:", "")]["MetaboAge_DB"] = \
        f"{len(entries)} records (PMID {', '.join(pmids)})"


# ---------------------------------------------------------------- 4. Add columns
# protein(), metabolite() and cpg() add their own columns, then add_shared_columns() the rest.
def in_reactome(id_type, ids):
    """The IDs that Reactome lists, and their pathways (UniProt P04179 -> 24 pathways)."""
    hits = [i for i in ids if i in PATHWAYS[id_type]]
    pathways = set()
    for i in hits:
        pathways |= PATHWAYS[id_type][i]
    return hits, pathways


def add_shared_columns(analyte, pathways, evidence_keys, omic, why):
    """Add linked_pathways, aging_pathways, the evidence columns and the note.
    evidence_keys: the analyte's EVIDENCE keys, such as ("gene", "6648"). why: the note when nothing links."""
    analyte["linked_pathways"] = ", ".join(sorted(pathways))
    analyte["aging_pathways"] = ", ".join(sorted(pathways & AGING_RANK.keys(), key=AGING_RANK.get))  # strongest first
    for column in EVIDENCE_COLUMNS[omic]:
        texts = [EVIDENCE[k][column] for k in evidence_keys if column in EVIDENCE.get(k, {})]
        analyte[column] = "; ".join(dict.fromkeys(texts))  # each text once
    notes = ["" if pathways else why, ASSAY_NOTES.get(analyte["assay_id"], "")]  # why, then ASSAY_NOTES
    analyte["note"] = "; ".join(n for n in notes if n)
    return analyte


def protein(analyte, accessions, genes, seq_id=None, name=""):
    """Add the columns of one protein assay (Olink or SomaScan). The arguments, for Olink OID45263 (SOD2):
    accessions  the protein's UniProt IDs: ["P04179"]
    genes       the Entrez IDs of its genes that HGNC has: ["6648"]
    seq_id      the SomaScan aptamer: None (Olink has none)
    name        the manifest's protein name: Superoxide dismutase [Mn], mitochondrial"""
    accessions = sorted({a.split("-")[0] for a in accessions if a})  # UniProt P04179-2 -> P04179
    reviewed = [a for a in accessions if a in REVIEWED]
    shown = reviewed or accessions  # only the reviewed IDs, or all IDs if none is reviewed
    listed = [a for a in shown if a in NAME]  # still in UniProt (Q96M66 is not)
    if genes:
        genes = sorted(set(genes), key=int)  # the manifest's genes: OID45263 -> Entrez ["6648"] (SOD2)
    else:  # no manifest gene in HGNC (89 assays), so the genes of the UniProt IDs: OID40078 (old symbol C2orf83)
        uniprot_genes = set()
        for a in shown:
            uniprot_genes |= UNIPROT_TO_ENTREZ.get(a, set())  # its genes, if any: UniProt Q53S99 -> Entrez {"56918"}
        genes = sorted(uniprot_genes, key=int)  # -> Entrez ["56918"] (SLC19A4P)

    if listed:
        analyte["identified_by"] = "UniProt ID"
    elif genes:
        analyte["identified_by"] = "gene"
    else:
        analyte["identified_by"] = "no UniProt entry or gene"
    uniprot_names = dict.fromkeys(NAME[a] for a in listed)  # each name once
    analyte["molecule_name"] = " | ".join(uniprot_names) or name  # else the manifest's name (UniProt Q96M66)
    analyte["molecule_id"] = ", ".join(shown)

    # pathways by UniProt ID, else by gene (OID41314 -> gene IFNA1)
    hits, pathways = in_reactome("UniProt", accessions)
    if hits:
        analyte["pathways_by"] = "UniProt ID"
        # the genes of the linking UniProt IDs (P04179 -> SOD2), else the protein's genes (SomaScan 15637-38)
        linked = sorted({g for a in hits for g in UNIPROT_TO_ENTREZ.get(a, ())}, key=int) or genes
    else:
        hits, pathways = in_reactome("NCBI", genes)
        analyte["pathways_by"] = "gene" if hits else "no Reactome pathway for UniProt ID or gene"
        linked = hits  # the genes that link (OID41314 -> IFNA1), none when nothing links (OID40001)
    analyte["linked_genes"] = ", ".join(ENTREZ_TO_SYMBOL[g] for g in linked)  # a list of genes, as Columbia asked

    # evidence by aptamer (SomaScan) or protein (Olink), and by gene
    keys = [("aptamer", seq_id)] if seq_id else [("protein", a) for a in shown]
    keys += [("gene", g) for g in genes]
    return add_shared_columns(analyte, pathways, keys, "protein", "")


def metabolite(analyte, manifest_ids, name):
    """Add the columns of one metabolite (Metabolon or IndiPharm).
    manifest_ids: (source, ID) pairs in the order tried, such as ("HMDB", "HMDB0000094")."""
    chebis = [{PRIMARY.get(c, c) for c in CHEBI_OF[i]} for i in manifest_ids]  # ChEBI entries of each ID
    # the first ID that reaches Reactome, else the first with a ChEBI entry
    chebi = set()
    for c in chebis:
        if with_forms(c) & PATHWAYS["ChEBI"].keys():
            chebi = c
            break
    if not chebi:
        chebi = next((c for c in chebis if c), set())
    forms = sorted(with_forms(chebi), key=int)

    # RefMet name by manifest ID, then by ChEBI ID, then by name
    refmet_keys = [i for i in manifest_ids if i[0] in ("HMDB", "KEGG", "PubChem")]
    refmet_keys += [("ChEBI", c) for c in forms]
    refmet_keys += [("name", name.lower())]
    names = next((REFMET[k] for k in refmet_keys if REFMET.get(k)), [])  # the first key RefMet knows
    analyte["molecule_name"] = " | ".join(sorted(names))
    analyte["molecule_id"] = ", ".join(f"CHEBI:{c}" for c in sorted(chebi, key=int))

    hits, pathways = in_reactome("ChEBI", forms)  # Metabolon 1564 -> ChEBI 16947 (citrate)
    analyte["linked_chebi"] = ", ".join(f"CHEBI:{c}" for c in hits)  # metabolites link by ChEBI ID, not by gene
    if not manifest_ids:
        why = "no identifier"
    elif not chebi:
        why = "no ChEBI entry for the manifest IDs"
    else:
        why = "no Reactome pathway"
    return add_shared_columns(analyte, pathways, [("chebi", c) for c in forms], "metabolite", why)


def cpg(analyte):
    """Add the columns of one methylation probe (EPICv2 or EPIC-Xtra)."""
    chrom = analyte["CHR"].removeprefix("chr")      # 4 (GENCODE writes chr4)
    position = int(float(analyte["MAPINFO"] or 0))  # "5891976.0" -> 5891976, empty -> 0
    placed = position != 0 and chrom not in ("", "0")
    methylation = analyte["Probe_Type"] in ("cg", "ch")  # rs and nv probes target sequence variants
    gene = nearest_gene(chrom, position) if placed and methylation else None
    analyte["molecule_name"] = analyte["Name"]
    analyte["molecule_id"] = f"chr{chrom}:{position}" if placed else ""
    _, pathways = in_reactome("NCBI", [gene] if gene else [])  # the gene's pathways
    analyte["linked_genes"] = ENTREZ_TO_SYMBOL[gene] if pathways else ""  # blank when the gene has no pathway
    if not methylation:
        why = "not a methylation probe"
    elif not placed:
        why = "no position"
    elif not gene:
        why = f"no transcript start within {WINDOW:,} bases"
    else:
        why = "no Reactome pathway"
    return add_shared_columns(analyte, pathways, [("cpg", analyte["Name"]), ("gene", gene)], "cpg", why)


# ---------------------------------------------------------------- 5. Read manifests
def manifest_columns(row, columns):
    """The manifest columns that go into the table, without surrounding spaces."""
    return {c: (row[c] or "").strip() for c in columns}


def clean(value):
    """The cell's ID, or "" for an empty, "." or "NA" cell."""
    value = (value or "").strip()
    return "" if value in (".", "NA") else value


def present_ids(pairs):
    """The (source, ID) pairs that hold an ID."""
    return [(source, clean(value)) for source, value in pairs if clean(value)]


CAS = re.compile(r"\b\d{2,7}-\d{2}-\d\b")  # a CAS number (77-92-9)


def olink():
    """Olink Explore HT: one assay per row, below a title block."""
    sheet = openpyxl.load_workbook(MANIFESTS / MANIFEST["olink"], read_only=True).worksheets[0]
    table = list(sheet.iter_rows(values_only=True))
    header = next(i for i, r in enumerate(table) if r[0] == "Olink ID*")  # the header row's number
    for r in table[header + 1:]:
        if not r[0]:  # no Olink ID, no assay
            continue
        olink_id, uniprot, protein_name, gene_name = (str(v or "") for v in r[:4])  # OID45263, P04179, ..., SOD2
        analyte = {"assay_id": olink_id, "UniProt ID": uniprot, "Protein name": protein_name, "Gene name": gene_name}
        if uniprot in OLINK_FIXES:  # NT-proBNP -> UniProt P16860, gene NPPB
            uniprot, gene_name = OLINK_FIXES[uniprot]
        symbols = gene_name.upper().split("_")  # IFNA1_IFNA13 -> IFNA1, IFNA13
        genes = [SYMBOL_TO_ENTREZ[s] for s in symbols if s in SYMBOL_TO_ENTREZ]  # -> Entrez 3439, 3447
        yield protein(analyte, uniprot.split("_"), genes, name=protein_name)


def somascan():
    """SomaScan 11K: one row per SeqId and UniProt ID, so the IDs are grouped by SeqId."""
    found = {}  # SeqId -> (UniProt IDs, Entrez IDs)
    for r in rows(MANIFESTS / MANIFEST["somascan"]):
        accessions, genes = found.setdefault(r["PROBEID"], (set(), set()))
        if clean(r["UNIPROT"]):
            accessions.add(clean(r["UNIPROT"]))
        if clean(r["ENTREZID"]):
            genes.add(clean(r["ENTREZID"]))
    for seq_id, (accessions, genes) in sorted(found.items()):
        analyte = {"assay_id": seq_id, "UNIPROT": ", ".join(sorted(accessions)), "ENTREZID": ", ".join(sorted(genes))}
        # keep the Entrez IDs that HGNC has, as olink() does: 18192-69 drops 100533997 (MAGEA10-MAGEA5 readthrough)
        hgnc_genes = {g for g in genes if g in ENTREZ_TO_SYMBOL}
        yield protein(analyte, accessions, hgnc_genes, seq_id)


def metabolon():
    """Metabolon: one compound per COMP_ID. Unnamed compounds ("X - 12345") have no IDs."""
    for r in rows(MANIFESTS / MANIFEST["metabolon"]):
        analyte = {"assay_id": r["COMP_ID"]}
        analyte.update(manifest_columns(r, ["chemical_name", "TYPE", "HMDB", "KEGG", "PUBCHEM", "CAS", "CHEMSPIDER"]))
        pairs = []  # the IDs in the order tried
        if r["TYPE"] != "UNNAMED":
            pairs.append(("HMDB", hmdb7(r["HMDB"])))
            pairs += [("KEGG", k) for k in r["KEGG"].split(",")]
            pairs.append(("PubChem", r["PUBCHEM"]))
            pairs += [("CAS", c) for c in CAS.findall(r["CAS"])]
            pairs.append(("ChemSpider", r["CHEMSPIDER"]))
        yield metabolite(analyte, present_ids(pairs), r["chemical_name"].rstrip("*").strip())


def indipharm():
    """IndiPharm: the list has no ID column, so the row number serves as the assay ID."""
    for number, r in enumerate(rows(MANIFESTS / MANIFEST["indipharm"]), 1):
        analyte = {"assay_id": f"row{number:04d}"}  # row0001
        analyte.update(manifest_columns(r, ["PRIMARY_NAME", "KEGG ID_CSID", "PC_CID", "CAS ID"]))
        # drop spaces and notes: "C02918 (1-METHYLNICOTINAMIDE)" -> "C02918"
        first = re.sub(r"\s+|\(.*\)", "", r["KEGG ID_CSID"] or "")
        cid = re.sub(r"\s+|\(.*\)", "", r["PC_CID"] or "")
        cas = CAS.findall(r["CAS ID"] or "")
        # a KEGG (C03557), PubChem (CID1267861) or ChemSpider (CSID28992) ID
        pairs = [("KEGG", first if re.fullmatch(r"C\d{5}", first) else ""),
                 ("PubChem", first[3:] if first.startswith("CID") else ""),
                 ("PubChem", cid if cid.isdigit() else ""),
                 ("CAS", cas[0] if cas else ""),
                 ("ChemSpider", first[4:] if first.startswith("CSID") else "")]
        name = "" if analyte["PRIMARY_NAME"] == "NA" else analyte["PRIMARY_NAME"]
        yield metabolite(analyte, present_ids(pairs), name)


def epic(platform, id_column):
    """EPICv2 or EPIC-Xtra: one probe per row. Control probes are left out."""
    with open(MANIFESTS / MANIFEST[platform], encoding="utf-8") as f:
        header = next(line for line in f if line.startswith(id_column + ","))  # EPICv2 has a block above it
        for r in csv.DictReader(f, fieldnames=header.strip().split(",")):
            if r[id_column].startswith("[Controls]"):  # EPICv2: the [Controls] section ends the probes
                break
            if not r["Probe_Type"]:  # EPIC-Xtra: control rows have no probe type
                continue
            analyte = {"assay_id": r[id_column]}
            analyte.update(manifest_columns(r, ["Name", "Probe_Type", "CHR", "MAPINFO"]))
            yield cpg(analyte)


# ---------------------------------------------------------------- 6. Write tables
def write(platform, analytes):
    """Write one platform's analytes to tables/ (gzipped for the EPIC arrays, about a million rows each)."""
    (FOLDER / "tables").mkdir(exist_ok=True)
    if platform.startswith("epic"):
        path, opener = FOLDER / "tables" / f"{platform}.csv.gz", gzip.open
    else:
        path, opener = FOLDER / "tables" / f"{platform}.csv", open
    with opener(path, "wt", encoding="utf-8", newline="") as f:
        for count, analyte in enumerate(analytes, 1):
            if count == 1:  # the first analyte gives the column names
                writer = csv.DictWriter(f, fieldnames=list(analyte))
                writer.writeheader()
            writer.writerow(analyte)
    print(f"{platform:10s} {count:,} rows -> {path.name}")


if __name__ == "__main__":
    write("olink", olink())
    write("somascan", somascan())
    write("metabolon", metabolon())
    write("indipharm", indipharm())
    write("epicv2", epic("epicv2", "IlmnID"))
    write("epicxtra", epic("epicxtra", "Probe_ID"))
