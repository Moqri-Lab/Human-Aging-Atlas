"""Download the public files that select_aging_pathways.py and make_tables.py read, into refs/ and atlas/.

Run first:  python -I download_inputs.py   (Python 3, no other packages)
A file already in refs/ or atlas/ is kept, so a rerun uses the same version. Delete a file to download its
current version. Each download adds a line to SOURCES.tsv in its folder: file name, URL, date and SHA-256 checksum.
"""
import gzip
import hashlib
import json
import re
import urllib.request
from datetime import date
from pathlib import Path

FOLDER = Path(__file__).resolve().parents[1]  # the deliverable folder (reports/Nov-2026), one level up
REFS = FOLDER / "refs"                  # public reference files
ATLAS = FOLDER / "atlas"                # Human Aging Atlas Q2 release


def fetch(path, url, keep=None):
    """Download url to path, unless path exists, and log it in SOURCES.tsv.
    keep: None saves the whole download. A function saves only the lines it returns, for example
    human_reactome keeps the human rows of a Reactome file."""
    if path.exists():
        return
    print(f"downloading {path.name}")  # path.name: UniProt2Reactome.tsv
    request = urllib.request.Request(url, headers={"User-Agent": "FAST-Q3"})  # Reactome refuses Python's default
    with urllib.request.urlopen(request, timeout=600) as web:  # stop after 600 s without data
        if keep is None:
            data = web.read()  # the whole file, unchanged (a .gz file stays zipped)
        else:
            # line by line, so a large file never sits in memory whole
            if url.endswith(".gz"):
                lines = gzip.open(web, "rt", encoding="utf-8")  # unzip while reading
            else:
                lines = (line.decode("utf-8") for line in web)  # bytes -> text
            kept = []
            for line in lines:
                text = keep(line)  # a human Reactome row, or None to drop the line
                if text:
                    kept.append(text)
            data = "".join(kept).encode("utf-8")  # bytes, for saving and the checksum
    path.parent.mkdir(exist_ok=True)  # create refs/ or atlas/ if missing
    path.write_bytes(data)
    # one line in SOURCES.tsv: file name, URL, date and SHA-256 checksum
    with open(path.parent / "SOURCES.tsv", "a", encoding="utf-8") as log:
        log.write(f"{path.name}\t{url}\t{date.today()}\t{hashlib.sha256(data).hexdigest()}\n")


def human_reactome(line):
    """Reactome line -> "ID<tab>pathway" for human rows, None for other species."""
    f = line.rstrip("\n").split("\t")
    return f"{f[0]}\t{f[1]}\n" if len(f) > 5 and f[5] == "Homo sapiens" else None


def human_pathway_name(line):
    """Reactome pathway line -> "pathway<tab>name" for human pathways, None for other species."""
    f = line.rstrip("\n").split("\t")
    return f"{f[0]}\t{f[1]}\n" if len(f) > 2 and f[2] == "Homo sapiens" else None


def transcript_start(line):
    """GENCODE line -> chromosome, start, strand, gene ID, name and type of a transcript, None otherwise."""
    f = line.split("\t")
    if len(f) < 9 or f[2] != "transcript":
        return None
    attributes = dict(re.findall(r'(\w+) "([^"]*)"', f[8]))
    start = f[3] if f[6] == "+" else f[4]  # on the - strand, a transcript starts at its end
    return "\t".join([f[0], start, f[6], attributes["gene_id"], attributes["gene_name"],
                      attributes["gene_type"]]) + "\n"


MODEL_TAXA = {"NCBITaxon:6239", "NCBITaxon:7227", "NCBITaxon:10090", "NCBITaxon:559292"}  # worm, fly, mouse, yeast


def best_human_ortholog(line):
    """Alliance line -> "taxon<tab>model gene<tab>human gene" for a best human ortholog (worm daf-2 -> IGF1R)."""
    f = line.rstrip("\n").split("\t")
    best = len(f) > 12 and f[2] in MODEL_TAXA and f[6] == "NCBITaxon:9606" and f[11] == "Yes"  # f[11]: IsBestScore
    return f"{f[2]}\t{f[1]}\t{f[5]}\n" if best else None


REACTOME = "https://reactome.org/download/current/"
CHEBI = "https://ftp.ebi.ac.uk/pub/databases/chebi/flat_files/"
UNICHEM = "https://ftp.ebi.ac.uk/pub/databases/chembl/UniChem/data/wholeSourceMapping/src_id7/"
# name in refs/ -> (URL, keep function)
DOWNLOADS = {
    # Reactome pathways and the genes, proteins and metabolites in them
    "UniProt2Reactome.tsv": (REACTOME + "UniProt2Reactome_All_Levels.txt", human_reactome),
    "NCBI2Reactome.tsv": (REACTOME + "NCBI2Reactome_All_Levels.txt", human_reactome),
    "ChEBI2Reactome.tsv": (REACTOME + "ChEBI2Reactome_All_Levels.txt", human_reactome),
    "ReactomePathways.tsv": (REACTOME + "ReactomePathways.txt", human_pathway_name),
    # gene, protein and metabolite names and IDs
    "hgnc_complete_set.txt": ("https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/"
                              "hgnc_complete_set.txt", None),
    "uniprot_human_names.tsv": ("https://rest.uniprot.org/uniprotkb/stream?compressed=false&format=tsv"
                                "&fields=accession%2Cid%2Cprotein_name%2Cgene_primary%2Creviewed"
                                "&query=%28organism_id%3A9606%29", None),
    "database_accession.tsv.gz": (CHEBI + "database_accession.tsv.gz", None),
    "relation.tsv.gz": (CHEBI + "relation.tsv.gz", None),
    "secondary_ids.tsv.gz": (CHEBI + "secondary_ids.tsv.gz", None),
    "unichem_pubchem.txt.gz": (UNICHEM + "src7src22.txt.gz", None),
    "unichem_hmdb.txt.gz": (UNICHEM + "src7src18.txt.gz", None),
    "refmet.json": ("https://www.metabolomicsworkbench.org/rest/refmet/all_ids", None),
    # transcript starts, for the gene of a CpG
    "gencode_v41_tss.tsv": ("https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_41/"
                            "gencode.v41.annotation.gtf.gz", transcript_start),
    # GenAge aging genes of model organisms, and their human orthologs
    "models_genes.zip": ("https://genomics.senescence.info/genes/models_genes.zip", None),
    "model_to_human.tsv": ("https://fms.alliancegenome.org/download/ORTHOLOGY-ALLIANCE_COMBINED.tsv.gz",
                           best_human_ortholog),
}
for file, (url, keep) in DOWNLOADS.items():
    fetch(REFS / file, url, keep)

# Human Aging Atlas Q2 release, whose manifest lists the chunk files
ATLAS_URL = "https://raw.githubusercontent.com/Moqri-Lab/Human-Aging-Atlas/main/data/"
fetch(ATLAS / "manifest.json", ATLAS_URL + "manifest.json")
entities = json.loads((ATLAS / "manifest.json").read_text(encoding="utf-8"))["entities"]
for entity in ("gene", "protein", "cpg", "metabolite"):
    for chunk in entities[entity]["chunks"]:
        fetch(ATLAS / chunk, ATLAS_URL + "chunks/" + chunk)
print("refs/ and atlas/ are complete")
