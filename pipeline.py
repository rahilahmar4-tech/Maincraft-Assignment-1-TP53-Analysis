"""Human p53 comparison. Run from the project folder."""
import argparse, json, re, subprocess
from pathlib import Path
from urllib.request import urlopen
from Bio import Entrez, SeqIO
from Bio.Seq import Seq
from Bio.Blast import NCBIXML

D = Path("data")
MODELS = ["P02340", "P10361", "P07193", "P79734"]
NCBI = {"ncbi": "NP_000537.3", "genbank": "AAA59987.1"}

def download(email):
    Entrez.email = email
    D.mkdir(exist_ok=True)
    for name, acc in NCBI.items():
        with Entrez.efetch(db="protein", id=acc, rettype="fasta", retmode="text") as h:
            (D / (name+".fa")).write_text(h.read())
    for key in ["P04637", *MODELS, "p53"]:
        endpoint = "P04637.json" if key=="p53" else key+".fasta"
        with urlopen("https://rest.uniprot.org/uniprotkb/"+endpoint, timeout=60) as h:
            (D / ("p53.json" if key=="p53" else key+".fa")).write_bytes(h.read())

def passes(e, identity):
    return e < 1e-5 and identity > 60

def variants(features, seq):
    for f in features:
        if f["type"] != "Natural variant":
            continue
        change = f.get("alternativeSequence", {})
        ref = change.get("originalSequence", "")
        pos = f["location"]["start"].get("value")
        if len(ref)!=1 or not pos or pos!=f["location"]["end"].get("value"):
            continue
        if seq[pos-1]!=ref:
            raise ValueError(f"Variant reference mismatch at {pos}")
        for x in f.get("featureCrossReferences", []):
            if x["database"]=="dbSNP" and re.fullmatch(r"rs\d+", x["id"]):
                for alt in change.get("alternativeSequences", []):
                    if len(alt)==1:
                        yield pos, ref, alt, x["id"]

def run(replay):
    records = {k: SeqIO.read(D/(k+".fa"), "fasta") for k in [*NCBI,"P04637",*MODELS]}
    for k,r in records.items():
        if r.id != NCBI.get(k) and not r.id.startswith("sp|"+k+"|"):
            raise ValueError(f"Unexpected accession for {k}")
    meta = json.loads((D/"p53.json").read_bytes())
    q = records["ncbi"].seq
    if not q == records["P04637"].seq == Seq(meta["sequence"]["value"]):
        raise ValueError("Human references disagree")
    g = records["genbank"].seq
    if len(g)!=len(q):
        raise ValueError("GenBank record needs realignment")
    sites = sorted(set(variants(meta["features"], q)))
    differences = [f"{a}{i}{b}" for i,(a,b) in enumerate(zip(q,g),1) if a!=b]
    SeqIO.write([records[k] for k in MODELS], "panel.fa", "fasta")
    if not replay:
        subprocess.run(["blastp","-query","data/ncbi.fa","-subject","panel.fa",
                        "-outfmt","5","-out","blast.xml"],check=True)
    with open("blast.xml") as h:
        result = NCBIXML.read(h)
    lines = ["# Human p53 | Comparative protein analysis","",
             f"NCBI RefSeq NP_000537.3 and UniProt P04637 agree across all {len(q)} residues.",
             "GenBank AAA59987.1 differences relative to RefSeq are "+(", ".join(differences) or "none")+".","",
             "## Model organisms","",
             f"{result.version} searched four selected Swiss-Prot p53 sequences. E-values apply only to this panel. "
             "The best HSP per subject is ranked by lowest E-value then highest bit score. "
             "Identity and similarity use identical and positive-scoring pairs respectively, divided by alignment length including gaps. "
             "Coverage uses the query span. Pass requires E-value < 1e-5 and identity > 60% before rounding.","",
             "Species | Accession | Query span | Coverage | E-value | Identity | Similarity | Pass",
             "---|---|---|---|---|---|---|---"]
    seen = set()
    for hit in result.alignments:
        key = next(k for k in MODELS if k in hit.title)
        seen.add(key)
        h = min(hit.hsps,key=lambda x:(x.expect,-x.bits))
        if str(q[h.query_start-1:h.query_end])!=h.query.replace("-",""):
            raise ValueError("XML query mismatch")
        identity = 100*h.identities/h.align_length
        similarity = 100*h.positives/h.align_length
        coverage = 100*(h.query_end-h.query_start+1)/len(q)
        species = records[key].description.split(" OS=")[1].split(" OX=")[0]
        lines.append(f"{species} | {key} | {h.query_start}–{h.query_end} | {coverage:.1f}% | {h.expect:.3g} | {identity:.2f}% | {similarity:.2f}% | {'Yes' if passes(h.expect,identity) else 'No'}")
    for k in sorted(set(MODELS)-seen):
        lines.append(f"— | {k} | No hit | — | — | — | — | No")
    lines += ["","## Known variant screen","",
              f"UniProt P04637 lists {len(sites)} distinct dbSNP-linked substitutions at {len(set(s[0] for s in sites))} positions. "
              "Positions are one-based. A match means the GenBank protein has the annotated alternate residue. "
              "Protein sequences alone cannot establish a nucleotide allele, genotype, or clinical effect. Synonymous changes are outside this screen.","",
              "Position | Change | dbSNP | AAA59987.1 residue | Alternate match",
              "---|---|---|---|---"]
    for p,a,b,rs in sites:
        lines.append(f"{p} | {a}{p}{b} | [{rs}](https://www.ncbi.nlm.nih.gov/snp/{rs}) | {g[p-1]} | {'Yes' if g[p-1]==b else 'No'}")
    Path("summary.md").write_text("\n".join(lines)+"\n",encoding="utf8")

if __name__=="__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--refresh",metavar="EMAIL",help="Download current records and run blastp")
    mode.add_argument("--replay",action="store_true",help="Reuse included XML without BLAST+")
    args = parser.parse_args()
    if args.refresh:
        download(args.refresh)
    run(args.replay)
    print("Saved summary.md")
