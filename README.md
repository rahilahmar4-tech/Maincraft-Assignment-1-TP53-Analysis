# Human TP53 pipeline

This Python and Biopython project compares human p53 with four model organisms and checks a second human protein sequence against known variants.

## Output

Running `python pipeline.py --replay` prints

```text
Saved summary.md
```

**Mouse and rat passed both filters.** All four alignments had E-values below 1e-5. Only mouse and rat exceeded 60% identity.

### BLASTP results

Species | Accession | Query span | Coverage | E-value | Identity | Similarity | Pass
---|---|---|---|---|---|---|---
Mus musculus | P02340 | 1–393 | 100.0% | 0 | 77.35% | 82.95% | Yes
Rattus norvegicus | P10361 | 1–393 | 100.0% | 0 | 75.43% | 81.39% | Yes
Xenopus laevis | P07193 | 3–393 | 99.5% | 8.56e-124 | 51.25% | 63.25% | No
Danio rerio | P79734 | 87–393 | 78.1% | 6.85e-121 | 57.19% | 67.50% | No

BLASTP 2.16.0+ searched four selected Swiss-Prot proteins. Identity counts exact matches and similarity counts positive-scoring pairs. Both percentages use the full alignment length, including gaps.

### Human variant results

NCBI RefSeq NP_000537.3 and UniProt P04637 matched across all 393 amino acids. GenBank AAA59987.1 differed at two positions. The screen checked 536 dbSNP-linked substitutions at 233 positions.

Position | RefSeq → GenBank | Result
---|---|---
72 | Proline → Arginine (P72R) | Matched [rs1042522](https://www.ncbi.nlm.nih.gov/snp/rs1042522)
76 | Alanine → Glycine (A76G) | No matching substitution in the screened annotations

Protein comparisons alone cannot confirm a DNA genotype. [View the complete variant table in summary.md](summary.md).

## Run the project

Extract the ZIP and open a terminal in the extracted folder. Use Python 3.11 or newer. On Windows, substitute py for python if needed.

    python -m pip install -r requirements.txt
    python pipeline.py --replay

This rebuilds summary.md from the included FASTA, UniProt annotations and BLAST XML without internet or BLAST+. To repeat the alignment, install [NCBI BLAST+](https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/LATEST/) and add its bin folder to PATH.

    blastp -version
    python pipeline.py

To replace the snapshot and repeat the full search, supply your real contact email for NCBI.

    python pipeline.py --refresh your.email@example.com

The refresh uses Bio.Entrez to fetch NCBI Protein records NP_000537.3 and AAA59987.1 and UniProt REST for P04637, P02340, P10361, P07193 and P79734. Data in data/ include UniProt JSON and FASTA from [UniProt](https://www.uniprot.org/) under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Keep a backup before refreshing. Replay requires matching XML and inputs.

BLASTP searches panel.fa with -subject and writes blast.xml. A displayed E-value of zero reflects BLAST reporting precision. The Pass column marks retained matches. This targeted comparison cannot identify homologs beyond the four supplied proteins.

The variant screen compares same-length human records position by position assuming no intervening insertions or deletions. It uses UniProt natural variants with explicit dbSNP cross-references. An rs identifier can have multiple alternate residues. Absence of an annotation does not establish novelty. No patient DNA was analysed.
