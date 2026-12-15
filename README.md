# DNA Sequence Analyzer

A small Python tool that takes a **FASTA file**, a **FASTA URL**, or a **raw DNA sequence** and reports:

- **Composition** — length, A/T/C/G counts, GC content, purines/pyrimidines, ambiguous bases
- **Potential attributes** — mRNA transcript (T→U), reverse complement, melting temperature, molecular weight, and the longest open reading frame (ORF) with its translated protein

## Usage

```bash
# From a FASTA file
python dna_analyzer.py gene.fasta

# From a URL (e.g. NCBI nucleotide records)
python dna_analyzer.py "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NM_000518.5&rettype=fasta"

# From a raw sequence
python dna_analyzer.py "ATGCGATACGCTTGA"

# From stdin
echo "ATGCGATACGCTTGA" | python dna_analyzer.py
```

## Example output

Verified run on the real human beta-globin mRNA (NCBI `NM_000518.5`, 628 bp):

```
============================================================
 DNA SEQUENCE ANALYSIS
============================================================
Header:      NM_000518.5 Homo sapiens hemoglobin subunit beta (HBB), mRNA
Length:      628 bp

 Composition:
  A:    139 ( 22.1%)   T:    167 ( 26.6%)
  C:    157 ( 25.0%)   G:    165 ( 26.3%)
  GC content:  51.3%
  Purines (A+G): 304   Pyrimidines (C+T): 324
  Ambiguous (N): 0

 Potential attributes:
  mRNA (5'->3'):  ACAUUUGCUUCUGACACAACUGUGUUCACUAGCAACCUCAAACAGACACCAUGGUGCAUC...  (628 nt)
  Reverse comp.:  TTGCAATGAAAATAAATGTTTTTTATTAGGCAGAATCCAGATGCTCAAGGCCCTTCATAA...
  Melting temp:   84.9 C (approx)
  Mol. weight:    ~193,997 g/mol (ssDNA, approx)
  Longest ORF:    frame +3, 147 aa, nt 51-494
    Protein:      MVHLTPEEKSAVTALWGKVNVDEVGGEALGRLLVVYPWTQRFFESFGDLSTPDAVMGNPK...
============================================================
```

The 147-aa ORF and translated protein match the known human beta-globin sequence.

## How it works

- **mRNA**: the input is assumed to be the coding (sense) strand, so transcription is `T → U`.
- **Reverse complement**: for when you have the template strand instead.
- **Melting temperature**: Wallace rule for oligos < 14 nt, standard formula otherwise (approximation).
- **ORF**: scans all three forward frames for `ATG` start → first in-frame stop (`TAA`/`TAG`/`TGA`), reports the longest, and translates it with the standard genetic code.

## Tests

```bash
pip install pytest
pytest
```

## Roadmap

- [ ] Reverse-complement / template-strand input mode
- [ ] Six-frame translation (both strands)
- [ ] Restriction enzyme cut-site finder
- [ ] CLI flag to output FASTA of the mRNA / protein
