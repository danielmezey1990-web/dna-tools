#!/usr/bin/env python3
"""
DNA Sequence Analyzer
=====================

Read a FASTA file, a FASTA URL, or a raw DNA sequence and report:

  - nucleotide composition (length, A/T/C/G counts, GC content,
    purines/pyrimidines, ambiguous bases)
  - potential attributes (mRNA transcript, reverse complement,
    melting temperature, molecular weight, longest open reading frame
    with translated protein)

Usage:
    python dna_analyzer.py <file.fasta>
    python dna_analyzer.py <https://.../sequence.fasta>
    python dna_analyzer.py "ATGCGATACGCTTGA"
    echo "ATGCGATACGCTTGA" | python dna_analyzer.py
"""

from __future__ import annotations

import argparse
import sys
import urllib.error
import urllib.request
from dataclasses import dataclass

# ---------------------------------------------------------------------------
# Input handling
# ---------------------------------------------------------------------------


def read_source(source: str) -> str:
    """Return raw text from a file path, a URL, stdin ('-'), or the literal string."""
    if source == "-":
        return sys.stdin.read()
    if source.startswith(("http://", "https://")):
        with urllib.request.urlopen(source, timeout=30) as resp:
            return resp.read().decode("utf-8")
    try:
        with open(source, encoding="utf-8") as fh:
            return fh.read()
    except OSError:
        return source  # not a file -> treat as a raw sequence


def parse_fasta(text: str) -> list[tuple[str, str]]:
    """Parse FASTA text into (header, sequence) records.

    Handles multi-line sequences and raw sequence text with no header.
    """
    records: list[tuple[str, str]] = []
    header: str | None = None
    parts: list[str] = []
    for line in text.splitlines():
        line = line.strip()
        if not line:
            continue
        if line.startswith(">"):
            if header is not None:
                records.append((header, "".join(parts)))
            header = line[1:].strip()
            parts = []
        else:
            parts.append(line.upper())
    if header is not None or parts:
        records.append((header or "unnamed", "".join(parts)))
    return records


def validate(seq: str) -> str:
    """Normalize to uppercase and reject anything that is not A/C/G/T/N."""
    seq = seq.upper()
    bad = sorted(set(seq) - set("ACGTN"))
    if bad:
        raise ValueError(
            f"Invalid nucleotide(s): {', '.join(bad)}. Only A, C, G, T, N allowed."
        )
    return seq


# ---------------------------------------------------------------------------
# Composition
# ---------------------------------------------------------------------------


@dataclass
class Composition:
    length: int
    counts: dict[str, int]
    gc_content: float
    purines: int
    pyrimidines: int
    ambiguous: int


def composition(seq: str) -> Composition:
    counts = {base: seq.count(base) for base in "ACGTN"}
    length = len(seq)
    gc = (counts["G"] + counts["C"]) / length * 100.0 if length else 0.0
    return Composition(
        length=length,
        counts=counts,
        gc_content=gc,
        purines=counts["A"] + counts["G"],
        pyrimidines=counts["C"] + counts["T"],
        ambiguous=counts["N"],
    )


# ---------------------------------------------------------------------------
# Attributes
# ---------------------------------------------------------------------------


def transcribe(seq: str) -> str:
    """Transcribe the coding strand to mRNA (T -> U)."""
    return seq.replace("T", "U")


def reverse_complement(seq: str) -> str:
    """Return the reverse complement of a DNA sequence."""
    table = str.maketrans("ACGTN", "TGCAN")
    return seq.translate(table)[::-1]


def melting_temp(seq: str) -> float:
    """Approximate melting temperature in Celsius.

    Wallace rule for short oligos (<14 nt); the standard formula otherwise.
    """
    a = seq.count("A") + seq.count("T")
    g = seq.count("G") + seq.count("C")
    if len(seq) < 14:
        return 2.0 * a + 4.0 * g
    return 64.9 + 41.0 * (g - 16.4) / len(seq)


def molecular_weight(seq: str) -> float:
    """Approximate molecular weight of single-stranded DNA (g/mol)."""
    weights = {"A": 313.21, "T": 304.20, "C": 289.18, "G": 329.21, "N": 308.95}
    return sum(weights[base] for base in seq) - 61.96  # one water per base


# ---------------------------------------------------------------------------
# Translation and open reading frames
# ---------------------------------------------------------------------------

CODON_TABLE = {
    "TTT": "F", "TTC": "F", "TTA": "L", "TTG": "L",
    "TCT": "S", "TCC": "S", "TCA": "S", "TCG": "S",
    "TAT": "Y", "TAC": "Y", "TAA": "*", "TAG": "*",
    "TGT": "C", "TGC": "C", "TGA": "*", "TGG": "W",
    "CTT": "L", "CTC": "L", "CTA": "L", "CTG": "L",
    "CCT": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAT": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGT": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "ATT": "I", "ATC": "I", "ATA": "I", "ATG": "M",
    "ACT": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAT": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGT": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GTT": "V", "GTC": "V", "GTA": "V", "GTG": "V",
    "GCT": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAT": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGT": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}

STOP_CODONS = {"TAA", "TAG", "TGA"}


def translate(seq: str) -> str:
    """Translate a DNA coding sequence to protein (standard code, '*' = stop)."""
    protein = []
    for i in range(0, len(seq) - 2, 3):
        protein.append(CODON_TABLE.get(seq[i : i + 3], "X"))
    return "".join(protein)


@dataclass
class ORF:
    start: int  # 1-based
    end: int  # 1-based, inclusive of stop codon
    frame: int  # 0, 1, 2
    protein: str


def longest_orf(seq: str) -> ORF | None:
    """Find the longest open reading frame (ATG start -> first in-frame stop)."""
    best: ORF | None = None
    for frame in range(3):
        i = frame
        while i < len(seq) - 2:
            if seq[i : i + 3] == "ATG":
                j = i
                while j < len(seq) - 2 and seq[j : j + 3] not in STOP_CODONS:
                    j += 3
                if j < len(seq) - 2:  # in-frame stop found
                    orf = ORF(
                        start=i + 1,
                        end=j + 3,
                        frame=frame,
                        protein=translate(seq[i : j + 3]),
                    )
                    if best is None or (orf.end - orf.start) > (best.end - best.start):
                        best = orf
                i = j + 3  # resume scanning after this ORF
            else:
                i += 3
    return best


# ---------------------------------------------------------------------------
# Reporting
# ---------------------------------------------------------------------------


def _preview(seq: str, width: int = 60) -> str:
    return seq if len(seq) <= width else seq[:width] + "..."


def format_report(header: str, seq: str) -> str:
    comp = composition(seq)
    mrna = transcribe(seq)
    rc = reverse_complement(seq)
    orf = longest_orf(seq)
    length = comp.length

    def pct(n: int) -> str:
        return f"{n / length * 100:5.1f}%" if length else "  n/a"

    lines = [
        "=" * 60,
        " DNA SEQUENCE ANALYSIS",
        "=" * 60,
        f"Header:      {header}",
        f"Length:      {length:,} bp",
        "",
        " Composition:",
        f"  A: {comp.counts['A']:>6} ({pct(comp.counts['A'])})"
        f"   T: {comp.counts['T']:>6} ({pct(comp.counts['T'])})",
        f"  C: {comp.counts['C']:>6} ({pct(comp.counts['C'])})"
        f"   G: {comp.counts['G']:>6} ({pct(comp.counts['G'])})",
        f"  GC content:  {comp.gc_content:.1f}%",
        f"  Purines (A+G): {comp.purines}   Pyrimidines (C+T): {comp.pyrimidines}",
        f"  Ambiguous (N): {comp.ambiguous}",
        "",
        " Potential attributes:",
        f"  mRNA (5'->3'):  {_preview(mrna)}  ({len(mrna)} nt)",
        f"  Reverse comp.:  {_preview(rc)}",
        f"  Melting temp:   {melting_temp(seq):.1f} C (approx)",
        f"  Mol. weight:    ~{molecular_weight(seq):,.0f} g/mol (ssDNA, approx)",
    ]
    if orf:
        lines += [
            f"  Longest ORF:    frame +{orf.frame + 1}, {len(orf.protein) - 1} aa,"
            f" nt {orf.start}-{orf.end}",
            f"    Protein:      {orf.protein}",
        ]
    else:
        lines.append("  Longest ORF:    none found (no ATG start + in-frame stop)")
    lines.append("=" * 60)
    return "\n".join(lines)


# ---------------------------------------------------------------------------
# CLI
# ---------------------------------------------------------------------------


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(
        description="Analyze a DNA sequence from a FASTA file, URL, or raw text.",
        epilog=(
            "Examples:\n"
            "  python dna_analyzer.py gene.fasta\n"
            "  python dna_analyzer.py https://example.com/seq.fasta\n"
            "  python dna_analyzer.py ATGCGATACGCTTGA\n"
            "  echo ATGCGATACGCTTGA | python dna_analyzer.py"
        ),
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    parser.add_argument(
        "source",
        nargs="?",
        default="-",
        help="FASTA file path, URL, or raw sequence (default: read stdin)",
    )
    args = parser.parse_args(argv)

    try:
        text = read_source(args.source)
        records = parse_fasta(text)
        if not records:
            print("No sequence found in input.", file=sys.stderr)
            return 1
        for header, seq in records:
            seq = validate(seq)
            print(format_report(header, seq))
            print()
        return 0
    except (ValueError, OSError, urllib.error.URLError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    raise SystemExit(main())
