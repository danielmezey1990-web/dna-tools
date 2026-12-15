"""Tests for dna_analyzer.py."""

import pytest

import dna_analyzer as da

SEQ = "ATGCGATACGCTTGA"  # 15 bp: A4 T4 G4 C3


def test_parse_fasta_with_header():
    records = da.parse_fasta(">gene one\nATGCG\nATACGCTTGA\n")
    assert records == [("gene one", "ATGCGATACGCTTGA")]


def test_parse_fasta_raw_sequence():
    records = da.parse_fasta("ATGCGATACGCTTGA")
    assert records == [("unnamed", "ATGCGATACGCTTGA")]


def test_parse_fasta_multiple_records():
    text = ">a\nATGC\n>b\nCGTA"
    assert da.parse_fasta(text) == [("a", "ATGC"), ("b", "CGTA")]


def test_validate_rejects_bad_bases():
    with pytest.raises(ValueError):
        da.validate("ATGCX")


def test_composition():
    comp = da.composition(SEQ)
    assert comp.length == 15
    assert comp.counts == {"A": 4, "C": 3, "G": 4, "T": 4, "N": 0}
    assert comp.gc_content == pytest.approx(46.666, abs=0.01)
    assert comp.purines == 8
    assert comp.pyrimidines == 7


def test_transcribe():
    assert da.transcribe(SEQ) == "AUGCGAUACGCUUGA"


def test_reverse_complement():
    assert da.reverse_complement(SEQ) == "TCAAGCGTATCGCAT"


def test_melting_temp_wallace_rule():
    assert da.melting_temp("ATGC") == pytest.approx(12.0)  # 2*(2) + 4*(2)


def test_longest_orf_known_example():
    # Classic NCBI ORF-finder example sequence
    seq = "ATGGCCATTGTAATGGGCCGCTGAAAGGGTGCCCGATAG"
    orf = da.longest_orf(seq)
    assert orf is not None
    assert orf.protein == "MAIVMGR*"
    assert orf.start == 1
    assert orf.end == 24


def test_no_orf():
    assert da.longest_orf("AAAAAAAAAAAAAAAAAA") is None


def test_translate_stop_codons():
    assert da.translate("ATGTAA") == "M*"
