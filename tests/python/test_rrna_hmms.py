"""Tests for assets/rrna/build_rrna_hmms.py (CUR-04): the rRNAs of RefSeq
mitogenomes are taken from their GenBank features, length outliers are
dropped, and the shipped profiles are checked."""

import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location(
    "build_rrna_hmms", ROOT / "assets" / "rrna" / "build_rrna_hmms.py")
assert SPEC and SPEC.loader
brh = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(brh)

GB = """LOCUS       NC_000001              40 bp    DNA     circular INV
VERSION     NC_000001.1
FEATURES             Location/Qualifiers
     rRNA            complement(1..10)
                     /product="16S ribosomal RNA"
     tRNA            13..15
                     /product="tRNA-Val"
     rRNA            complement(16..23)
                     /product="s-rRNA"
     rRNA            <30..>35
                     /product="12S ribosomal RNA"
ORIGIN
        1 aacgtacgta cgtaaattgg ccaattaaac cggtttaaac
//
"""


def test_cur04a_rrnas_come_from_the_genbank_features() -> None:
    records = list(brh.parse_genbank(GB))
    assert [(r[0], r[1]) for r in records] == [
        ("NC_000001.1", "rrnL"), ("NC_000001.1", "rrnS")]
    # minus-strand features are reverse-complemented
    assert records[0][2] == "TACGTACGTT"


def test_cur04b_partial_features_are_skipped() -> None:
    """'<30..>35' is a partial rRNA: not a whole gene to profile."""
    assert all(r[1] != "rrnS" or r[2] != "GGTTTA"
               for r in brh.parse_genbank(GB))
    assert len([r for r in brh.parse_genbank(GB) if r[1] == "rrnS"]) == 1


def test_cur04c_length_outliers_are_dropped() -> None:
    seqs = [("a", "A" * 1000), ("b", "A" * 1050), ("c", "A" * 980),
            ("d", "A" * 700), ("e", "A" * 1400)]
    kept = brh.drop_outliers(seqs, 0.10)
    assert [k for k, _ in kept] == ["a", "b", "c"]


def test_cur04d_product_names_are_normalised() -> None:
    assert brh.rrna_name("l-rRNA") == "rrnL"
    assert brh.rrna_name("16S ribosomal RNA") == "rrnL"
    assert brh.rrna_name("large subunit ribosomal RNA") == "rrnL"
    assert brh.rrna_name("12S rRNA") == "rrnS"
    assert brh.rrna_name("tRNA-Val") is None


def test_cur04e_the_shipped_profiles_are_nucleotide_hmms() -> None:
    """One file, both profiles (rrnL then rrnS), built from the committed
    accession list."""
    text = (ROOT / "assets" / "rrna" / "formicidae_rrna.hmm").read_text()
    assert text.startswith("HMMER3/f")
    assert [line.split()[1] for line in text.splitlines()
            if line.startswith("NAME ")] == ["rrnL", "rrnS"]
    assert text.count("ALPH  DNA") == 2
    accessions = (ROOT / "assets" / "rrna"
                  / "formicidae_accessions.txt").read_text().split()
    assert accessions == sorted(set(accessions)) and len(accessions) > 0
