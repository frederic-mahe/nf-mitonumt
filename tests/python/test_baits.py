"""Tests for the shipped bait proteins and assets/baits/build_baits.py
(RCR-05, decision D06).

The default bait set is a protein FASTA of the 13 mitochondrial PCGs of
the RefSeq Hymenoptera mitogenomes listed in hymenoptera_accessions.txt,
with headers >ACCESSION|gene|PROTEIN_ID. The builder's network steps are
not run here; its parsing is.
"""

import gzip
import re
import sys
from pathlib import Path

BAITS = Path(__file__).resolve().parents[2] / "assets" / "baits"
sys.path.insert(0, str(BAITS))

import build_baits as bb  # noqa: E402

GENES = {"atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
         "nad3", "nad4", "nad4l", "nad5", "nad6"}


def shipped() -> list[tuple[str, str]]:
    records = []
    header = ""
    with gzip.open(BAITS / "hymenoptera_mito_proteins.faa.gz", "rt") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if line.startswith(">"):
                header = line[1:]
                records.append((header, ""))
            else:
                records[-1] = (header, records[-1][1] + line)
    return records


def test_rcr05a_headers_name_accession_gene_and_protein() -> None:
    records = shipped()
    assert len(records) > 2000
    for header, sequence in records:
        assert re.fullmatch(r"NC_\d+\.\d+\|[a-z0-9]+\|[A-Z]+_\d+\.\d+",
                            header), header
        assert header.split("|")[1] in GENES, header
        assert re.fullmatch(r"[A-Z*]+", sequence), header


def test_rcr05b_every_gene_is_present_and_cox1_for_every_mitogenome() -> None:
    records = shipped()
    genes = {header.split("|")[1] for header, _ in records}
    assert genes == GENES
    accessions = (BAITS / "hymenoptera_accessions.txt").read_text().split()
    with_cox1 = {h.split("|")[0] for h, _ in records if "|cox1|" in h}
    assert with_cox1 == set(accessions)


def test_rcr05c_records_are_sorted_and_the_file_is_reproducible() -> None:
    records = shipped()
    keys = [(h.split("|")[0], bb.GENES.index(h.split("|")[1]), h.split("|")[2])
            for h, _ in records]
    assert keys == sorted(keys)
    # gzip -n: no file name or time stamp in the gzip header
    raw = (BAITS / "hymenoptera_mito_proteins.faa.gz").read_bytes()
    assert raw[4:8] == b"\x00\x00\x00\x00"
    assert raw[3] & 0x08 == 0


def test_rcr05d_gene_names_are_normalised() -> None:
    assert bb.normalise_gene("COX1", None) == "cox1"
    assert bb.normalise_gene("COI", None) == "cox1"
    assert bb.normalise_gene(None, "cytochrome c oxidase subunit I") == "cox1"
    assert bb.normalise_gene("ND4L", None) == "nad4l"
    assert bb.normalise_gene("cytb", None) == "cob"
    assert bb.normalise_gene("ATP8", None) == "atp8"
    assert bb.normalise_gene("orf1", "hypothetical protein") is None


def test_rcr05e_cds_fasta_is_parsed() -> None:
    text = (">lcl|NC_001566.1_prot_NP_008083.1_1 [gene=COX1] "
            "[protein=cytochrome c oxidase subunit I] "
            "[protein_id=NP_008083.1] [location=1..1500]\nMKL\nIIW\n"
            ">lcl|NC_001566.1_prot_NP_008084.1_2 [gene=orfX] "
            "[protein=unknown] [protein_id=NP_008084.1]\nMM\n")
    assert list(bb.parse_cds_fasta(text)) == [
        ("NC_001566.1", "cox1", "NP_008083.1", "MKLIIW"),
        ("NC_001566.1", None, "NP_008084.1", "MM")]
