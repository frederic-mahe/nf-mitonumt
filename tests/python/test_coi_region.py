"""Tests for bin/coi_region.py (COI-02, D38): each primer found on the
final mitogenome (forward primer on +, the reverse primer's reverse
complement), best match with at most 3 mismatches, IUPAC-aware, on the
circle; the amplicon lies between them, primers excluded."""

import random
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "coi_region.py"
L = 2000
COLUMNS = ["feature", "name", "start", "end", "strand", "mismatches",
           "status"]
FWD = "GGWACWGGWTGAACWGTWTAYCC"      # IUPAC
REV = "TANACYTCNGGRTGNCCRAARAAYCA"   # inosine as N
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


def mito(fwd_at: int, rev_at: int, fwd_site: str, rev_site: str) -> str:
    rng = random.Random(7)
    seq = [rng.choice("ACGT") for _ in range(L)]
    for at, site in ((fwd_at, fwd_site), (rev_at, rev_site)):
        for i, base in enumerate(site):
            seq[(at + i) % L] = base
    return "".join(seq)


# concrete sites matching the IUPAC primers
FWD_SITE = "GGAACAGGTTGAACTGTATACCC"
REV_PRIMER_SITE = "TAAACTTCAGGATGACCAAAAAATCA"   # matches REV
REV_SITE = revcomp(REV_PRIMER_SITE)              # as on the mitogenome


def run(tmp_path: Path, sequence: str
        ) -> tuple[dict[str, dict[str, str]], str]:
    (tmp_path / "m.fa").write_text(f">s1\n{sequence}\n")
    (tmp_path / "p.fa").write_text(f">mlCOIintF\n{FWD}\n>jgHCO2198\n{REV}\n")
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--primers", str(tmp_path / "p.fa"), "--sample", "s1",
         "--out-tsv", str(tmp_path / "r.tsv"),
         "--out-fasta", str(tmp_path / "a.fa")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "r.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    rows = {r["feature"]: r for r in
            (dict(zip(COLUMNS, x.split("\t"))) for x in out[1:])}
    assert list(rows) == ["forward", "reverse", "amplicon"]
    return rows, (tmp_path / "a.fa").read_text()


def test_coi02a_region(tmp_path: Path) -> None:
    """COI-02a both primers found; the amplicon lies between them."""
    seq = mito(300, 650, FWD_SITE, REV_SITE)
    rows, fasta = run(tmp_path, seq)
    fwd, rev, amp = rows["forward"], rows["reverse"], rows["amplicon"]
    assert (fwd["name"], fwd["start"], fwd["end"], fwd["strand"],
            fwd["mismatches"], fwd["status"]) == (
        "mlCOIintF", "301", "323", "+", "0", "found")
    assert (rev["name"], rev["start"], rev["end"], rev["strand"]) == (
        "jgHCO2198", "651", "676", "-")
    assert (amp["start"], amp["end"], amp["status"]) == ("324", "650",
                                                         "found")
    assert fasta == f">s1_mito\n{seq[323:650]}\n"


def test_coi02b_mismatches_counted(tmp_path: Path) -> None:
    """COI-02b up to 3 mismatches are accepted and counted."""
    site = "CC" + FWD_SITE[2:19] + "T" + FWD_SITE[20:]
    rows, _ = run(tmp_path, mito(300, 650, site, REV_SITE))
    assert rows["forward"]["mismatches"] == "3"
    assert rows["forward"]["status"] == "found"


def test_coi02c_across_the_origin(tmp_path: Path) -> None:
    """COI-02c an amplicon across position 1 is read on the circle."""
    seq = mito(1900, 250, FWD_SITE, REV_SITE)
    rows, fasta = run(tmp_path, seq)
    assert (rows["forward"]["start"], rows["forward"]["end"]) == ("1901",
                                                                  "1923")
    assert (rows["amplicon"]["start"], rows["amplicon"]["end"]) == ("1924",
                                                                    "250")
    assert fasta == f">s1_mito\n{seq[1923:] + seq[:250]}\n"


def test_coi02d_not_found(tmp_path: Path) -> None:
    """COI-02d a primer with no match of <= 3 mismatches: not_found, the
    amplicon too, and an empty amplicon FASTA (COI stops there)."""
    site = "CCCC" + FWD_SITE[4:]
    rows, fasta = run(tmp_path, mito(300, 650, site, REV_SITE))
    assert rows["forward"]["status"] == "not_found"
    assert rows["forward"]["start"] == ""
    assert rows["reverse"]["status"] == "found"
    assert rows["amplicon"]["status"] == "not_found"
    assert fasta == ""
