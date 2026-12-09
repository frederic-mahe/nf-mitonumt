"""Tests for bin/mito_copy_mask.py (NUM-04, D37): the mito copy of the
congener genome (the final mitogenome mapped onto it: alignments at
identity >= 0.95 that, per contig, cover together >= 50% of the
mitogenome) is masked, and the BLAST hits of the mitogenome against the
reference lose those that overlap it."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "mito_copy_mask.py"
L = 2000
MASK = ["contig", "start", "end", "identity"]
BLAST = ["qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
         "qstart", "qend", "sstart", "send", "evalue", "bitscore"]


def paf(contig: str, qstart: int, qend: int, tstart: int, matches: int
        ) -> str:
    block = qend - qstart
    return (f"mito\t{L}\t{qstart}\t{qend}\t+\t{contig}\t5000000\t{tstart}\t"
            f"{tstart + block}\t{matches}\t{block}\t60\ttp:A:P\n")


def blast(contig: str, sstart: int, send: int, pident: float = 80.0
          ) -> str:
    return (f"mito\t{contig}\t{pident}\t500\t90\t5\t1\t500\t{sstart}\t"
            f"{send}\t1e-20\t300\n")


def run(tmp_path: Path, paf_lines: list[str], blast_lines: list[str]
        ) -> tuple[list[list[str]], list[list[str]]]:
    (tmp_path / "m.fa").write_text(">mito\n" + "ACGT" * (L // 4) + "\n")
    (tmp_path / "m.paf").write_text("".join(paf_lines))
    (tmp_path / "b.tsv").write_text("".join(blast_lines))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--paf", str(tmp_path / "m.paf"), "--blast", str(tmp_path / "b.tsv"),
         "--out-mask", str(tmp_path / "mask.tsv"),
         "--out-numts", str(tmp_path / "numts.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    mask = (tmp_path / "mask.tsv").read_text().splitlines()
    numts = (tmp_path / "numts.tsv").read_text().splitlines()
    assert mask[0].split("\t") == MASK
    assert numts[0].split("\t") == BLAST
    return ([x.split("\t") for x in mask[1:]],
            [x.split("\t") for x in numts[1:]])


def test_num04a_whole_copy_masked(tmp_path: Path) -> None:
    """NUM-04a a 99% copy over the whole mitogenome is masked, and the
    BLAST hits inside it are dropped; the others are kept."""
    mask, numts = run(tmp_path, [paf("chr1", 0, L, 1000, 1980)],
                      [blast("chr1", 1200, 1700), blast("chr1", 9000, 8500),
                       blast("chr2", 100, 600)])
    assert mask == [["chr1", "1001", "3000", "0.990"]]
    assert [(r[1], r[8]) for r in numts] == [("chr1", "9000"),
                                             ("chr2", "100")]


def test_num04b_copy_split_by_rotation(tmp_path: Path) -> None:
    """NUM-04b a copy whose start differs from the mitogenome's aligns in
    two pieces on one contig: together they cover > 50%, both masked."""
    mask, _ = run(tmp_path, [paf("chr1", 0, 700, 5000, 700),
                             paf("chr1", 700, 2000, 3700, 1300)], [])
    assert [r[1] for r in mask] == ["3701", "5001"]


def test_num04c_numt_not_masked(tmp_path: Path) -> None:
    """NUM-04c an old NUMT (85%) or a recent short one (99% over 30%) is
    not the mito copy."""
    mask, numts = run(tmp_path, [paf("chr1", 0, 2000, 1000, 1700),
                                 paf("chr2", 0, 600, 1000, 600)],
                      [blast("chr2", 1000, 1600)])
    assert mask == []
    assert len(numts) == 1


def test_num04d_empty(tmp_path: Path) -> None:
    """NUM-04d no alignment, no hit: header-only tables."""
    assert run(tmp_path, [], []) == ([], [])
