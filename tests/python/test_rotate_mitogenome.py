"""Tests for bin/rotate_mitogenome.py (FIN-01, FIN-02, FIN-03): rotate a
circular mitogenome so that cox1 starts at position 1 on the forward
strand, from the DIAMOND blastx hits of the sequence on the baits."""

import random
import subprocess
import sys
from pathlib import Path

import pytest

import rotate_mitogenome as rm

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "rotate_mitogenome.py"


def random_sequence(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join("ACGT"[int(rng.random() * 4)] for _ in range(length))


def hit(qstart: int, qend: int, sstart: int = 1, gene: str = "cox1",
        bitscore: float = 500.0, evalue: str = "1e-100",
        subject: str = "NC_1") -> str:
    return (f"mito\t{subject}|{gene}|YP_1\t90.0\t300\t{qstart}\t{qend}\t"
            f"{sstart}\t{sstart + 299}\t{evalue}\t{bitscore}\n")


def run(tmp_path: Path, sequence: str, hits: str,
        name: str = "s1") -> subprocess.CompletedProcess:
    (tmp_path / "in.fa").write_text(f">contig_1\n{sequence}\n")
    (tmp_path / "hits.tsv").write_text(hits)
    return subprocess.run([sys.executable, str(SCRIPT), "--fasta",
                           str(tmp_path / "in.fa"), "--hits",
                           str(tmp_path / "hits.tsv"), "--name", name],
                          capture_output=True, text=True)


def output_sequence(result: subprocess.CompletedProcess) -> str:
    return "".join(result.stdout.splitlines()[1:])


def is_rotation(a: str, b: str) -> bool:
    return len(a) == len(b) and a in b + b


# ------------------------------------------------------------------ FIN-01

def test_fin01a_plus_strand_hit_moves_cox1_to_position_1(
        tmp_path: Path) -> None:
    seq = random_sequence(1000, 1)
    result = run(tmp_path, seq, hit(301, 900))
    assert result.returncode == 0, result.stderr
    assert output_sequence(result) == seq[300:] + seq[:300]
    assert result.stdout.startswith(">s1 rotated=cox1 strand=+ start=301 "
                                    "length=1000 source=contig_1\n")


def test_fin01b_missing_protein_n_terminus_is_added_back(
        tmp_path: Path) -> None:
    # the hit starts at protein residue 11: the gene starts 30 nt earlier
    seq = random_sequence(1000, 2)
    result = run(tmp_path, seq, hit(331, 900, sstart=11))
    assert output_sequence(result) == seq[300:] + seq[:300]


def test_fin01c_start_before_position_1_wraps_round(tmp_path: Path) -> None:
    seq = random_sequence(1000, 3)
    # hit at 11 with 10 residues missing: the gene starts at 11 - 30 -> 981
    result = run(tmp_path, seq, hit(11, 600, sstart=11))
    assert output_sequence(result) == seq[980:] + seq[:980]


def test_fin01d_minus_strand_is_reverse_complemented(tmp_path: Path) -> None:
    seq = random_sequence(1000, 4)
    # cox1 on the minus strand, its 5' end at position 700
    result = run(tmp_path, seq, hit(700, 101))
    out = output_sequence(result)
    expected_start = rm.revcomp(seq[:700])
    assert out.startswith(expected_start)
    assert is_rotation(out, rm.revcomp(seq))
    assert "strand=- start=700" in result.stdout


def test_fin01e_minus_strand_with_missing_n_terminus(tmp_path: Path) -> None:
    seq = random_sequence(1000, 5)
    # 5 residues missing: the 5' end is 15 nt further right, at 715
    result = run(tmp_path, seq, hit(700, 101, sstart=6))
    assert output_sequence(result).startswith(rm.revcomp(seq[:715]))


def test_fin01f_the_best_cox1_hit_wins(tmp_path: Path) -> None:
    seq = random_sequence(1000, 6)
    hits = (hit(101, 400, bitscore=200, subject="NC_2")
            + hit(501, 800, bitscore=450, subject="NC_3")
            + hit(901, 990, gene="nad5", bitscore=900))
    result = run(tmp_path, seq, hits)
    assert output_sequence(result) == seq[500:] + seq[:500]


def test_fin01g_ties_do_not_depend_on_line_order(tmp_path: Path) -> None:
    seq = random_sequence(1000, 7)
    a = hit(101, 400, subject="NC_2")
    b = hit(501, 800, subject="NC_3")
    assert output_sequence(run(tmp_path, seq, a + b)) == \
        output_sequence(run(tmp_path, seq, b + a))


# ------------------------------------------------------------------ FIN-02

@pytest.mark.parametrize("qstart,qend,sstart", [
    (1, 300, 1), (500, 900, 3), (999, 400, 1), (5, 2, 9), (1000, 700, 1)])
def test_fin02_rotation_keeps_length_and_circular_sequence(
        tmp_path: Path, qstart: int, qend: int, sstart: int) -> None:
    seq = random_sequence(1000, qstart)
    out = output_sequence(run(tmp_path, seq, hit(qstart, qend, sstart)))
    assert len(out) == len(seq)
    assert is_rotation(out, seq) or is_rotation(rm.revcomp(out), seq)


def test_fin02b_iupac_codes_and_case_survive(tmp_path: Path) -> None:
    seq = "acgtNRYacgt" * 10
    out = output_sequence(run(tmp_path, seq, hit(60, 20)))
    assert is_rotation(rm.revcomp(out), seq)


# ------------------------------------------------------------------ FIN-03

def test_fin03_no_cox1_hit_leaves_the_sequence_unrotated(
        tmp_path: Path) -> None:
    seq = random_sequence(500, 8)
    result = run(tmp_path, seq, hit(1, 300, gene="nad1"))
    assert result.returncode == 0
    assert output_sequence(result) == seq
    assert result.stdout.startswith(">s1 rotated=no length=500 "
                                    "source=contig_1\n")
    assert "WARNING: s1: no cox1 hit" in result.stderr
    result = run(tmp_path, seq, "")
    assert output_sequence(result) == seq


def test_fin03b_bad_inputs_are_errors(tmp_path: Path) -> None:
    (tmp_path / "two.fa").write_text(">a\nAC\n>b\nGT\n")
    (tmp_path / "h").write_text("")
    assert rm.main(["--fasta", str(tmp_path / "two.fa"), "--hits",
                    str(tmp_path / "h"), "--name", "x"]) == 1
    result = run(tmp_path, "ACGT", "mito\tNC_1|cox1|Y\t1\n")
    assert result.returncode == 1
    assert "ERROR:" in result.stderr
