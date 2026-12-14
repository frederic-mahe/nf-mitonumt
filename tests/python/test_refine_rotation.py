"""Tests for bin/refine_rotation.py (FIN-04): move the start of a
cox1-rotated mitogenome onto the cox1 start that MITOS2 annotates, when
the two disagree by a few codons (DIAMOND finds the bait's start codon,
MITOS2 may pick an alternative one upstream)."""

import random
import subprocess
import sys
from pathlib import Path

import refine_rotation as rr

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "refine_rotation.py"
HEADER = "s1 rotated=cox1 strand=+ start=777 length={n} source=2"


def random_sequence(length: int, seed: int) -> str:
    rng = random.Random(seed)
    return "".join("ACGT"[int(rng.random() * 4)] for _ in range(length))


def bed(start: int, end: int, name: str = "cox1", strand: str = "+") -> str:
    return f"s1\t{start}\t{end}\t{name}\t1000.0\t{strand}\n"


def run(tmp_path: Path, sequence: str, bed_text: str,
        header: str = HEADER, extra: tuple[str, ...] = ()
        ) -> subprocess.CompletedProcess:
    (tmp_path / "in.fa").write_text(
        f">{header.format(n=len(sequence))}\n{sequence}\n")
    (tmp_path / "result.bed").write_text(bed_text)
    return subprocess.run([sys.executable, str(SCRIPT), "--fasta",
                           str(tmp_path / "in.fa"), "--bed",
                           str(tmp_path / "result.bed"), *extra],
                          capture_output=True, text=True)


def sequence_of(result: subprocess.CompletedProcess) -> str:
    return "".join(result.stdout.splitlines()[1:])


def header_of(result: subprocess.CompletedProcess) -> str:
    return result.stdout.splitlines()[0]


# ---------------------------------------------------------------- FIN-04

def test_fin04a_cox1_spanning_the_origin_moves_the_start_upstream(
        tmp_path: Path) -> None:
    """The demo case: MITOS2 puts cox1 at 17343..1530 (BED, 0-based) on a
    17,349 bp sequence, 6 bp before position 1."""
    seq = random_sequence(17349, 1)
    result = run(tmp_path, seq, bed(17343, 1530))
    assert result.returncode == 0, result.stderr
    assert sequence_of(result) == seq[17343:] + seq[:17343]
    assert header_of(result) == (
        ">s1 rotated=cox1 strand=+ start=771 refined=mitos2 shift=-6 "
        "length=17349 source=2")


def test_fin04b_cox1_starting_downstream_moves_the_start_downstream(
        tmp_path: Path) -> None:
    seq = random_sequence(5000, 2)
    result = run(tmp_path, seq, bed(9, 1500))
    assert result.returncode == 0, result.stderr
    assert sequence_of(result) == seq[9:] + seq[:9]
    assert "start=786 refined=mitos2 shift=9 " in header_of(result)


def test_fin04c_agreement_is_recorded_as_a_zero_shift(tmp_path: Path) -> None:
    seq = random_sequence(5000, 3)
    result = run(tmp_path, seq, bed(0, 1500))
    assert sequence_of(result) == seq
    assert "start=777 refined=mitos2 shift=0 " in header_of(result)


def test_fin04d_start_wraps_around_the_input_coordinates(
        tmp_path: Path) -> None:
    """start= is 1-based in the polished input, modulo its length."""
    seq = random_sequence(1000, 4)
    result = run(tmp_path, seq, bed(990, 500),
                 header="s1 rotated=cox1 strand=+ start=3 length={n} "
                        "source=x")
    assert "start=993 refined=mitos2 shift=-10 " in header_of(result)


def test_fin04e_a_shift_beyond_the_limit_is_refused(tmp_path: Path) -> None:
    seq = random_sequence(5000, 5)
    result = run(tmp_path, seq, bed(301, 1800))
    assert result.returncode == 0
    assert sequence_of(result) == seq
    assert "start=777 refined=no length=5000 " in header_of(result)
    assert "WARNING: s1: MITOS2 puts the cox1 start 301 bp" in result.stderr


def test_fin04f_the_limit_is_an_option_and_inclusive(tmp_path: Path) -> None:
    seq = random_sequence(5000, 6)
    result = run(tmp_path, seq, bed(4950, 1400), extra=("--max-shift", "50"))
    assert "refined=mitos2 shift=-50 " in header_of(result)
    result = run(tmp_path, seq, bed(4949, 1400), extra=("--max-shift", "50"))
    assert "refined=no " in header_of(result)


def test_fin04g_no_cox1_in_the_annotation_keeps_the_sequence(
        tmp_path: Path) -> None:
    seq = random_sequence(3000, 7)
    for text in ("", bed(100, 700, name="cox2")):
        result = run(tmp_path, seq, text)
        assert result.returncode == 0
        assert sequence_of(result) == seq
        assert "refined=no " in header_of(result)
        assert "WARNING: s1: no cox1 on the forward strand" in result.stderr


def test_fin04h_cox1_on_the_minus_strand_is_not_used(tmp_path: Path) -> None:
    seq = random_sequence(3000, 8)
    result = run(tmp_path, seq, bed(0, 1500, strand="-"))
    assert sequence_of(result) == seq
    assert "refined=no " in header_of(result)


def test_fin04i_split_cox1_uses_the_part_nearest_the_origin(
        tmp_path: Path) -> None:
    """MITOS2 names the pieces of a split gene cox1_0, cox1_1, ..."""
    seq = random_sequence(4000, 9)
    text = bed(800, 1500, name="cox1_1") + bed(3994, 700, name="cox1_0")
    result = run(tmp_path, seq, text)
    assert sequence_of(result) == seq[3994:] + seq[:3994]
    assert "shift=-6 " in header_of(result)


def test_fin04j_other_genes_named_like_cox1_are_ignored() -> None:
    assert rr.is_cox1("cox1")
    assert rr.is_cox1("cox1_0")
    assert rr.is_cox1("cox1-1")
    assert not rr.is_cox1("cox10")
    assert not rr.is_cox1("trnL2(taa)")


def test_fin04k_unrotated_sequences_pass_through_unchanged(
        tmp_path: Path) -> None:
    """rotated=no (FIN-03): nothing to refine, the record is copied."""
    seq = random_sequence(3000, 10)
    result = run(tmp_path, seq, bed(5, 1500),
                 header="s1 rotated=no length={n} source=x")
    assert result.returncode == 0
    assert header_of(result) == ">s1 rotated=no length=3000 source=x"
    assert sequence_of(result) == seq


def test_fin04l_only_rotates(tmp_path: Path) -> None:
    """FIN-02 holds for the refinement: same length, same circle."""
    seq = random_sequence(2500, 11)
    out = sequence_of(run(tmp_path, seq, bed(2490, 900)))
    assert len(out) == len(seq)
    assert out in seq + seq


# A MITOS2 cox1 start that only shortens the reading frame opening at
# position 1 is not followed (M25, 2026-12: MITOS2 started cox1 12 codons
# after the bait-based ATG, and the published record began 36 bp inside
# the gene).

def framed(first: str, codons: int, seed: int, length: int = 5000) -> str:
    """A sequence opening with `first`, then `codons` GCT codons."""
    head = first + "GCT" * codons
    return head + random_sequence(length - len(head), seed)


def test_fin04m_a_start_inside_the_frame_of_position_1_is_refused(
        tmp_path: Path) -> None:
    seq = framed("ATG", 11, 12)
    result = run(tmp_path, seq, bed(36, 1529))
    assert result.returncode == 0, result.stderr
    assert sequence_of(result) == seq
    assert header_of(result) == (
        ">s1 rotated=cox1 strand=+ start=777 refined=no length=5000 "
        "source=2")
    assert ("WARNING: s1: MITOS2 starts cox1 36 bp inside the reading "
            "frame that opens at position 1 (ATG, no stop codon), rotation "
            "not refined") in result.stderr


def test_fin04n_a_stop_codon_before_the_mitos2_start_lets_it_move(
        tmp_path: Path) -> None:
    seq = framed("ATG", 11, 13)
    seq = seq[:15] + "TAA" + seq[18:]
    result = run(tmp_path, seq, bed(36, 1529))
    assert sequence_of(result) == seq[36:] + seq[:36]
    assert "start=813 refined=mitos2 shift=36 " in header_of(result)


def test_fin04o_a_start_in_another_frame_lets_it_move(tmp_path: Path) -> None:
    seq = framed("ATG", 11, 14)
    for start in (35, 37):
        result = run(tmp_path, seq, bed(start, 1529))
        assert f"refined=mitos2 shift={start} " in header_of(result)


def test_fin04p_no_start_codon_at_position_1_lets_it_move(
        tmp_path: Path) -> None:
    """The bait protein may start before the gene does: position 1 is then
    not a start codon and MITOS2's start is the better one."""
    seq = framed("CGA", 11, 15)
    result = run(tmp_path, seq, bed(36, 1529))
    assert sequence_of(result) == seq[36:] + seq[:36]
    assert "refined=mitos2 shift=36 " in header_of(result)


def test_fin04q_start_and_stop_codons_are_those_of_the_genetic_code(
        tmp_path: Path) -> None:
    """TTG starts a gene in code 5, not in code 2; AGA stops one in code 2,
    not in code 5."""
    seq = framed("TTG", 11, 16)
    result = run(tmp_path, seq, bed(36, 1529), extra=("--code", "5"))
    assert "refined=no " in header_of(result)
    result = run(tmp_path, seq, bed(36, 1529), extra=("--code", "2"))
    assert "refined=mitos2 shift=36 " in header_of(result)
    seq = framed("ATG", 11, 17)
    seq = seq[:15] + "AGA" + seq[18:]
    result = run(tmp_path, seq, bed(36, 1529), extra=("--code", "5"))
    assert "refined=no " in header_of(result)
    result = run(tmp_path, seq, bed(36, 1529), extra=("--code", "2"))
    assert "refined=mitos2 shift=36 " in header_of(result)


def test_fin04r_the_default_genetic_code_is_5(tmp_path: Path) -> None:
    seq = framed("ATT", 11, 18)
    result = run(tmp_path, seq, bed(36, 1529))
    assert "refined=no " in header_of(result)
    result = run(tmp_path, seq, bed(36, 1529), extra=("--code", "9"))
    assert "refined=mitos2 shift=36 " in header_of(result)


def test_fin04s_an_unknown_genetic_code_is_an_error(tmp_path: Path) -> None:
    seq = framed("ATG", 11, 19)
    result = run(tmp_path, seq, bed(36, 1529), extra=("--code", "7"))
    assert result.returncode == 1
    assert result.stdout == ""
    assert "no start codons known for genetic code 7" in result.stderr


def test_fin04t_lower_case_sequences_are_read_the_same(tmp_path: Path) -> None:
    seq = framed("ATG", 11, 20).lower()
    result = run(tmp_path, seq, bed(36, 1529))
    assert sequence_of(result) == seq
    assert "refined=no " in header_of(result)


def test_fin04u_an_upstream_start_is_still_followed(tmp_path: Path) -> None:
    """Only downstream moves are checked: an alternative start before
    position 1 extends the gene."""
    seq = framed("ATG", 11, 21)
    result = run(tmp_path, seq, bed(4994, 1529))
    assert "refined=mitos2 shift=-6 " in header_of(result)
