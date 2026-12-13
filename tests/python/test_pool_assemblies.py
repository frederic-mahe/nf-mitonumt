"""Tests for bin/pool_assemblies.py (ASM-06): the contigs of a sample's
whole-set assemblies go into one FASTA for the mito-contig selection
(ASM-02), each named after its assembler."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "pool_assemblies.py"


def run(tmp_path: Path, assemblies: dict[str, str]
        ) -> subprocess.CompletedProcess:
    args = []
    for name, text in assemblies.items():
        path = tmp_path / f"s.all.{name}.fasta"
        path.write_text(text)
        args += [f"{name}={path}"]
    return subprocess.run([sys.executable, str(SCRIPT), *args],
                          capture_output=True, text=True)


def test_asm06a_contigs_are_prefixed_with_their_assembler(
        tmp_path: Path) -> None:
    result = run(tmp_path, {
        "flye": ">contig_1 circular=true\nACGT\nACGT\n",
        "canu": ">tig00000001 len=8 suggestCircular=no\nTTTTGGGG\n"})
    assert result.returncode == 0, result.stderr
    assert result.stdout == (">canu:tig00000001 len=8 suggestCircular=no\n"
                             "TTTTGGGG\n"
                             ">flye:contig_1 circular=true\nACGTACGT\n")


def test_asm06b_order_is_by_assembler_name_whatever_the_argument_order(
        tmp_path: Path) -> None:
    a = run(tmp_path, {"raven": ">u1\nAA\n", "canu": ">t1\nCC\n"}).stdout
    b = run(tmp_path, {"canu": ">t1\nCC\n", "raven": ">u1\nAA\n"}).stdout
    assert a == b
    assert a.index(">canu:") < a.index(">raven:")


def test_asm06c_empty_assemblies_add_nothing(tmp_path: Path) -> None:
    result = run(tmp_path, {"raven": "", "flye": ">contig_1\nACGT\n"})
    assert result.returncode == 0
    assert result.stdout == ">flye:contig_1\nACGT\n"


def test_asm06d_no_contig_at_all_is_an_error(tmp_path: Path) -> None:
    result = run(tmp_path, {"raven": "", "canu": ""})
    assert result.returncode == 1
    assert "no contig in any assembly" in result.stderr


def test_asm06e_arguments_must_be_name_equals_path(tmp_path: Path) -> None:
    result = subprocess.run([sys.executable, str(SCRIPT), "justapath.fa"],
                            capture_output=True, text=True)
    assert result.returncode != 0
