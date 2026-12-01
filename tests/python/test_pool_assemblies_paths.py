"""Tests for bin/pool_assemblies.py, unique names (ASM-11): a contig name
repeated within one assembler's output (GetOrganelle's repeat-pattern
paths, concatenated) gets a _pN suffix per occurrence."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "pool_assemblies.py"


def pool(tmp_path: Path, assemblies: dict[str, str]) -> list[str]:
    args = [sys.executable, str(SCRIPT)]
    for name, fasta in assemblies.items():
        (tmp_path / f"{name}.fa").write_text(fasta)
        args.append(f"{name}={tmp_path / f'{name}.fa'}")
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return [line[1:] for line in result.stdout.splitlines()
            if line.startswith(">")]


def test_asm11a_repeated_names_get_a_path_suffix(tmp_path: Path) -> None:
    """ASM-11a three paths sharing scaffold names: each occurrence is
    numbered in file order; the rest of the header is kept."""
    fasta = "".join(f">scaffold_2--106814+ path={k}\nACGT\n"
                    f">scaffold_1--15+\nGG\n" for k in (1, 2, 3))
    headers = pool(tmp_path, {"getorganelle": fasta})
    assert headers == [
        "getorganelle:scaffold_2--106814+_p1 path=1",
        "getorganelle:scaffold_1--15+_p1",
        "getorganelle:scaffold_2--106814+_p2 path=2",
        "getorganelle:scaffold_1--15+_p2",
        "getorganelle:scaffold_2--106814+_p3 path=3",
        "getorganelle:scaffold_1--15+_p3",
    ]


def test_asm11b_unique_names_unchanged(tmp_path: Path) -> None:
    """ASM-11b a name that occurs once keeps it, even next to a repeated
    one; names are counted per assembler, not across the pool."""
    headers = pool(tmp_path, {
        "getorganelle": ">a\nAC\n>b circular\nAC\n>a\nAC\n",
        "megahit": ">a len=2\nAC\n"})
    assert headers == ["getorganelle:a_p1", "getorganelle:b circular",
                       "getorganelle:a_p2", "megahit:a len=2"]


def test_asm11c_empty_records_do_not_count(tmp_path: Path) -> None:
    """ASM-11c an empty record is dropped (ASM-06) and does not make a
    name repeated."""
    headers = pool(tmp_path, {"getorganelle": ">a\n\n>a\nACGT\n"})
    assert headers == ["getorganelle:a"]
