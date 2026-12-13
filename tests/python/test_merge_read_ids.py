"""Tests for bin/merge_read_ids.py (RCR-03): the candidate reads are the
union of the bait hits, sorted and unique, with a count table."""

import random
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "merge_read_ids.py"


def run(tmp_path: Path, baits: dict[str, str],
        order: list[str] | None = None) -> subprocess.CompletedProcess:
    args = []
    for name in order or list(baits):
        (tmp_path / f"{name}.txt").write_text(baits[name])
        args += ["--bait", f"{name}={tmp_path / f'{name}.txt'}"]
    return subprocess.run([sys.executable, str(SCRIPT), *args,
                           "--ids", str(tmp_path / "ids"),
                           "--counts", str(tmp_path / "counts")],
                          capture_output=True, text=True)


DIAMOND = ("r3\tNC_1|cox1|YP_1\t90.1\t200\t1\t600\t1\t200\t1e-50\t300\n"
           "r1\tNC_1|nad5|YP_2\t70.0\t100\t1\t300\t5\t105\t1e-20\t120\n"
           "r3\tNC_2|cox1|YP_3\t88.0\t200\t1\t600\t1\t200\t1e-49\t290\n")
PAF = ("r2\t900\t0\t900\t+\tbait\t17000\t0\t900\t850\t900\t60\n"
       "r3\t700\t0\t700\t+\tbait\t17000\t0\t700\t650\t700\t60\n")


def test_rcr03a_union_is_sorted_and_unique(tmp_path: Path) -> None:
    result = run(tmp_path, {"protein": DIAMOND, "nucleotide": PAF})
    assert result.returncode == 0, result.stderr
    assert (tmp_path / "ids").read_text() == "r1\nr2\nr3\n"


def test_rcr03b_count_table(tmp_path: Path) -> None:
    run(tmp_path, {"protein": DIAMOND, "nucleotide": PAF})
    assert (tmp_path / "counts").read_text() == (
        "set\treads\n"
        "bait:nucleotide\t2\n"
        "bait:protein\t2\n"
        "only:nucleotide+protein\t1\n"
        "only:nucleotide\t1\n"
        "only:protein\t1\n"
        "union\t3\n")


def test_rcr03c_one_bait_alone(tmp_path: Path) -> None:
    run(tmp_path, {"protein": DIAMOND})
    assert (tmp_path / "ids").read_text() == "r1\nr3\n"
    assert (tmp_path / "counts").read_text() == (
        "set\treads\nbait:protein\t2\nonly:protein\t2\nunion\t2\n")


def test_rcr03d_empty_hit_tables(tmp_path: Path) -> None:
    result = run(tmp_path, {"protein": "", "nucleotide": ""})
    assert result.returncode == 0
    assert (tmp_path / "ids").read_text() == ""
    assert (tmp_path / "counts").read_text().endswith("union\t0\n")


def test_rcr03e_input_and_option_order_do_not_matter(tmp_path: Path) -> None:
    lines = DIAMOND.splitlines(keepends=True)
    outputs = set()
    rng = random.Random(3)
    for order in (["protein", "nucleotide"], ["nucleotide", "protein"]):
        rng.shuffle(lines)
        run(tmp_path, {"protein": "".join(lines), "nucleotide": PAF}, order)
        outputs.add(((tmp_path / "ids").read_bytes(),
                     (tmp_path / "counts").read_bytes()))
    assert len(outputs) == 1


def test_rcr03f_bad_arguments(tmp_path: Path) -> None:
    result = subprocess.run([sys.executable, str(SCRIPT), "--bait", "nofile",
                             "--ids", "x", "--counts", "y"],
                            capture_output=True, text=True)
    assert result.returncode == 2
    (tmp_path / "a").write_text("r1\n")
    result = subprocess.run([sys.executable, str(SCRIPT),
                             "--bait", f"p={tmp_path / 'a'}",
                             "--bait", f"p={tmp_path / 'a'}",
                             "--ids", str(tmp_path / "x"),
                             "--counts", str(tmp_path / "y")],
                            capture_output=True, text=True)
    assert result.returncode == 1
    assert "twice" in result.stderr
