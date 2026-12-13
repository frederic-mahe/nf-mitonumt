"""Tests for bin/coi_assign.py (COI-04, D38): from the vsearch
--usearch_global hits of the amplicons (query, target, %id) against the
sample's own amplicon and the references: `mito` when the best hit is the
sample's amplicon at >= --mito-identity; else the best reference at >=
--min-identity; every other read goes to clustering."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "coi_assign.py"
COLUMNS = ["read", "group", "kind", "identity"]


def run(tmp_path: Path, hits: list[str], reads: list[str]
        ) -> tuple[dict[str, dict[str, str]], list[str]]:
    (tmp_path / "h.tsv").write_text("".join(hits))
    (tmp_path / "r.fa").write_text("".join(f">{r}\nACGT\n" for r in reads))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--hits", str(tmp_path / "h.tsv"),
         "--reads", str(tmp_path / "r.fa"), "--sample", "s1",
         "--mito-identity", "0.95", "--min-identity", "0.93",
         "--out", str(tmp_path / "a.tsv"),
         "--out-unassigned", str(tmp_path / "u.fa")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "a.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    rows = {r["read"]: r for r in
            (dict(zip(COLUMNS, x.split("\t"))) for x in out[1:])}
    unassigned = [x[1:] for x in (tmp_path / "u.fa").read_text().splitlines()
                  if x.startswith(">")]
    return rows, unassigned


def test_coi04a_classes(tmp_path: Path) -> None:
    """COI-04a mito, reference, and the rest to clustering."""
    rows, unassigned = run(tmp_path, [
        "r_mito\ts1_mito\t99.1\n", "r_mito\tOTU7\t99.1\n",
        "r_ref\tOTU14\t96.0\n", "r_ref\ts1_mito\t88.0\n",
        "r_div\tOTU2\t91.0\n",
    ], ["r_mito", "r_ref", "r_div", "r_none"])
    assert rows["r_mito"] == {"read": "r_mito", "group": "s1_mito",
                              "kind": "mito", "identity": "0.991"}
    assert (rows["r_ref"]["group"], rows["r_ref"]["kind"]) == (
        "OTU14", "reference")
    assert unassigned == ["r_div", "r_none"]
    assert "r_div" not in rows


def test_coi04b_mito_below_its_cut(tmp_path: Path) -> None:
    """COI-04b best hit the sample's amplicon at 94% (< 95%): the best
    reference at >= 93% takes the read; without one it is clustered."""
    rows, unassigned = run(tmp_path, [
        "r1\ts1_mito\t94.0\n", "r1\tOTU9\t93.5\n",
        "r2\ts1_mito\t94.0\n",
    ], ["r1", "r2"])
    assert rows["r1"]["group"] == "OTU9"
    assert rows["r1"]["kind"] == "reference"
    assert unassigned == ["r2"]


def test_coi04c_ties(tmp_path: Path) -> None:
    """COI-04c equal identity: the sample's amplicon first, then the
    reference name."""
    rows, _ = run(tmp_path, [
        "r1\tOTU7\t99.0\n", "r1\ts1_mito\t99.0\n",
        "r2\tOTU8\t96.0\n", "r2\tOTU12\t96.0\n",
    ], ["r1", "r2"])
    assert rows["r1"]["kind"] == "mito"
    assert rows["r2"]["group"] == "OTU12"
