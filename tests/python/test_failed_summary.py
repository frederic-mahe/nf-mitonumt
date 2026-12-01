"""Tests for bin/failed_summary.py (RPT-03): the summary row of a sample
that produced neither a mitogenome nor a partial result."""

import subprocess
import sys
from pathlib import Path

import sample_summary

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "failed_summary.py"


def run(tmp_path: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, str(SCRIPT), *args,
                           "--out", str(tmp_path / "s.tsv")],
                          capture_output=True, text=True)


def test_rpt03b_row_with_the_summary_columns(tmp_path: Path) -> None:
    """RPT-03b the RPT-01 header, the sample, the reason as source, the
    other fields empty."""
    result = run(tmp_path, "--sample", "s1", "--source", "failed_assembly")
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "s.tsv").read_text().splitlines()
    assert lines[0].split("\t") == sample_summary.COLUMNS
    row = dict(zip(sample_summary.COLUMNS, lines[1].split("\t")))
    assert (row["sample"], row["source"]) == ("s1", "failed_assembly")
    assert all(v == "" for k, v in row.items()
               if k not in ("sample", "source"))
    assert len(lines) == 2


def test_rpt03c_only_known_reasons(tmp_path: Path) -> None:
    """RPT-03c the reason is failed_assembly or failed."""
    result = run(tmp_path, "--sample", "s1", "--source", "failed")
    assert result.returncode == 0
    result = run(tmp_path, "--sample", "s1", "--source", "oops")
    assert result.returncode != 0
