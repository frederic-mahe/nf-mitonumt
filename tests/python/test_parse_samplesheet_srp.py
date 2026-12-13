"""Tests for the sr_platform column of bin/parse_samplesheet.py (SS-05,
POL-09): a sample combined from a long-read and a short-read row keeps the
short-read row's platform, so the short reads are selected with that
platform's preset and identity cut-off."""

from pathlib import Path

import parse_samplesheet as ps

HEADER = "sample,biosample,platform,reads_1,reads_2,genetic_code"


def sheet(tmp_path: Path, lines: list[str]) -> Path:
    for name in ("clr.fq.gz", "ont.fq.gz", "ill_R1.fq.gz", "ill_R2.fq.gz"):
        (tmp_path / name).write_text("@r\nACGT\n+\nIIII\n")
    path = tmp_path / "s.csv"
    path.write_text("\n".join([HEADER] + lines) + "\n")
    return path


def test_ss05g_a_combined_sample_keeps_the_short_read_platform(
        tmp_path: Path) -> None:
    result = ps.parse_samplesheet(sheet(tmp_path, [
        "s1,B1,illumina,ill_R1.fq.gz,ill_R2.fq.gz,",
        "s1,B1,pacbio_clr,clr.fq.gz,,"]), 5, False)
    assert result.errors == []
    assert result.rows[0].sr_platform == "illumina"


def test_ss05h_a_single_row_has_no_short_read_platform(
        tmp_path: Path) -> None:
    result = ps.parse_samplesheet(sheet(tmp_path, [
        "s1,B1,ont,ont.fq.gz,,"]), 5, False)
    assert result.rows[0].sr_platform == ""


def test_ss05i_the_column_follows_the_short_reads(tmp_path: Path) -> None:
    """After sr_reads_2, so genetic_code stays the last column."""
    result = ps.parse_samplesheet(sheet(tmp_path, [
        "s1,B1,illumina,ill_R1.fq.gz,ill_R2.fq.gz,",
        "s1,B1,ont,ont.fq.gz,,"]), 5, False)
    lines = ps.render(result.rows).splitlines()
    assert lines[0].split("\t")[-3:] == ["sr_reads_2", "sr_platform",
                                         "genetic_code"]
    assert lines[1].split("\t")[-2:] == ["illumina", "5"]
