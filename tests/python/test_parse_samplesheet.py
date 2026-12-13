"""Tests for bin/parse_samplesheet.py (SS-01..SS-08).

Each test builds its samplesheet and read files in pytest's tmp_path, so
nothing touches tests/fixtures/. Read files only need to exist: the parser
checks existence, never content.
"""

import subprocess
import sys
from pathlib import Path

import pytest

import parse_samplesheet as ps

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "parse_samplesheet.py"

HEADER = "sample,biosample,platform,reads_1,reads_2,genetic_code"
OUT_HEADER = ("sample\tbiosample\tplatform\treads_1\treads_2"
              "\tsr_reads_1\tsr_reads_2\tsr_platform\tgenetic_code")


def touch(directory: Path, *names: str) -> None:
    for name in names:
        (directory / name).write_text("@r\nACGT\n+\nIIII\n")


def write_sheet(directory: Path, lines: list[str],
                name: str = "samplesheet.csv") -> Path:
    path = directory / name
    path.write_text("\n".join(lines) + "\n")
    return path


def parse(path: Path, genetic_code: int = 5,
          force_combine: bool = False) -> ps.Result:
    return ps.parse_samplesheet(path, genetic_code, force_combine)


@pytest.fixture
def reads(tmp_path: Path) -> Path:
    touch(tmp_path, "ont.fq.gz", "clr.fq.gz", "hifi.fq.gz",
          "ill_R1.fq.gz", "ill_R2.fq.gz")
    return tmp_path


# ------------------------------------------------------------------ SS-01


def test_ss01a_csv_is_accepted(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,"])
    result = parse(sheet)
    assert result.errors == []
    assert [r.sample for r in result.rows] == ["s1"]


def test_ss01b_tsv_is_detected_from_the_header(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER.replace(",", "\t"),
                                "s1\tB1\tont\tont.fq.gz\t\t"],
                        name="samplesheet.txt")
    result = parse(sheet)
    assert result.errors == []
    assert result.rows[0].reads_1 == str(reads / "ont.fq.gz")


def test_ss01c_missing_required_column_is_named(reads: Path) -> None:
    sheet = write_sheet(reads, ["sample,platform,reads_1",
                                "s1,ont,ont.fq.gz"])
    result = parse(sheet)
    assert any("missing required column 'biosample'" in e
               for e in result.errors)


def test_ss01d_unknown_column_is_named(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER + ",rnaseq",
                                "s1,B1,ont,ont.fq.gz,,,x"])
    result = parse(sheet)
    assert any("unknown column 'rnaseq'" in e for e in result.errors)


def test_ss01e_optional_columns_may_be_absent(reads: Path) -> None:
    sheet = write_sheet(reads, ["sample,biosample,platform,reads_1",
                                "s1,B1,ont,ont.fq.gz"])
    result = parse(sheet)
    assert result.errors == []
    assert result.rows[0].genetic_code == 5


def test_ss01f_duplicated_column_is_rejected(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER + ",sample",
                                "s1,B1,ont,ont.fq.gz,,,s1"])
    result = parse(sheet)
    assert any("duplicated column 'sample'" in e for e in result.errors)


def test_ss01g_a_sheet_without_rows_is_rejected(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER])
    result = parse(sheet)
    assert any("no sample rows" in e for e in result.errors)


def test_ss01h_an_empty_file_is_rejected(tmp_path: Path) -> None:
    sheet = tmp_path / "empty.csv"
    sheet.write_text("")
    result = parse(sheet)
    assert result.errors and "empty" in result.errors[0]


def test_ss01i_blank_lines_and_padding_are_ignored(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "", " s1 , B1 , ont , ont.fq.gz ,,",
                                ""])
    result = parse(sheet)
    assert result.errors == []
    assert result.rows[0].sample == "s1"


def test_ss01j_a_row_with_too_many_cells_is_rejected(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,,extra"])
    result = parse(sheet)
    assert any("line 2" in e and "7 cells" in e for e in result.errors)


def test_ss01k_a_byte_order_mark_is_tolerated(reads: Path) -> None:
    sheet = reads / "bom.csv"
    sheet.write_text("﻿" + HEADER + "\ns1,B1,ont,ont.fq.gz,,\n")
    result = parse(sheet)
    assert result.errors == []


# ------------------------------------------------------------------ SS-02


@pytest.mark.parametrize("platform,read", [
    ("ont", "ont.fq.gz"),
    ("pacbio_clr", "clr.fq.gz"),
    ("pacbio_hifi", "hifi.fq.gz"),
    ("illumina", "ill_R1.fq.gz"),
])
def test_ss02a_every_platform_is_accepted(reads: Path, platform: str,
                                          read: str) -> None:
    sheet = write_sheet(reads, [HEADER, f"s1,B1,{platform},{read},,"])
    result = parse(sheet)
    assert result.errors == []
    assert result.rows[0].platform == platform


@pytest.mark.parametrize("platform", ["nanopore", "ONT", "pacbio", ""])
def test_ss02b_other_platforms_are_rejected_naming_the_row(
        reads: Path, platform: str) -> None:
    sheet = write_sheet(reads, [HEADER, "s0,B0,ont,ont.fq.gz,,",
                                f"s1,B1,{platform},ont.fq.gz,,"])
    result = parse(sheet)
    assert any("line 3" in e and "platform" in e for e in result.errors)
    assert not any("line 2" in e for e in result.errors)


# ------------------------------------------------------------------ SS-03


@pytest.mark.parametrize("name", ["s1", "Dorylus_Boundou", "F192.v3",
                                  "a-b_c.d", "9x"])
def test_ss03a_valid_sample_names(reads: Path, name: str) -> None:
    sheet = write_sheet(reads, [HEADER, f"{name},B1,ont,ont.fq.gz,,"])
    assert parse(sheet).errors == []


@pytest.mark.parametrize("name", ["", ".hidden", "_x", "-x", "a b",
                                  "a/b", "é", "a;b"])
def test_ss03b_invalid_sample_names_are_rejected(reads: Path,
                                                 name: str) -> None:
    sheet = write_sheet(reads, [HEADER, f"{name},B1,ont,ont.fq.gz,,"])
    result = parse(sheet)
    assert any("line 2" in e and "sample" in e for e in result.errors)


# ------------------------------------------------------------------ SS-04


def test_ss04a_reads_1_must_exist(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,missing.fq.gz,,"])
    result = parse(sheet)
    assert any("line 2" in e and "reads_1" in e and "missing.fq.gz" in e
               for e in result.errors)


def test_ss04b_reads_1_is_required(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,,,"])
    result = parse(sheet)
    assert any("line 2" in e and "reads_1" in e for e in result.errors)


def test_ss04c_relative_paths_resolve_against_the_sheet(
        reads: Path, tmp_path_factory: pytest.TempPathFactory,
        monkeypatch: pytest.MonkeyPatch) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,"])
    elsewhere = tmp_path_factory.mktemp("elsewhere")
    monkeypatch.chdir(elsewhere)
    result = parse(sheet)
    assert result.errors == []
    assert result.rows[0].reads_1 == str(reads / "ont.fq.gz")


def test_ss04d_absolute_paths_are_kept(reads: Path,
                                       tmp_path_factory:
                                       pytest.TempPathFactory) -> None:
    other = tmp_path_factory.mktemp("other")
    touch(other, "abs.fq.gz")
    sheet = write_sheet(reads, [HEADER, f"s1,B1,ont,{other}/abs.fq.gz,,"])
    result = parse(sheet)
    assert result.rows[0].reads_1 == str(other / "abs.fq.gz")


def test_ss04e_illumina_single_end_is_allowed(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,illumina,ill_R1.fq.gz,,"])
    result = parse(sheet)
    assert result.errors == []
    assert result.rows[0].reads_2 == ""


def test_ss04f_illumina_reads_2_must_exist_when_given(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER,
                                "s1,B1,illumina,ill_R1.fq.gz,nope.fq.gz,"])
    result = parse(sheet)
    assert any("reads_2" in e and "nope.fq.gz" in e for e in result.errors)


def test_ss04g_illumina_paired_end(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER,
                                "s1,B1,illumina,ill_R1.fq.gz,ill_R2.fq.gz,"])
    row = parse(sheet).rows[0]
    assert row.reads_2 == str(reads / "ill_R2.fq.gz")


@pytest.mark.parametrize("platform", ["ont", "pacbio_clr", "pacbio_hifi"])
def test_ss04h_reads_2_is_forbidden_for_long_reads(reads: Path,
                                                   platform: str) -> None:
    sheet = write_sheet(reads, [HEADER,
                                f"s1,B1,{platform},ont.fq.gz,clr.fq.gz,"])
    result = parse(sheet)
    assert any("line 2" in e and "reads_2" in e for e in result.errors)


def test_ss04i_a_directory_is_not_a_read_file(reads: Path) -> None:
    (reads / "adir").mkdir()
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,adir,,"])
    result = parse(sheet)
    assert any("reads_1" in e for e in result.errors)


# ------------------------------------------------------------------ SS-05


def test_ss05a_two_long_read_rows_are_rejected(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,",
                                "s1,B1,pacbio_clr,clr.fq.gz,,"])
    result = parse(sheet)
    assert any("'s1'" in e and "long-read" in e for e in result.errors)


def test_ss05b_two_short_read_rows_are_rejected(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,illumina,ill_R1.fq.gz,,",
                                "s1,B1,illumina,ill_R2.fq.gz,,"])
    result = parse(sheet)
    assert any("'s1'" in e and "short-read" in e for e in result.errors)


def test_ss05c_long_plus_short_rows_combine(reads: Path) -> None:
    sheet = write_sheet(reads, [
        HEADER,
        "s1,B1,illumina,ill_R1.fq.gz,ill_R2.fq.gz,",
        "s1,B1,pacbio_clr,clr.fq.gz,,"])
    result = parse(sheet)
    assert result.errors == []
    assert len(result.rows) == 1
    row = result.rows[0]
    assert row.platform == "pacbio_clr"
    assert row.reads_1 == str(reads / "clr.fq.gz")
    assert row.reads_2 == ""
    assert row.sr_reads_1 == str(reads / "ill_R1.fq.gz")
    assert row.sr_reads_2 == str(reads / "ill_R2.fq.gz")
    assert row.short_read_polishing


def test_ss05d_a_single_row_has_no_short_read_polishing(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,illumina,ill_R1.fq.gz,,"])
    row = parse(sheet).rows[0]
    assert not row.short_read_polishing
    assert row.sr_reads_1 == ""


# ------------------------------------------------------------------ SS-06


def test_ss06a_different_biosamples_are_refused(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,",
                                "s1,B2,illumina,ill_R1.fq.gz,,"])
    result = parse(sheet)
    assert any("'s1'" in e and "biosample" in e for e in result.errors)


def test_ss06b_empty_biosamples_are_refused(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,,ont,ont.fq.gz,,",
                                "s1,,illumina,ill_R1.fq.gz,,"])
    result = parse(sheet)
    assert any("'s1'" in e and "biosample" in e for e in result.errors)


def test_ss06c_force_combine_downgrades_to_a_warning(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,",
                                "s1,B2,illumina,ill_R1.fq.gz,,"])
    result = parse(sheet, force_combine=True)
    assert result.errors == []
    assert any("'s1'" in w for w in result.warnings)
    assert result.rows[0].short_read_polishing


def test_ss06d_a_single_row_may_have_an_empty_biosample(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,,ont,ont.fq.gz,,"])
    result = parse(sheet)
    assert result.errors == []
    assert result.warnings == []


# ------------------------------------------------------------------ SS-07


@pytest.mark.parametrize("code", ["1", "2", "5", "9", "13", "33"])
def test_ss07a_ncbi_tables_are_accepted(reads: Path, code: str) -> None:
    sheet = write_sheet(reads, [HEADER, f"s1,B1,ont,ont.fq.gz,,{code}"])
    result = parse(sheet)
    assert result.errors == []
    assert result.rows[0].genetic_code == int(code)


@pytest.mark.parametrize("code", ["0", "7", "8", "17", "20", "34", "5.0",
                                  "abc", "-5"])
def test_ss07b_other_values_are_rejected(reads: Path, code: str) -> None:
    sheet = write_sheet(reads, [HEADER, f"s1,B1,ont,ont.fq.gz,,{code}"])
    result = parse(sheet)
    assert any("line 2" in e and "genetic_code" in e for e in result.errors)


def test_ss07c_the_default_code_applies_to_empty_cells(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,"])
    assert parse(sheet, genetic_code=2).rows[0].genetic_code == 2


def test_ss07d_conflicting_codes_in_a_pair_are_rejected(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,5",
                                "s1,B1,illumina,ill_R1.fq.gz,,2"])
    result = parse(sheet)
    assert any("'s1'" in e and "genetic_code" in e for e in result.errors)


def test_ss07e_an_invalid_default_is_rejected(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,"])
    result = parse(sheet, genetic_code=7)
    assert any("genetic_code" in e for e in result.errors)


# ------------------------------------------------------------------ SS-08


def test_ss08a_output_columns_and_row_order(reads: Path) -> None:
    sheet = write_sheet(reads, [
        HEADER,
        "zeta,B1,ont,ont.fq.gz,,",
        "alpha,B2,illumina,ill_R1.fq.gz,ill_R2.fq.gz,",
        "mid,B3,pacbio_hifi,hifi.fq.gz,,"])
    text = ps.render(parse(sheet).rows)
    lines = text.splitlines()
    assert lines[0] == OUT_HEADER
    assert [line.split("\t")[0] for line in lines[1:]] == [
        "zeta", "alpha", "mid"]
    assert text.endswith("\n")


def test_ss08b_a_pair_takes_the_position_of_its_first_row(
        reads: Path) -> None:
    sheet = write_sheet(reads, [
        HEADER,
        "pair,B1,illumina,ill_R1.fq.gz,,",
        "solo,B2,ont,ont.fq.gz,,",
        "pair,B1,ont,ont.fq.gz,,"])
    rows = parse(sheet).rows
    assert [r.sample for r in rows] == ["pair", "solo"]


def test_ss08c_the_cli_output_is_byte_identical(reads: Path) -> None:
    sheet = write_sheet(reads, [
        HEADER,
        "s2,B2,ont,ont.fq.gz,,",
        "s1,B1,illumina,ill_R1.fq.gz,ill_R2.fq.gz,2",
        "s1,B1,pacbio_clr,clr.fq.gz,,2"])
    runs = [subprocess.run([sys.executable, str(SCRIPT), str(sheet)],
                           capture_output=True, check=True)
            for _ in range(2)]
    assert runs[0].stdout == runs[1].stdout
    assert runs[0].stdout.decode().splitlines()[0] == OUT_HEADER
    expected = (
        f"s2\tB2\tont\t{reads}/ont.fq.gz\t\t\t\t\t5\n"
        f"s1\tB1\tpacbio_clr\t{reads}/clr.fq.gz\t\t"
        f"{reads}/ill_R1.fq.gz\t{reads}/ill_R2.fq.gz\tillumina\t2\n")
    assert runs[0].stdout.decode() == OUT_HEADER + "\n" + expected


# ----------------------------------------------- CLI (SS-01..SS-07, WF-03)


def test_ss01l_cli_reports_every_error_and_exits_1(reads: Path) -> None:
    """WF-03: every problem is listed, not only the first one."""
    sheet = write_sheet(reads, [HEADER,
                                "bad name,B1,ont,ont.fq.gz,,",
                                "s2,B2,nanopore,ont.fq.gz,,",
                                "s3,B3,ont,missing.fq.gz,,9999"])
    proc = subprocess.run([sys.executable, str(SCRIPT), str(sheet)],
                          capture_output=True, text=True)
    assert proc.returncode == 1
    assert proc.stdout == ""
    errors = [line for line in proc.stderr.splitlines()
              if line.startswith("ERROR: ")]
    assert len(errors) == 4
    assert any("line 2" in e for e in errors)
    assert any("line 3" in e for e in errors)
    assert sum("line 4" in e for e in errors) == 2


def test_ss06e_cli_prints_warnings_and_exits_0(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,",
                                "s1,B2,illumina,ill_R1.fq.gz,,"])
    proc = subprocess.run([sys.executable, str(SCRIPT), "--force-combine",
                           str(sheet)], capture_output=True, text=True)
    assert proc.returncode == 0
    assert proc.stderr.startswith("WARNING: ")
    assert "'s1'" in proc.stderr


def test_ss01m_cli_rejects_a_missing_samplesheet(tmp_path: Path) -> None:
    proc = subprocess.run([sys.executable, str(SCRIPT),
                           str(tmp_path / "nope.csv")],
                          capture_output=True, text=True)
    assert proc.returncode == 1
    assert "ERROR: " in proc.stderr
    assert "nope.csv" in proc.stderr


def test_ss07f_cli_takes_the_default_code(reads: Path) -> None:
    sheet = write_sheet(reads, [HEADER, "s1,B1,ont,ont.fq.gz,,"])
    proc = subprocess.run([sys.executable, str(SCRIPT), "--genetic-code",
                           "2", str(sheet)],
                          capture_output=True, text=True, check=True)
    assert proc.stdout.splitlines()[1].endswith("\t2")


def test_ss04j_paths_are_normalised(reads: Path) -> None:
    sub = reads / "sheets"
    sub.mkdir()
    sheet = write_sheet(sub, [HEADER, "s1,B1,ont,../ont.fq.gz,,"])
    assert parse(sheet).rows[0].reads_1 == str(reads / "ont.fq.gz")
