"""Tests for the read-clipping veto of bin/select_mito_contig.py (ASM-10,
D33): with --clipping, a candidate whose clipped fraction reaches
--max-clip-fraction ranks below every unflagged candidate, and the report
gains clip_fraction and clip_flag columns."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "select_mito_contig.py"
GENES = ["atp6", "atp8", "cob", "cox1", "cox2", "cox3", "nad1", "nad2",
         "nad3", "nad4", "nad4l", "nad5", "nad6"]


def hits(contig: str, n: int = 13) -> str:
    return "".join(f"{contig}\tACC|{g}|P1\t90\n" for g in GENES[:n])


def run(tmp_path: Path, contigs: list[tuple[str, int]],
        fractions: dict[str, str], max_fraction: str = "0.2"
        ) -> tuple[str, list[dict[str, str]]]:
    (tmp_path / "d.fa").write_text("".join(
        f">{header}\n{'A' * length}\n" for header, length in contigs))
    (tmp_path / "h.tsv").write_text("".join(
        hits(header.split()[0]) for header, _ in contigs))
    clip = ["contig\tlength\tcircular\tends\twindow_start\twindow_ends\t"
            "window_clipped\tclip_fraction"]
    for name, fraction in fractions.items():
        clip.append(f"{name}\t0\tno\t100\t1\t40\t0\t{fraction}")
    (tmp_path / "c.tsv").write_text("\n".join(clip) + "\n")
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "d.fa"),
         "--hits", str(tmp_path / "h.tsv"),
         "--report", str(tmp_path / "r.tsv"),
         "--clipping", str(tmp_path / "c.tsv"),
         "--max-clip-fraction", max_fraction],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    chosen = result.stdout.splitlines()[0][1:].split()[0]
    lines = (tmp_path / "r.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    return chosen, [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def test_asm10k_flagged_circular_loses_to_clean_linear(tmp_path: Path) -> None:
    """ASM-10k the kohli case: the circular candidate is flagged, the
    linear clean one is chosen."""
    chosen, report = run(tmp_path,
                         [("circ circular=true", 15577), ("lin", 15658)],
                         {"circ": "0.313", "lin": "0.090"})
    assert chosen == "lin"
    assert list(report[0]) == ["contig", "length", "circular", "pcgs",
                               "selected", "clip_fraction", "clip_flag"]
    rows = {r["contig"]: r for r in report}
    assert (rows["circ"]["clip_fraction"], rows["circ"]["clip_flag"]) == (
        "0.313", "yes")
    assert (rows["lin"]["clip_fraction"], rows["lin"]["clip_flag"]) == (
        "0.090", "no")


def test_asm10l_threshold_is_reached_inclusive(tmp_path: Path) -> None:
    """ASM-10l a fraction equal to the threshold is flagged; just below
    it is not."""
    chosen, _ = run(tmp_path, [("circ circular=true", 15000), ("lin", 15000)],
                    {"circ": "0.200", "lin": "0.0"})
    assert chosen == "lin"
    chosen, _ = run(tmp_path, [("circ circular=true", 15000), ("lin", 15000)],
                    {"circ": "0.199", "lin": "0.0"})
    assert chosen == "circ"


def test_asm10m_all_flagged_usual_order(tmp_path: Path) -> None:
    """ASM-10m when every candidate is flagged, the usual order applies
    among them (circular first)."""
    chosen, _ = run(tmp_path, [("circ circular=true", 15000), ("lin", 16000)],
                    {"circ": "0.5", "lin": "0.4"})
    assert chosen == "circ"


def test_asm10n_threshold_option(tmp_path: Path) -> None:
    """ASM-10n --max-clip-fraction sets the threshold."""
    chosen, _ = run(tmp_path, [("circ circular=true", 15000), ("lin", 15000)],
                    {"circ": "0.313", "lin": "0.09"}, max_fraction="0.35")
    assert chosen == "circ"


def test_asm10o_contig_missing_from_table(tmp_path: Path) -> None:
    """ASM-10o a contig the clipping table does not list is not flagged
    and its fraction is left empty."""
    chosen, report = run(tmp_path, [("circ circular=true", 15000)], {})
    assert chosen == "circ"
    assert (report[0]["clip_fraction"], report[0]["clip_flag"]) == ("", "no")
