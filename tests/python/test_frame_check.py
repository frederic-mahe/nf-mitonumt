"""Tests for bin/frame_check.py (CUR-05, D32): for each protein-coding gene
of MITOS2's BED (pieces merged by name) with stop codons inside its frame,
the smallest set of homopolymers whose lengths, changed by one base each,
restore the frame, reported when the reads support every change."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "frame_check.py"

# A toy protein-coding gene, intact under code 5 (stops TAA, TAG): a T7 run
# in frame (TTT TTT TGC), then a block whose two shifted frames hold stops
# (CTA AGT AGC; +1: TAA, +2: TAG), then a stop codon.
BLOCK = "CTAAGTAGC" * 4
GENE = "ATG" + "GCC" * 3 + "T" * 7 + "GC" + BLOCK + "TAA"
LEFT = "GACTGACTGA"
RIGHT = "CAGTCAGTCA"
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(sequence: str) -> str:
    return sequence.translate(COMP)[::-1]


def bed_line(start: int, end: int, name: str, strand: str = "+") -> str:
    return f"mito\t{start}\t{end}\t{name}\t100.0\t{strand}\n"


def table(rows: list[tuple[int, str, int, str]]) -> str:
    """A homopolymer table (CUR-01 columns) with the given read counts."""
    lines = ["position\tbase\tlength\tgene\treads\tcounts\tshorter\t"
             "longer\tflag"]
    for position, base, length, counts in rows:
        total = sum(int(c.split(":")[1]) for c in counts.split(",") if c)
        lines.append(f"{position}\t{base}\t{length}\t\t{total}\t{counts}\t"
                     f"0.000\t0.000\t")
    return "\n".join(lines) + "\n"


def run(tmp_path: Path, sequence: str, bed: str, code: int = 5,
        long_table: str = "", short_table: str = "",
        min_run: int = 6) -> list[dict[str, str]]:
    (tmp_path / "m.fa").write_text(f">mito\n{sequence}\n")
    (tmp_path / "a.bed").write_text(bed)
    args = [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
            "--bed", str(tmp_path / "a.bed"), "--code", str(code),
            "--min-run", str(min_run), "--out", str(tmp_path / "f.tsv")]
    if long_table:
        (tmp_path / "long.tsv").write_text(long_table)
        args += ["--long-table", str(tmp_path / "long.tsv")]
    if short_table:
        (tmp_path / "short.tsv").write_text(short_table)
        args += ["--short-table", str(tmp_path / "short.tsv")]
    result = subprocess.run(args, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    lines = (tmp_path / "f.tsv").read_text().splitlines()
    header = lines[0].split("\t")
    assert header == ["gene", "strand", "start", "end", "pieces", "stops",
                      "status", "sets", "changes", "weakest",
                      "long_counts", "short_counts"]
    return [dict(zip(header, line.split("\t"))) for line in lines[1:]]


def shifted(gene: str = GENE, delta: int = -1) -> str:
    """The gene with its T7 run one base shorter (or longer)."""
    i = gene.index("T" * 7)
    return gene[:i] + "T" * (7 + delta) + gene[i + 7:]


def test_cur05a_intact_gene_no_row(tmp_path: Path) -> None:
    """CUR-05a an intact gene gets no row (header only)."""
    sequence = LEFT + GENE + RIGHT
    bed = bed_line(len(LEFT), len(LEFT) + len(GENE), "cox3")
    assert run(tmp_path, sequence, bed) == []


def test_cur05b_one_short_run_restored(tmp_path: Path) -> None:
    """CUR-05b a T6 that should be T7: one change restores the frame,
    reported with the long-read counts when >= 2 reads say T7."""
    gene = shifted()
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "cox3")
    position = start + gene.index("T" * 6) + 1
    rows = run(tmp_path, sequence, bed,
               long_table=table([(position, "T", 6, "5:3,6:20,7:2")]))
    assert len(rows) == 1
    row = rows[0]
    assert row["gene"] == "cox3" and row["strand"] == "+"
    assert (row["start"], row["end"]) == (str(start + 1),
                                          str(start + len(gene)))
    assert row["pieces"] == "1"
    assert int(row["stops"]) > 0
    assert row["status"] == "restored"
    assert row["sets"] == "1"
    assert row["changes"] == f"{position}:T6>7"
    assert row["weakest"] == "0.080"   # 2 of 25 spanning reads say T7
    assert row["long_counts"] == "5:3,6:20,7:2"
    assert row["short_counts"] == ""


def test_cur05c_one_read_is_not_enough(tmp_path: Path) -> None:
    """CUR-05c a change carried by a single read is not reported: one
    no_supported_set row giving the number of sets the frame allows."""
    gene = shifted()
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "cox3")
    position = start + gene.index("T" * 6) + 1
    rows = run(tmp_path, sequence, bed,
               long_table=table([(position, "T", 6, "6:20,7:1")]))
    assert len(rows) == 1
    assert rows[0]["status"] == "no_supported_set"
    assert rows[0]["sets"] == "1"
    assert rows[0]["changes"] == ""
    # without any read table, nothing is supported either
    rows = run(tmp_path, sequence, bed)
    assert [r["status"] for r in rows] == ["no_supported_set"]


def test_cur05d_one_base_too_long(tmp_path: Path) -> None:
    """CUR-05d a T8 that should be T7: the change is -1."""
    gene = shifted(delta=1)
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "nad5")
    position = start + gene.index("T" * 8) + 1
    rows = run(tmp_path, sequence, bed,
               long_table=table([(position, "T", 8, "7:4,8:30")]))
    assert [r["changes"] for r in rows] == [f"{position}:T8>7"]


def test_cur05e_pieces_merged_run_between_them(tmp_path: Path) -> None:
    """CUR-05e MITOS2's pieces (cox3-a, cox3-b) are merged into one span;
    a run in the gap between them is inside it (F193 cox3 T11)."""
    gene = shifted()
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    run_at = gene.index("T" * 6)
    bed = (bed_line(start, start + run_at, "cox3-a")
           + bed_line(start + run_at + 8, start + len(gene), "cox3-b"))
    position = start + run_at + 1
    rows = run(tmp_path, sequence, bed,
               long_table=table([(position, "T", 6, "6:9,7:3")]))
    assert len(rows) == 1
    assert rows[0]["gene"] == "cox3"
    assert rows[0]["pieces"] == "2"
    assert (rows[0]["start"], rows[0]["end"]) == (str(start + 1),
                                                  str(start + len(gene)))
    assert rows[0]["changes"] == f"{position}:T6>7"


def test_cur05f_mitos_name_forms(tmp_path: Path) -> None:
    """CUR-05f names cut at the first '-' or '_' (nad1_0-a, nad1_1 are
    nad1); tRNAs, rRNAs and origins are not protein-coding genes."""
    gene = shifted()
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    run_at = gene.index("T" * 6)
    bed = (bed_line(start, start + run_at, "nad1_0-a")
           + bed_line(start + run_at + 8, start + len(gene), "nad1_1")
           + bed_line(0, 8, "trnL2(taa)")
           + bed_line(0, 8, "rrnL-a")
           + bed_line(0, 8, "OH_1"))
    rows = run(tmp_path, sequence, bed)
    assert [(r["gene"], r["pieces"]) for r in rows] == [("nad1", "2")]


def test_cur05g_minus_strand(tmp_path: Path) -> None:
    """CUR-05g a gene on the minus strand is read on its reverse
    complement; positions stay those of the mitogenome."""
    gene = revcomp(shifted())
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "nad4", "-")
    position = start + gene.index("A" * 6) + 1
    rows = run(tmp_path, sequence, bed,
               long_table=table([(position, "A", 6, "6:10,7:5")]))
    assert len(rows) == 1
    assert rows[0]["strand"] == "-"
    assert rows[0]["changes"] == f"{position}:A6>7"


def test_cur05h_two_shifts_need_a_pair(tmp_path: Path) -> None:
    """CUR-05h two short runs: no single change works, the pair does
    (orientalis nad1); changes and counts are listed in position order."""
    half = "GCC" * 3 + "T" * 7 + "GC" + BLOCK
    gene = "ATG" + half + "GCC" + half.replace("T" * 7, "A" * 7) + "TAA"
    gene = gene.replace("T" * 7, "T" * 6).replace("A" * 7, "A" * 6)
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "nad1")
    p1 = start + gene.index("T" * 6) + 1
    p2 = start + gene.index("A" * 6) + 1
    rows = run(tmp_path, sequence, bed, long_table=table(
        [(p1, "T", 6, "6:10,7:3"), (p2, "A", 6, "6:10,7:2")]))
    assert len(rows) == 1
    assert rows[0]["status"] == "restored"
    assert rows[0]["changes"] == f"{p1}:T6>7;{p2}:A6>7"
    assert rows[0]["weakest"] == "0.167"   # min(3/13, 2/12)
    assert rows[0]["long_counts"] == "6:10,7:3;6:10,7:2"


def test_cur05i_genetic_code(tmp_path: Path) -> None:
    """CUR-05i the sample's genetic code: TGA is Trp under code 5 and a
    stop under code 1."""
    gene = "ATG" + "GCC" * 3 + "TGA" + "GCC" * 3 + "TAA"
    sequence = LEFT + gene + RIGHT
    bed = bed_line(len(LEFT), len(LEFT) + len(gene), "atp8")
    assert run(tmp_path, sequence, bed, code=5) == []
    rows = run(tmp_path, sequence, bed, code=1)
    assert [(r["gene"], r["stops"]) for r in rows] == [("atp8", "1")]


def test_cur05j_last_codon_and_incomplete_stop(tmp_path: Path) -> None:
    """CUR-05j the last codon is not counted, and an incomplete stop
    (a gene ending in T or TA) is no stop at all."""
    for gene in ("ATG" + "GCC" * 5 + "TAG", "ATG" + "GCC" * 5 + "TA",
                 "ATG" + "GCC" * 5 + "T"):
        sequence = LEFT + gene + RIGHT
        bed = bed_line(len(LEFT), len(LEFT) + len(gene), "cox2")
        assert run(tmp_path, sequence, bed) == [], gene


def test_cur05k_short_table(tmp_path: Path) -> None:
    """CUR-05k the short-read table (SRP) is reported alongside, and its
    reads alone can support a change."""
    gene = shifted()
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "cox3")
    position = start + gene.index("T" * 6) + 1
    rows = run(tmp_path, sequence, bed,
               long_table=table([(position, "T", 6, "6:20,7:1")]),
               short_table=table([(position, "T", 6, "6:17,7:35")]))
    assert len(rows) == 1
    assert rows[0]["status"] == "restored"
    assert rows[0]["long_counts"] == "6:20,7:1"
    assert rows[0]["short_counts"] == "6:17,7:35"
    # each change's support is its best table: 35 of 52 short reads
    assert rows[0]["weakest"] == "0.673"


def test_cur05l_min_run(tmp_path: Path) -> None:
    """CUR-05l runs shorter than --min-run are not candidates."""
    gene = shifted()
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "cox3")
    position = start + gene.index("T" * 6) + 1
    rows = run(tmp_path, sequence, bed, min_run=7,
               long_table=table([(position, "T", 6, "6:20,7:5")]))
    assert [(r["status"], r["sets"]) for r in rows] == [
        ("no_supported_set", "0")]


def test_cur05m_bad_code_rejected(tmp_path: Path) -> None:
    """CUR-05m a genetic code without a stop-codon table is an error."""
    (tmp_path / "m.fa").write_text(f">mito\n{LEFT + GENE + RIGHT}\n")
    (tmp_path / "a.bed").write_text(bed_line(10, 20, "cox3"))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--bed", str(tmp_path / "a.bed"), "--code", "7",
         "--out", str(tmp_path / "f.tsv")], capture_output=True, text=True)
    assert result.returncode != 0
    assert "genetic code" in result.stderr


def test_cur05n_rows_sorted_by_weakest(tmp_path: Path) -> None:
    """CUR-05n the sets of a gene are sorted by their weakest support,
    highest first; a no_supported_set row has an empty weakest."""
    gene = ("ATG" + "GCC" * 3 + "T" * 6 + "GCGCC" + "A" * 7 + "GC" + BLOCK
            + "TAA")
    sequence = LEFT + gene + RIGHT
    start = len(LEFT)
    bed = bed_line(start, start + len(gene), "cox3")
    p1 = start + gene.index("T" * 6) + 1
    p2 = start + gene.index("A" * 7) + 1
    rows = run(tmp_path, sequence, bed, long_table=table(
        [(p1, "T", 6, "6:40,7:2"), (p2, "A", 7, "7:20,8:20")]))
    restored = [r for r in rows if r["status"] == "restored"]
    assert [r["changes"] for r in restored] == [f"{p2}:A7>8", f"{p1}:T6>7"]
    assert [r["weakest"] for r in restored] == ["0.500", "0.048"]
    rows = run(tmp_path, sequence, bed)
    assert [(r["status"], r["weakest"]) for r in rows] == [
        ("no_supported_set", "")]
