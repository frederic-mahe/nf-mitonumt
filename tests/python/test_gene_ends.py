"""Tests for bin/gene_ends.py (CUR-07, D39): each protein-coding gene's
ends from the bait proteins aligned by miniprot. Start: the start codon,
in frame, nearest to the N-terminus projected from the best-scoring bait,
with no in-frame stop between it and the alignment; MITOS2's start kept
within 6 bp of it. End: the first in-frame stop; or T/TA before the next
tRNA on the same strand when the stop runs more than 3 bp into it; or
T/TA right after a full-length bait's C-terminus when the stop lies more
than 30 bp past it. The M25 cox1 (start 12 codons late), nad2 (into
trnW) and nad1 (C-terminus) cases, on toy sequences."""

import gzip
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "gene_ends.py"
COMPLEMENT = str.maketrans("ACGT", "TGCA")
HEADER = ["gene", "strand", "mitos2_start", "mitos2_end", "new_start",
          "new_end", "start_codon", "alternative", "stop", "set_by", "bait",
          "status"]


def revcomp(seq: str) -> str:
    return seq.translate(COMPLEMENT)[::-1]


def gff(hits: list[tuple[int, int, str, int, str, int, int]]) -> str:
    """(0-based start, end, strand, score, bait id, bait from, bait to)."""
    return "".join(
        f"m\tminiprot\tmRNA\t{s + 1}\t{e}\t{score}\t{st}\t.\t"
        f"ID=MP{i};Rank=1;Identity=0.9;Positive=0.9;Target={pid} {a} {b}\n"
        for i, (s, e, st, score, pid, a, b) in enumerate(hits))


def baits(lengths: dict[str, int]) -> str:
    return "".join(f">{pid}\n{'M' * n}\n" for pid, n in lengths.items())


def run(tmp_path: Path, seq: str, bed: str, hits: list,
        lengths: dict[str, int], gz: bool = False) -> tuple[list, list]:
    (tmp_path / "m.fa").write_text(f">m\n{seq}\n")
    (tmp_path / "in.bed").write_text(bed)
    (tmp_path / "mp.gff").write_text(gff(hits))
    faa = tmp_path / ("b.faa.gz" if gz else "b.faa")
    if gz:
        with gzip.open(faa, "wt") as handle:
            handle.write(baits(lengths))
    else:
        faa.write_text(baits(lengths))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--bed", str(tmp_path / "in.bed"),
         "--miniprot", str(tmp_path / "mp.gff"), "--baits", str(faa),
         "--code", "5", "--out-bed", str(tmp_path / "out.bed"),
         "--report", str(tmp_path / "r.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    rows = [r.split("\t") for r in
            (tmp_path / "out.bed").read_text().splitlines()]
    report = [r.split("\t") for r in
              (tmp_path / "r.tsv").read_text().splitlines()]
    assert report[0] == HEADER
    return rows, report[1:]


# ATG at 15, ATT (MITOS2's start) at 30, TAA at 123: M25 cox1 in small.
LATE = "CCC" * 5 + "ATG" + "CCC" * 4 + "ATT" + "CCC" * 30 + "TAA" + "G" * 10
BAIT = "NC_1|cox1|P1"


def test_cur07a_start_moves_to_the_codon_the_bait_projects(
        tmp_path: Path) -> None:
    rows, report = run(tmp_path, LATE, "m\t30\t126\tcox1\t9\t+\n",
                       [(15, 123, "+", 300, BAIT, 1, 36)], {BAIT: 36})
    assert rows == [["m", "15", "126", "cox1", "9", "+"]]
    assert report == [["cox1", "+", "31", "126", "16", "126", "ATG",
                       "ATT", "complete", "stop", BAIT, "moved"]]


def test_cur07b_mitos2_start_kept_within_6_bp_of_the_chosen_codon(
        tmp_path: Path) -> None:
    seq = "CCC" * 5 + "ATG" + "CCC" + "ATT" + "CCC" * 30 + "TAA" + "G" * 10
    bed = "m\t21\t117\tcox1\t9\t+\n"
    rows, report = run(tmp_path, seq, bed,
                       [(15, 114, "+", 300, BAIT, 1, 33)], {BAIT: 33})
    assert rows == [["m", "21", "117", "cox1", "9", "+"]]
    assert report[0][6:] == ["ATT", "", "complete", "stop", BAIT,
                             "unchanged"]


def test_cur07c_no_start_across_an_in_frame_stop(tmp_path: Path) -> None:
    """The bait projects onto the ATG at 6, but a TAA lies between it and
    the alignment (M25 nad6): the ATA at 18 is the start."""
    seq = ("CCC" * 2 + "ATG" + "CCC" + "TAA" + "CCC" + "ATA" + "CCC" * 3
           + "ATT" + "CCC" * 30 + "TAA" + "G" * 10)
    bed = "m\t30\t126\tnad6\t9\t+\n"
    rows, report = run(tmp_path, seq, bed,
                       [(18, 123, "+", 300, "NC_1|nad6|P", 5, 39)],
                       {"NC_1|nad6|P": 39})
    assert rows == [["m", "18", "126", "nad6", "9", "+"]]
    assert report[0][6:8] == ["ATA", "ATT"]


# ATG at 0, 30 codons, then TAC at 93; first in-frame stop TAA at 126.
RUN_ON = "ATG" + "CCC" * 30 + "TAC" + "CCC" * 10 + "TAA" + "G" * 20
NAD2 = "NC_1|nad2|P"


def test_cur07d_a_stop_more_than_3_bp_into_the_next_trna_ends_on_t_or_ta(
        tmp_path: Path) -> None:
    """M25 nad2: TAA 20 bp into trnW; the gene ends on T before it."""
    for trna_start, end, stop in [(94, "94", "T"), (95, "95", "TA")]:
        bed = (f"m\t0\t129\tnad2\t9\t+\n"
               f"m\t{trna_start}\t{trna_start + 66}\ttrnW(tca)\t1\t+\n")
        rows, report = run(tmp_path, RUN_ON, bed,
                           [(0, 93, "+", 300, NAD2, 1, 31)], {NAD2: 40})
        assert rows[0] == ["m", "0", end, "nad2", "9", "+"]
        assert rows[1][3] == "trnW(tca)"
        assert report[0][8:10] == [stop, "trna"]
        assert report[0][11] == "moved"


def test_cur07e_short_overlaps_and_other_strands_keep_the_stop(
        tmp_path: Path) -> None:
    for trna in ["m\t127\t190\ttrnW(tca)\t1\t+\n",   # 2 bp into it
                 "m\t94\t160\ttrnS2(tga)\t1\t-\n"]:  # other strand
        rows, report = run(tmp_path, RUN_ON,
                           "m\t0\t129\tnad2\t9\t+\n" + trna,
                           [(0, 93, "+", 300, NAD2, 1, 31)], {NAD2: 40})
        assert rows[0] == ["m", "0", "129", "nad2", "9", "+"]
        assert report[0][8:12] == ["complete", "stop", NAD2, "unchanged"]


def test_cur07f_a_full_length_bait_ends_the_gene_after_its_c_terminus(
        tmp_path: Path) -> None:
    """M25 nad1: the stop lies 69 bp past the reference proteins' end and
    no tRNA on its strand ends it; the gene ends on TA- after the
    C-terminus. A partial bait or a stop within 30 bp leaves it alone."""
    bed = "m\t0\t129\tnad1\t9\t+\n"
    rows, report = run(tmp_path, RUN_ON, bed,
                       [(0, 93, "+", 300, "NC_1|nad1|P", 1, 31)],
                       {"NC_1|nad1|P": 31})
    assert rows[0] == ["m", "0", "95", "nad1", "9", "+"]
    assert report[0][8:10] == ["TA", "c_terminus"]
    rows, _ = run(tmp_path, RUN_ON, bed,
                  [(0, 93, "+", 300, "NC_1|nad1|P", 1, 31)],
                  {"NC_1|nad1|P": 32})
    assert rows[0] == ["m", "0", "129", "nad1", "9", "+"]
    near = "ATG" + "CCC" * 30 + "TAC" + "CCC" * 8 + "TAA" + "G" * 20
    rows, _ = run(tmp_path, near, "m\t0\t123\tnad1\t9\t+\n",
                  [(0, 93, "+", 300, "NC_1|nad1|P", 1, 31)],
                  {"NC_1|nad1|P": 31})
    assert rows[0] == ["m", "0", "123", "nad1", "9", "+"]


def test_cur07g_minus_strand_genes_are_mirrored(tmp_path: Path) -> None:
    seq = revcomp(LATE)
    n = len(seq)
    rows, report = run(tmp_path, seq, f"m\t{n - 126}\t{n - 30}\tcox1\t9\t-\n",
                       [(n - 123, n - 15, "-", 300, BAIT, 1, 36)],
                       {BAIT: 36})
    assert rows == [["m", str(n - 126), str(n - 15), "cox1", "9", "-"]]
    assert report[0][2:8] == [str(n - 126 + 1), str(n - 30),
                              str(n - 126 + 1), str(n - 15), "ATG", "ATT"]


def test_cur07h_a_gene_without_bait_keeps_its_rows(tmp_path: Path) -> None:
    bed = "m\t30\t126\tatp8\t9\t+\n"
    rows, report = run(tmp_path, LATE, bed,
                       [(15, 123, "+", 300, BAIT, 1, 36)], {BAIT: 36})
    assert rows == [["m", "30", "126", "atp8", "9", "+"]]
    assert report == [["atp8", "+", "31", "126", "", "", "", "", "", "",
                       "", "no_bait"]]


def test_cur07i_a_frameshifted_gene_keeps_its_rows(tmp_path: Path) -> None:
    """F193 cox3: the first in-frame stop lies well inside the bait
    alignment; the gene is left as MITOS2 split it, and flagged."""
    seq = "ATG" + "CCC" * 10 + "TAA" + "CCC" * 20 + "TAA" + "G" * 10
    bed = ("m\t0\t33\tcox3-a\t9\t+\n"
           "m\t36\t99\tcox3-b\t9\t+\n")
    rows, report = run(tmp_path, seq, bed,
                       [(0, 96, "+", 300, "NC_1|cox3|P", 1, 32)],
                       {"NC_1|cox3|P": 32})
    assert [r[3] for r in rows] == ["cox3-a", "cox3-b"]
    assert report[0][11] == "frameshift"


def test_cur07j_best_scoring_bait_and_pieces_merged(tmp_path: Path) -> None:
    bed = ("m\t30\t60\tcox1-a\t9\t+\n"
           "m\t60\t126\tcox1-b\t9\t+\n"
           "m\t126\t136\ttrnL2(taa)\t1\t+\n")
    hits = [(30, 123, "+", 200, "NC_2|cox1|P2", 1, 31),
            (15, 123, "+", 300, BAIT, 1, 36)]
    rows, report = run(tmp_path, LATE, bed, hits,
                       {BAIT: 36, "NC_2|cox1|P2": 31})
    assert rows == [["m", "15", "126", "cox1", "9", "+"],
                    ["m", "126", "136", "trnL2(taa)", "1", "+"]]
    assert report[0][10] == BAIT


def test_cur07k_curated_names_and_gzipped_baits(tmp_path: Path) -> None:
    """CUR-02 names a trimmed gene 'cox1 (TA- stop)'; the baits ship
    gzipped."""
    rows, report = run(tmp_path, LATE, "m\t30\t126\tcox1 (T- stop)\t9\t+\n",
                       [(15, 123, "+", 300, BAIT, 1, 36)], {BAIT: 36},
                       gz=True)
    assert rows == [["m", "15", "126", "cox1", "9", "+"]]
    assert report[0][0] == "cox1"
