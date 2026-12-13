"""Tests for bin/coi_extract.py (COI-03, D38): from the reads whose
alignment to the doubled mitogenome (with the cs tag) covers both primer
sites, the amplicon (read bases between the sites) and, per primer, the
read's mismatches at its site (IUPAC-aware, indels counted) and the
distance of the mismatch closest to the primer's 3' end."""

import random
import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "coi_extract.py"
L = 2000
COLUMNS = ["read", "strand", "amplicon_length", "forward_mismatches",
           "forward_3prime_distance", "reverse_mismatches",
           "reverse_3prime_distance"]
FWD = "GGWACWGGWTGAACWGTWTAYCC"
REV = "TANACYTCNGGRTGNCCRAARAAYCA"
FWD_SITE = "GGAACAGGTTGAACTGTATACCC"
COMP = str.maketrans("ACGT", "TGCA")


def revcomp(seq: str) -> str:
    return seq.translate(COMP)[::-1]


REV_SITE = revcomp("TAAACTTCAGGATGACCAAAAAATCA")
F0, R0 = 300, 650                     # 0-based starts of the two sites


def make_mito() -> str:
    rng = random.Random(3)
    seq = [rng.choice("ACGT") for _ in range(L)]
    seq[F0:F0 + len(FWD_SITE)] = FWD_SITE
    seq[R0:R0 + len(REV_SITE)] = REV_SITE
    return "".join(seq)


MITO = make_mito()
REGION = (
    "feature\tname\tstart\tend\tstrand\tmismatches\tstatus\n"
    f"forward\tmlCOIintF\t{F0 + 1}\t{F0 + len(FWD)}\t+\t0\tfound\n"
    f"reverse\tjgHCO2198\t{R0 + 1}\t{R0 + len(REV)}\t-\t0\tfound\n"
    f"amplicon\ts1_mito\t{F0 + len(FWD) + 1}\t{R0}\t+\t\tfound\n")
AMPLICON = MITO[F0 + len(FWD):R0]


def paf(read: str, qlen: int, tstart: int, tend: int, cs: str,
        strand: str = "+") -> str:
    block = tend - tstart
    return (f"{read}\t{qlen}\t0\t{qlen}\t{strand}\tmito\t{2 * L}\t{tstart}\t"
            f"{tend}\t{block}\t{block}\t60\ttp:A:P\tcs:Z:{cs}\n")


def run(tmp_path: Path, lines: list[str], reads: dict[str, str]
        ) -> tuple[dict[str, dict[str, str]], dict[str, str]]:
    (tmp_path / "m.fa").write_text(f">s1\n{MITO}\n")
    (tmp_path / "region.tsv").write_text(REGION)
    (tmp_path / "p.fa").write_text(f">mlCOIintF\n{FWD}\n>jgHCO2198\n{REV}\n")
    (tmp_path / "r.paf").write_text("".join(lines))
    (tmp_path / "r.fq").write_text("".join(
        f"@{n} ch:i:1\n{s}\n+\n{'I' * len(s)}\n" for n, s in reads.items()))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--region", str(tmp_path / "region.tsv"),
         "--primers", str(tmp_path / "p.fa"),
         "--paf", str(tmp_path / "r.paf"), "--reads", str(tmp_path / "r.fq"),
         "--out-tsv", str(tmp_path / "c.tsv"),
         "--out-fasta", str(tmp_path / "c.fa")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    out = (tmp_path / "c.tsv").read_text().splitlines()
    assert out[0].split("\t") == COLUMNS
    rows = {r["read"]: r for r in
            (dict(zip(COLUMNS, x.split("\t"))) for x in out[1:])}
    fasta = (tmp_path / "c.fa").read_text().splitlines()
    return rows, dict(zip([h[1:] for h in fasta[0::2]], fasta[1::2]))


def test_coi03a_exact_read(tmp_path: Path) -> None:
    """COI-03a a read identical to the mitogenome: the amplicon, no
    primer mismatch."""
    rows, seqs = run(tmp_path, [paf("r1", 600, 200, 800, ":600")],
                     {"r1": MITO[200:800]})
    assert rows["r1"] == {
        "read": "r1", "strand": "+", "amplicon_length": str(len(AMPLICON)),
        "forward_mismatches": "0", "forward_3prime_distance": "",
        "reverse_mismatches": "0", "reverse_3prime_distance": ""}
    assert seqs["r1"] == AMPLICON


def test_coi03b_substitution_near_3prime_end(tmp_path: Path) -> None:
    """COI-03b a substitution at the forward primer's second last base:
    one mismatch, 1 base from its 3' end."""
    pos = F0 + len(FWD) - 2              # primer code C at index 21
    read = MITO[200:pos] + "A" + MITO[pos + 1:800]
    cs = f":{pos - 200}*{MITO[pos].lower()}a:{800 - pos - 1}"
    rows, _ = run(tmp_path, [paf("r1", 600, 200, 800, cs)], {"r1": read})
    assert (rows["r1"]["forward_mismatches"],
            rows["r1"]["forward_3prime_distance"]) == ("1", "1")


def test_coi03c_reverse_primer_3prime_end_is_its_low_end(
        tmp_path: Path) -> None:
    """COI-03c on the mitogenome's strand the reverse primer's 3' end is
    its site's low end: a substitution at the site's first base is 0
    bases from it; an insertion counts as mismatches."""
    read = MITO[200:R0] + "G" + MITO[R0 + 1:R0 + 3] + "CC" + MITO[R0 + 3:800]
    cs = (f":{R0 - 200}*{MITO[R0].lower()}g:2+cc"
          f":{800 - R0 - 3}")
    rows, seqs = run(tmp_path, [paf("r1", 602, 200, 800, cs)], {"r1": read})
    assert (rows["r1"]["reverse_mismatches"],
            rows["r1"]["reverse_3prime_distance"]) == ("3", "0")
    assert seqs["r1"] == AMPLICON


def test_coi03d_minus_strand(tmp_path: Path) -> None:
    """COI-03d a read on the minus strand: the amplicon on the
    mitogenome's strand."""
    rows, seqs = run(tmp_path, [paf("r1", 600, 200, 800, ":600", "-")],
                     {"r1": revcomp(MITO[200:800])})
    assert rows["r1"]["strand"] == "-"
    assert seqs["r1"] == AMPLICON


def test_coi03e_deletion_in_amplicon(tmp_path: Path) -> None:
    """COI-03e a deletion inside the amplicon shortens it."""
    read = MITO[200:400] + MITO[403:800]
    cs = f":200-{MITO[400:403].lower()}:397"
    rows, seqs = run(tmp_path, [paf("r1", 597, 200, 800, cs)], {"r1": read})
    assert rows["r1"]["amplicon_length"] == str(len(AMPLICON) - 3)
    assert seqs["r1"] == AMPLICON[:400 - 323] + AMPLICON[403 - 323:]


def test_coi03f_spanning_only_and_doubled(tmp_path: Path) -> None:
    """COI-03f a read that misses a primer site is left out; a read on
    the second copy of the doubled sequence is used; sorted by read."""
    rows, _ = run(tmp_path, [
        paf("short", 300, 310, 610, ":300"),
        paf("z_second", 600, L + 200, L + 800, ":600"),
        paf("a_first", 600, 200, 800, ":600")],
        {"short": MITO[310:610], "z_second": MITO[200:800],
         "a_first": MITO[200:800]})
    assert list(rows) == ["a_first", "z_second"]
