"""Tests for bin/numt_sites.py (NUM-06, NUM-07, D37): flank junctions on
the congener genome, clustered (100 bp on the genome, 100 bp on the
circular mito), clusters of >= 2 molecules merged into sites within 20 kb;
molecules from the read headers (split-read parents, duplex pairs), and
sites kept when their reads come from >= 2 channels."""

import subprocess
import sys
from pathlib import Path

SCRIPT = Path(__file__).resolve().parents[2] / "bin" / "numt_sites.py"
L = 2000
FLANK_COLUMNS = ["flank", "read", "read_length", "side", "flank_length",
                 "mito_strand", "mito_junction", "read_identity",
                 "mito_aligned", "channel", "start_time", "duration",
                 "parent"]
SITE_COLUMNS = ["site", "contig", "start", "end", "junctions", "reads",
                "molecules", "channels", "mito_junctions",
                "median_identity", "max_mito_segment", "both_ends",
                "in_reference", "reference_identity", "molecule_control"]
READ_COLUMNS = ["site", "read", "side", "contig", "genome_position",
                "mito_position", "identity"]


class Read:
    """One read's flank and its alignment on the reference."""

    def __init__(self, name: str, gpos: int, mito: int = 101,
                 side: str = "L", contig: str = "chr1", strand: str = "+",
                 channel: str = "", start: str = "", duration: str = "",
                 parent: str = "", read_length: int = 2000,
                 identity: str = "0.8500", mapq: int = 60,
                 reach: int = 0) -> None:
        self.name, self.side = name, side
        self.flank = f"{name}|{side}"
        self.row = [self.flank, name, str(read_length), side, "500", "+",
                    str(mito), identity, "1000", channel, start, duration,
                    parent]
        # a 500 bp flank whose alignment ends (L) or starts (R) at gpos,
        # `reach` bases short of the junction end
        if side == "L":
            qs, qe = 0, 500 - reach
            ts, te = (gpos - 500 + reach, gpos) if strand == "+" else \
                (gpos, gpos + 500 - reach)
        else:
            qs, qe = reach, 500
            ts, te = (gpos, gpos + 500 - reach) if strand == "+" else \
                (gpos - 500 + reach, gpos)
        block = qe - qs
        self.paf = (f"{self.flank}\t500\t{qs}\t{qe}\t{strand}\t{contig}\t"
                    f"10000000\t{ts}\t{te}\t{block}\t{block}\t{mapq}\t"
                    "tp:A:P\n")


def t(seconds: float) -> str:
    minutes, sec = divmod(seconds, 60)
    return f"2026-12-08T10:{int(minutes):02d}:{sec:06.3f}+01:00"


def run(tmp_path: Path, reads: list[Read], mask: list[str] = (),
        mitolike: list[str] = (), numts: list[str] = ()
        ) -> tuple[list[dict[str, str]], list[dict[str, str]]]:
    (tmp_path / "m.fa").write_text(">mito\n" + "ACGT" * (L // 4) + "\n")
    (tmp_path / "f.tsv").write_text("\t".join(FLANK_COLUMNS) + "\n" + "".join(
        "\t".join(r.row) + "\n" for r in reads))
    (tmp_path / "f.paf").write_text("".join(r.paf for r in reads))
    (tmp_path / "mask.tsv").write_text(
        "contig\tstart\tend\tidentity\n" + "".join(mask))
    (tmp_path / "ml.tsv").write_text("".join(mitolike))
    (tmp_path / "numts.tsv").write_text(
        "qseqid\tsseqid\tpident\tlength\tmismatch\tgapopen\tqstart\tqend\t"
        "sstart\tsend\tevalue\tbitscore\n" + "".join(numts))
    result = subprocess.run(
        [sys.executable, str(SCRIPT), "--fasta", str(tmp_path / "m.fa"),
         "--flanks", str(tmp_path / "f.tsv"), "--paf", str(tmp_path / "f.paf"),
         "--mask", str(tmp_path / "mask.tsv"),
         "--mitolike", str(tmp_path / "ml.tsv"),
         "--reference-numts", str(tmp_path / "numts.tsv"),
         "--out-sites", str(tmp_path / "s.tsv"),
         "--out-reads", str(tmp_path / "sr.tsv")],
        capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    sites = (tmp_path / "s.tsv").read_text().splitlines()
    members = (tmp_path / "sr.tsv").read_text().splitlines()
    assert sites[0].split("\t") == SITE_COLUMNS
    assert members[0].split("\t") == READ_COLUMNS
    return ([dict(zip(SITE_COLUMNS, x.split("\t"))) for x in sites[1:]],
            [dict(zip(READ_COLUMNS, x.split("\t"))) for x in members[1:]])


def test_num06a_two_channels_one_site(tmp_path: Path) -> None:
    """NUM-06a two reads from two channels, same junction: one site."""
    sites, members = run(tmp_path, [
        Read("r1", 100000, channel="1", start=t(0), duration="2"),
        Read("r2", 100050, mito=150, channel="2", start=t(30),
             duration="2")])
    assert len(sites) == 1
    site = sites[0]
    assert (site["site"], site["contig"]) == ("S001", "chr1")
    assert (site["junctions"], site["reads"], site["molecules"],
            site["channels"]) == ("1", "2", "2", "2")
    assert site["molecule_control"] == "channels"
    assert site["both_ends"] == "no"
    assert site["median_identity"] == "0.850"
    assert [m["read"] for m in members] == ["r1", "r2"]
    assert members[0]["genome_position"] == "100001"


def test_num06b_one_read_is_no_site(tmp_path: Path) -> None:
    """NUM-06b a junction seen by one read only makes no site."""
    sites, _ = run(tmp_path, [Read("r1", 100000), Read("r2", 300000)])
    assert sites == []


def test_num06c_tolerances(tmp_path: Path) -> None:
    """NUM-06c junctions > 100 bp apart on the genome, or on the mito, or
    on other relative strands, are other clusters; the mito is circular."""
    assert run(tmp_path, [Read("r1", 100000), Read("r2", 100150)])[0] == []
    assert run(tmp_path, [Read("r1", 100000, mito=101),
                          Read("r2", 100000, mito=300)])[0] == []
    assert run(tmp_path, [Read("r1", 100000),
                          Read("r2", 100000, strand="-")])[0] == []
    sites, _ = run(tmp_path, [Read("r1", 100000, mito=5),
                              Read("r2", 100000, mito=1990)])
    assert len(sites) == 1


def test_num06d_both_ends_merge_within_20kb(tmp_path: Path) -> None:
    """NUM-06d two junction clusters 2 kb apart on one contig make one site
    with both ends; 30 kb apart, two sites, numbered by contig, then
    position."""
    sites, _ = run(tmp_path, [
        Read("a1", 100000), Read("a2", 100010),
        Read("b1", 102000, side="R", mito=600),
        Read("b2", 102020, side="R", mito=610),
        Read("c1", 132000), Read("c2", 132000),
        Read("d1", 5000, contig="chr0"), Read("d2", 5000, contig="chr0")])
    assert [(s["site"], s["contig"], s["start"]) for s in sites] == [
        ("S001", "chr0", "5001"), ("S002", "chr1", "100006"),
        ("S003", "chr1", "132001")]
    assert sites[1]["both_ends"] == "yes"
    assert sites[1]["junctions"] == "2"
    assert sites[1]["end"] == "102011"
    assert sites[1]["mito_junctions"] == "101,605"


def test_num06e_alignments_left_out(tmp_path: Path) -> None:
    """NUM-06e MAPQ < 20, a masked mito copy, a flank that stops > 50 bp
    short of the junction, or a still mito-like flank: no junction."""
    base = [Read("r1", 100000)]
    assert run(tmp_path, base + [Read("r2", 100000, mapq=10)])[0] == []
    assert run(tmp_path, base + [Read("r2", 100000)],
               mask=["chr1\t99000\t101000\t0.990\n"])[0] == []
    assert run(tmp_path, base + [Read("r2", 100000, reach=60)])[0] == []
    assert len(run(tmp_path, base + [Read("r2", 100000, reach=40)])[0]) == 1
    mitolike = ["r2|L\tmito\t90.0\t120\t10\t1\t1\t120\t5\t124\t1e-30\t150\n"]
    assert run(tmp_path, base + [Read("r2", 100000)],
               mitolike=mitolike)[0] == []
    short_hit = ["r2|L\tmito\t90.0\t60\t5\t1\t1\t60\t5\t64\t1e-5\t50\n"]
    assert len(run(tmp_path, base + [Read("r2", 100000)],
                   mitolike=short_hit)[0]) == 1


def test_num06f_in_reference(tmp_path: Path) -> None:
    """NUM-06f a reference NUMT within 500 bp of the site: in_reference
    yes, with its best identity."""
    pair = [Read("r1", 100000), Read("r2", 100000)]
    sites, _ = run(tmp_path, pair, numts=[
        "mito\tchr1\t78.5\t400\t80\t5\t1\t400\t100400\t100800\t1e-20\t200\n",
        "mito\tchr1\t81.0\t300\t50\t5\t1\t300\t99300\t99600\t1e-20\t200\n",
        "mito\tchr2\t99.0\t300\t50\t5\t1\t300\t100000\t100300\t1e-20\t200\n"])
    assert (sites[0]["in_reference"], sites[0]["reference_identity"]) == (
        "yes", "81.0")
    sites, _ = run(tmp_path, pair, numts=[
        "mito\tchr1\t78.5\t400\t80\t5\t1\t400\t101000\t101400\t1e-20\t200\n"])
    assert (sites[0]["in_reference"], sites[0]["reference_identity"]) == (
        "no", "")


def test_num07a_duplex_pair_is_one_molecule(tmp_path: Path) -> None:
    """NUM-07a same channel, second read starting <= 10 s after the first
    ends, lengths within 10%: one molecule, no site."""
    sites, _ = run(tmp_path, [
        Read("r1", 100000, channel="7", start=t(0), duration="3",
             read_length=2000),
        Read("r2", 100000, channel="7", start=t(5), duration="3",
             read_length=1900),
        Read("r3", 500000, channel="1", start=t(0), duration="1"),
        Read("r4", 500000, channel="2", start=t(0), duration="1")])
    assert [s["start"] for s in sites] == ["500001"]


def test_num07b_split_read_pieces_are_one_molecule(tmp_path: Path) -> None:
    """NUM-07b pieces of one split read (same pi tag) are one molecule."""
    sites, _ = run(tmp_path, [
        Read("r1", 100000, channel="7", start=t(0), duration="3",
             parent="p"),
        Read("r2", 100000, channel="8", start=t(100), duration="3",
             parent="p")])
    assert sites == []


def test_num07c_one_channel_is_one_molecule_source(tmp_path: Path) -> None:
    """NUM-07c two molecules but one channel (not a duplex pair: 60 s
    apart): the site is dropped by the channel control."""
    sites, _ = run(tmp_path, [
        Read("r1", 100000, channel="7", start=t(0), duration="3"),
        Read("r2", 100000, channel="7", start=t(60), duration="3")])
    assert sites == []


def test_num07d_without_tags(tmp_path: Path) -> None:
    """NUM-07d reads without ch/st: each read is a molecule, no channel
    filter; molecule_control none, channels empty."""
    sites, _ = run(tmp_path, [Read("r1", 100000), Read("r2", 100000)])
    assert len(sites) == 1
    assert (sites[0]["molecules"], sites[0]["channels"],
            sites[0]["molecule_control"]) == ("2", "", "none")


def test_num06g_empty(tmp_path: Path) -> None:
    """NUM-06g no flank: header-only tables."""
    assert run(tmp_path, []) == ([], [])
