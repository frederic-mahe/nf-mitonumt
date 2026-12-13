#!/usr/bin/env bash
#
# Rebuilds every file under tests/fixtures/ (except this script), seeded
# and deterministic: running it twice gives byte-identical files, so a
# `git status` after a rebuild shows only intended changes.
#
#   bash tests/fixtures/generate.sh
#
# Fixtures stay tiny on purpose: a toy 2 kb "mitochondrion" and a handful
# of reads per platform are enough to drive the samplesheet parser and the
# -stub-run topology. Read content is never assembled in M0 — only the
# file's existence and shape matter. Needs python3 (standard library).

set -euo pipefail

FIXTURES="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly FIXTURES
readonly SEED=20261128

mkdir -p "${FIXTURES}/reads" "${FIXTURES}/samplesheets" \
         "${FIXTURES}/mitos_refdata"

# ---- reads: a toy circular mitochondrion and reads drawn from it ----------
python3 - "${FIXTURES}/reads" "${SEED}" <<'PYTHON'
import random
import sys
from pathlib import Path

out = Path(sys.argv[1])
rng = random.Random(int(sys.argv[2]))


def base(at_rich: float = 0.75) -> str:
    # random() only: its stream is stable across Python releases, unlike
    # choice()/randrange(), whose implementations have changed.
    x = rng.random()
    if x < at_rich:
        return "A" if x < at_rich / 2 else "T"
    return "C" if x < (1 + at_rich) / 2 else "G"


def revcomp(seq: str) -> str:
    return seq[::-1].translate(str.maketrans("ACGT", "TGCA"))


mito = "".join(base() for _ in range(2000))
(out / "toy_mito.fasta").write_text(
    ">toy_mito circular=true\n"
    + "\n".join(mito[i:i + 70] for i in range(0, len(mito), 70)) + "\n")


def read_at(length: int) -> str:
    start = int(rng.random() * len(mito))
    seq = (mito + mito)[start:start + length]   # crosses the junction
    return revcomp(seq) if rng.random() < 0.5 else seq


def fastq(name: str, reads: list[str], qual: str) -> None:
    with open(out / name, "w") as handle:
        for i, seq in enumerate(reads, start=1):
            handle.write(f"@{name.split('.')[0]}_{i}\n{seq}\n+\n"
                         f"{qual * len(seq)}\n")


fastq("ont.fastq", [read_at(600) for _ in range(8)], "5")
fastq("clr.fastq", [read_at(800) for _ in range(8)], "!")
fastq("hifi.fastq", [read_at(1000) for _ in range(8)], "I")
pairs = [read_at(250) for _ in range(8)]
fastq("ill_R1.fastq", [p[:100] for p in pairs], "F")
fastq("ill_R2.fastq", [revcomp(p)[:100] for p in pairs], "F")
PYTHON

# ---- samplesheets -----------------------------------------------------------
readonly HEADER="sample,biosample,platform,reads_1,reads_2,genetic_code"

write_sheet() {
    local -r name="${1}"
    shift
    printf '%s\n' "${HEADER}" "$@" > "${FIXTURES}/samplesheets/${name}"
}

# One row per platform (PLT-03), the four together plus a long+short pair
# (STB-05), and the pair alone (SRP switch, SS-05).
write_sheet ont.csv         "ont_s,BS_ONT,ont,../reads/ont.fastq,,"
write_sheet pacbio_clr.csv  "clr_s,BS_CLR,pacbio_clr,../reads/clr.fastq,,"
write_sheet pacbio_hifi.csv "hifi_s,BS_HIFI,pacbio_hifi,../reads/hifi.fastq,,"
write_sheet illumina.csv \
    "ill_s,BS_ILL,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq,"
write_sheet pair.csv \
    "pair_s,BS_PAIR,pacbio_clr,../reads/clr.fastq,," \
    "pair_s,BS_PAIR,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq,"
write_sheet all_platforms.csv \
    "ont_s,BS_ONT,ont,../reads/ont.fastq,," \
    "clr_s,BS_CLR,pacbio_clr,../reads/clr.fastq,,5" \
    "hifi_s,BS_HIFI,pacbio_hifi,../reads/hifi.fastq,," \
    "ill_s,BS_ILL,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq,2" \
    "pair_s,BS_PAIR,ont,../reads/ont.fastq,," \
    "pair_s,BS_PAIR,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq,"
# The three long-read platforms together: an override that suits them all
# (PLT-02c; D12 rejects one that does not suit a platform present).
write_sheet long_reads.csv \
    "ont_s,BS_ONT,ont,../reads/ont.fastq,," \
    "clr_s,BS_CLR,pacbio_clr,../reads/clr.fastq,," \
    "hifi_s,BS_HIFI,pacbio_hifi,../reads/hifi.fastq,,"
# An invalid sheet: one error per line, for the aggregated report (WF-03).
write_sheet invalid.csv \
    "bad name,BS1,ont,../reads/ont.fastq,," \
    "s2,BS2,nanopore,../reads/ont.fastq,," \
    "s3,BS3,ont,../reads/missing.fastq,,"

# ---- MITOS2 reference data stand-in -----------------------------------------
# PRM-05 only checks that the path exists; under -stub-run MITOS2 never
# reads it. A real run needs the refseq89m (or similar) directory.
printf '%s\n' \
    "Stand-in for MITOS2 reference data (tests only)." \
    "PRM-05 checks that --mitos_refdata exists; -stub-run never reads it." \
    > "${FIXTURES}/mitos_refdata/README"

# ---- M4: a toy congener genome and COI references ---------------------------
# NUM-01 and COI-01 check that --nuclear_reference and --coi_references
# exist; under -stub-run the tools never read them. Own random stream, so
# the reads above stay as they were.
mkdir -p "${FIXTURES}/reference"
python3 - "${FIXTURES}/reference" "${SEED}" <<'PYTHON'
import random
import sys
from pathlib import Path

out = Path(sys.argv[1])
rng = random.Random(int(sys.argv[2]) + 4)


def seq(n: int) -> str:
    return "".join("ACGT"[int(rng.random() * 4)] for _ in range(n))


def wrap(s: str) -> str:
    return "\n".join(s[i:i + 70] for i in range(0, len(s), 70)) + "\n"


(out / "nuclear.fasta").write_text(">chr1\n" + wrap(seq(20000)))
(out / "coi_refs.fasta").write_text(
    ">OTU1\n" + wrap(seq(313)) + ">OTU2\n" + wrap(seq(313)))
PYTHON

echo "fixtures rebuilt under ${FIXTURES}"
