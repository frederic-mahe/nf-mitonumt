#!/usr/bin/env bash
#
# Rebuilds the demo dataset (DEM-02), seeded: running it again with the same
# badread gives byte-identical files (DEM-03).
#
#   bash assets/demo/make_demo.sh            # rewrites assets/demo/
#   bash assets/demo/make_demo.sh OUTDIR     # writes elsewhere (DEM-03 test)
#
# Inputs (committed):
#   NC_137528.1.fasta  Ooceraea biroi mitogenome, RefSeq, 17,349 bp,
#                      circular (D01). Fetched once with
#                      https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_137528.1&rettype=fasta&retmode=text
#   simulate_genome.py the nuclear-like background and its NUMT-like copies
#
# Outputs:
#   ont_reads.fastq.gz  simulated ONT reads: the mitogenome at ~40x, a
#                       200 kb AT-rich nuclear-like background at ~5x, the
#                       latter carrying four NUMT-like copies (~88%
#                       identity) of mitogenome segments
#   numts.tsv           where the NUMT-like copies are (for DEM-05)
#   samplesheet.csv     one ONT sample
#
# The data are synthetic and public: no private reads are used (F192 stays
# private, decision 2026-11-28).
#
# Needs badread (pinned below: other versions draw different reads),
# python3 and gzip.

set -euo pipefail

readonly BADREAD_VERSION="0.4.2"
readonly SEED=20261128
readonly MITO_DEPTH="40x"
readonly NUCLEAR_DEPTH="5x"
# Read lengths (mean, stdev): shorter than badread's 15 kb default, closer
# to a degraded field sample, and long enough to span NUMT flanks.
readonly READ_LENGTH="3000,2000"
# Read identity (mean, max, stdev of badread's beta distribution): R10.4.1
# sup-like, rather than badread's 95% default, which sits on the ONT
# polishing cut-off (0.95) and would blur mito and NUMT-like reads.
readonly READ_IDENTITY="98,99.5,1"

DEMO_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
readonly DEMO_DIR
readonly OUTDIR="${1:-${DEMO_DIR}}"

found="$(badread --version 2>&1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' || true)"
if [[ "${found}" != "${BADREAD_VERSION}" ]] ; then
    echo "make_demo.sh: badread ${BADREAD_VERSION} required (found: '${found:-none}')" >&2
    exit 1
fi

scratch="$(mktemp -d)"
readonly scratch
trap 'rm -rf "${scratch}"' EXIT
mkdir -p "${OUTDIR}"

# badread reads a circular reference when its header says so: reads then
# cross the mitogenome's start/end junction, as real ones do.
{
    echo ">NC_137528.1 circular=true"
    grep -v '^>' "${DEMO_DIR}/NC_137528.1.fasta"
} > "${scratch}/mito.fasta"

python3 "${DEMO_DIR}/simulate_genome.py" --seed "${SEED}" \
    "${DEMO_DIR}/NC_137528.1.fasta" "${scratch}"

# Adapters off: basecalled reads come trimmed. Junk, random and chimeric
# reads stay at badread's defaults (1% each), as in a real run.
simulate() {
    local -r reference="${1}"
    local -r depth="${2}"
    local -r seed="${3}"
    badread simulate --reference "${reference}" --quantity "${depth}" \
        --length "${READ_LENGTH}" --identity "${READ_IDENTITY}" \
        --seed "${seed}" \
        --error_model nanopore2023 --qscore_model nanopore2023 \
        --start_adapter_seq "" --end_adapter_seq "" 2> /dev/null
}

simulate "${scratch}/mito.fasta" "${MITO_DEPTH}" "${SEED}" > "${scratch}/mito.fastq"
simulate "${scratch}/nuclear.fasta" "${NUCLEAR_DEPTH}" "$(( SEED + 1 ))" > "${scratch}/nuclear.fastq"

# Interleave the two read sets in a seeded order, so the file does not
# start with every mito read; gzip -n keeps no name or timestamp.
python3 - "${scratch}/mito.fastq" "${scratch}/nuclear.fastq" "${SEED}" \
    > "${scratch}/ont_reads.fastq" <<'PYTHON'
import random
import sys

records = []
for path in sys.argv[1:3]:
    with open(path) as handle:
        lines = handle.read().splitlines()
    records += ["\n".join(lines[i:i + 4]) for i in range(0, len(lines), 4)]
rng = random.Random(int(sys.argv[3]))
keyed = sorted((rng.random(), i) for i in range(len(records)))
sys.stdout.write("".join(records[i] + "\n" for _, i in keyed))
PYTHON
gzip -n -9 < "${scratch}/ont_reads.fastq" > "${OUTDIR}/ont_reads.fastq.gz"
cp "${scratch}/numts.tsv" "${OUTDIR}/numts.tsv"

printf '%s\n' "sample,biosample,platform,reads_1,reads_2,genetic_code" \
    "biroi_demo,DEMO_SYNTHETIC,ont,ont_reads.fastq.gz,,5" \
    > "${OUTDIR}/samplesheet.csv"

echo "demo dataset written to ${OUTDIR}"
