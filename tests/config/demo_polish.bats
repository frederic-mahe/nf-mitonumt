#!/usr/bin/env bats
#
# DEM-05: on the demo, the NUMT-like reads are excluded from polishing
# (structural check on the polishing read list, not on the consensus).
#
# Runs the selection exactly as POLISH does, but outside Nextflow and on
# the reference mitogenome rather than an assembly: double_sequence.py ->
# minimap2 -x map-ont -c --secondary=no (sorted) -> select_polish_reads.py
# with the ONT cut-offs. Needs a real minimap2 (skipped without one).
#
# badread records each read's source in its header ("NC_137528.1,..." for
# mito reads, "nuclear,-strand,START-END" for the background), and
# assets/demo/numts.tsv lists the NUMT-like copies in the background.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools minimap2
    DEMO="${REPO_ROOT}/assets/demo"
    BIN="${REPO_ROOT}/bin"
}

select_on_demo() {
    cd "${BATS_TEST_TMPDIR}" || return 1
    python3 "${BIN}/double_sequence.py" "${DEMO}/NC_137528.1.fasta" > x2.fasta
    minimap2 -x map-ont -c --secondary=no -t 2 x2.fasta "${DEMO}/ont_reads.fastq.gz" \
        2> /dev/null | LC_ALL=C sort -k1,1 -k6,6 -k8,8n -k3,3n > reads.paf
    python3 "${BIN}/select_polish_reads.py" --paf reads.paf --min-identity 0.95 \
        --min-aligned-fraction 0.8 --table table.tsv --ids ids.txt
}

# Read IDs with their source, from the FASTQ headers: "id source start end".
sources() {
    zcat "${DEMO}/ont_reads.fastq.gz" | awk 'NR % 4 == 1 {
        id = substr($1, 2); split($2, f, ","); split(f[3], r, "-")
        print id, f[1], r[1], r[2] }'
}

@test "DEM-05a no read of the nuclear background, NUMT copies included, polishes" {
    select_on_demo
    [ -s ids.txt ]
    sources | LC_ALL=C sort -k1,1 > sources.txt
    LC_ALL=C sort ids.txt > ids.sorted
    LC_ALL=C join ids.sorted sources.txt > selected.txt
    # every selected read is found among the sources, and is a mito read
    [ "$(wc -l < selected.txt)" -eq "$(wc -l < ids.txt)" ]
    run awk '$2 != "NC_137528.1"' selected.txt
    [ -z "${output}" ] || { echo "non-mito reads selected:"; echo "${output}"; return 1; }
}

@test "DEM-05b the NUMT-like reads align to the mitogenome and are classed low_identity" {
    select_on_demo
    # nuclear reads overlapping a NUMT copy by >= 500 bp
    sources | awk 'NR == FNR { if (FNR > 1) { s[FNR] = $1; e[FNR] = $2 }; next }
        $2 == "nuclear" { for (i in s) { lo = ($3 > s[i]) ? $3 : s[i]; hi = ($4 < e[i]) ? $4 : e[i]
                                          if (hi - lo >= 500) { print $1; break } } }' \
        "${DEMO}/numts.tsv" - | LC_ALL=C sort > numt_reads.txt
    [ "$(wc -l < numt_reads.txt)" -ge 10 ]
    # most of them map (that is what makes them dangerous), none polishes
    tail -n +2 table.tsv | LC_ALL=C sort -k1,1 > table.sorted
    run bash -c "LC_ALL=C join numt_reads.txt table.sorted | awk '{ print \$7 }' | sort | uniq -c"
    echo "${output}"
    [[ "${output}" == *"low_identity"* ]]
    [[ "${output}" != *" polish"* ]]
}

@test "DEM-05c most mito reads polish" {
    select_on_demo
    local mito
    mito="$(sources | awk '$2 == "NC_137528.1"' | wc -l)"
    local kept
    kept="$(wc -l < ids.txt)"
    echo "${kept} of ${mito} mito reads selected"
    [ "$((kept * 100 / mito))" -ge 70 ]
}

@test "DEM-05d the selection on the demo is byte-identical across runs" {
    select_on_demo
    cp table.tsv first.tsv
    select_on_demo
    cmp first.tsv table.tsv
}
