#!/usr/bin/env bats
#
# ASM-13 Canu keeps every read the QC kept: minReadLength follows
#        --min_read_length, minOverlapLength = min(500, max(L - 100,
#        ceil(L / 2))) (CH2061: short ONT reads, Canu failed at its default
#        1 kb minimum).

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

canu_lengths() {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/pacbio_clr.csv" "$@"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script CANU_ASSEMBLE clr_s:all "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no CANU_ASSEMBLE"; return 1; }
    grep -o "minReadLength=[0-9]* minOverlapLength=[0-9]*" "${script}"
}

@test "ASM-13a by default Canu keeps reads from 300 bp (overlaps from 200)" {
    run canu_lengths
    [ "${output}" = "minReadLength=300 minOverlapLength=200" ] || { echo "${output}"; return 1; }
}

@test "ASM-13b the lengths follow --min_read_length, overlaps capped at 500" {
    run canu_lengths --min_read_length 1000
    [ "${output}" = "minReadLength=1000 minOverlapLength=500" ] || { echo "${output}"; return 1; }
    run canu_lengths --min_read_length 120
    [ "${output}" = "minReadLength=120 minOverlapLength=60" ] || { echo "${output}"; return 1; }
}
