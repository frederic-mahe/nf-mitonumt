#!/usr/bin/env bats
#
# PRM-08 a path option given without a value (`--mitos_refdata` alone) is
#        reported as needing a value, on every supported Nextflow version
#        (26.x passes it as the string "true", 25.10 as true)

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "PRM-08a --mitos_refdata without a value asks for the directory" {
    nf_run --input "${SHEETS}/ont.csv" --outdir "${BATS_TEST_TMPDIR}/out" --mitos_refdata
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'mitos_refdata' is required"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PRM-08b --input and --outdir without a value ask for them" {
    nf_run --mitos_refdata "${FIXTURES}/mitos_refdata" --input --outdir
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'input' is required"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"'outdir' is required"* ]]
    no_process_ran
}

@test "PRM-08c --getorganelle_db and --bait_proteins without a value ask for a path" {
    nf_valid --getorganelle_db --bait_proteins
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'getorganelle_db' needs a directory"* ]] || { echo "${output}"; return 1; }
    [[ "${output}" == *"bait_proteins"* ]]
    [[ "${output}" != *"(true) does not exist"* ]]
    no_process_ran
}
