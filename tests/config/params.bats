#!/usr/bin/env bats
#
# Startup validation: WF-03 (one aggregated report, before any process),
# PRM-01 (undeclared parameters), PRM-04 (booleans), PRM-05
# (--mitos_refdata), PRM-06 (--outdir), RPR-01 (--seed), SS-06/SS-07 (the
# samplesheet options as main.nf passes them), OUT-03 (--publish_mode).
#
# Each failing case must stop before the first process: the assertion is
# made on the absence of "Submitted process" lines, not only on the exit
# status. The valid cases run under -stub-run, so no tool is needed.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# ------------------------------------------------------------------- WF-03

@test "WF-03a several problems are reported together, before any process" {
    nf_run --input "${SHEETS}/ont.csv" \
           --seed -1 --skip_annotation maybe --publish_mode move
    [ "${status}" -ne 0 ]
    [ "$(grep -c 'Parameter validation failed' <<< "${output}")" -eq 1 ]
    [[ "${output}" == *"'outdir' is required"* ]]
    [[ "${output}" == *"'seed' must be a non-negative integer"* ]]
    [[ "${output}" == *"'skip_annotation' must be true or false"* ]]
    [[ "${output}" == *"'publish_mode' must be one of"* ]]
    no_process_ran
}

@test "WF-03b samplesheet errors join the same report" {
    nf_run --input "${SHEETS}/invalid.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --skip_annotation true --seeed 3
    [ "${status}" -ne 0 ]
    [ "$(grep -c 'Parameter validation failed' <<< "${output}")" -eq 1 ]
    [[ "${output}" == *"unknown parameter 'seeed'"* ]]
    [[ "${output}" == *"line 2: sample 'bad name'"* ]]
    [[ "${output}" == *"line 3: platform 'nanopore'"* ]]
    [[ "${output}" == *"line 4: reads_1 file '../reads/missing.fastq'"* ]]
    no_process_ran
}

@test "WF-03c --input is required" {
    nf_run --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation true
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'input' is required"* ]]
    no_process_ran
}

@test "WF-03d a missing samplesheet is reported" {
    nf_run --input "${BATS_TEST_TMPDIR}/nope.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation true
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"nope.csv"* ]]
    [[ "${output}" == *"Parameter validation failed"* ]]
    no_process_ran
}

@test "WF-03e a valid invocation passes validation and runs" {
    nf_valid -stub-run
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"Parameter validation failed"* ]]
    some_process_ran
}

# ------------------------------------------------------------------ PRM-01

@test "PRM-01a an undeclared parameter aborts, with the nearest name" {
    nf_valid --seeed 3
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"unknown parameter 'seeed'. Did you mean 'seed'?"* ]]
    no_process_ran
}

@test "PRM-01b every undeclared parameter is listed" {
    nf_valid --assembler flye --outdirr x --zzzzzz 1
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"unknown parameter 'assembler'. Did you mean 'assemblers'?"* ]]
    [[ "${output}" == *"unknown parameter 'outdirr'. Did you mean 'outdir'?"* ]]
    [[ "${output}" == *"unknown parameter 'zzzzzz'."* ]]
    no_process_ran
}

@test "PRM-01c no suggestion when nothing is close" {
    nf_valid --zzzzzz 1
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"unknown parameter 'zzzzzz'."* ]]
    [[ "${output}" != *"Did you mean"* ]]
}

@test "PRM-01d a camelCase spelling of a declared parameter is not unknown" {
    # Nextflow mirrors every --snake_case parameter as camelCase (and back)
    # in `params`; the check must not report its own parameter as unknown.
    nf_valid -stub-run --skip_annotation false --genetic_code 5
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"unknown parameter"* ]]
}

# ------------------------------------------------------------------ PRM-04

@test "PRM-04a booleans given as strings on the command line are coerced" {
    nf_valid -stub-run --force_combine false --flye_deterministic true \
             --skip_annotation false
    [ "${status}" -eq 0 ]
}

@test "PRM-04b 'false' given as a string really disables annotation" {
    # The classic trap: the string 'false' is truthy in Groovy.
    nf_valid -stub-run --skip_annotation false
    [ "${status}" -eq 0 ]
    [[ "${output}" == *"MITOS2_ANNOTATE"* ]]
    nf_valid -stub-run --skip_annotation true
    [ "${status}" -eq 0 ]
    [[ "${output}" != *"MITOS2_ANNOTATE"* ]]
}

@test "PRM-04c any other value of a boolean is rejected" {
    local name
    for name in force_combine flye_deterministic skip_annotation help ; do
        nf_valid "--${name}" yes
        [ "${status}" -ne 0 ] || { echo "--${name} yes accepted"; return 1; }
        [[ "${output}" == *"'${name}' must be true or false (got: 'yes')"* ]] || {
            echo "--${name} yes: no message"; echo "${output}"; return 1
        }
    done
}

# ------------------------------------------------------------------ PRM-05

@test "PRM-05a --mitos_refdata is required when annotation runs" {
    nf_run --input "${SHEETS}/ont.csv" --outdir "${BATS_TEST_TMPDIR}/out"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'mitos_refdata' is required"* ]]
    no_process_ran
}

@test "PRM-05b --mitos_refdata is not required with --skip_annotation" {
    nf_run -stub-run --input "${SHEETS}/ont.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation
    [ "${status}" -eq 0 ]
}

@test "PRM-05c --mitos_refdata must exist" {
    nf_run --input "${SHEETS}/ont.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
           --mitos_refdata "${BATS_TEST_TMPDIR}/no_such_dir"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'mitos_refdata'"*"does not exist"* ]]
    no_process_ran
}

# ------------------------------------------------------------------ PRM-06

@test "PRM-06 --outdir is required" {
    nf_run --input "${SHEETS}/ont.csv" --mitos_refdata "${FIXTURES}/mitos_refdata"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'outdir' is required"* ]]
    no_process_ran
}

# ------------------------------------------------------------------ RPR-01

@test "RPR-01a --seed defaults to 1" {
    run nf_flat
    [[ "${output}" == *"params.seed = 1"* ]]
}

@test "RPR-01b --seed accepts any non-negative integer" {
    nf_valid -stub-run --seed 0
    [ "${status}" -eq 0 ]
    nf_valid -stub-run --seed 4294967295
    [ "${status}" -eq 0 ]
}

@test "RPR-01c anything else is rejected at startup" {
    local value
    for value in -1 1.5 abc '' ; do
        nf_valid --seed "${value}"
        [ "${status}" -ne 0 ] || { echo "--seed '${value}' accepted"; return 1; }
        [[ "${output}" == *"'seed' must be a non-negative integer"* ]] || {
            echo "--seed '${value}': no message"; return 1
        }
        no_process_ran
    done
}

# ----------------------------------------------------------- SS-06, SS-07

@test "SS-07g --genetic_code must be an NCBI table" {
    local value
    for value in 7 abc 0 ; do
        nf_valid --genetic_code "${value}"
        [ "${status}" -ne 0 ] || { echo "--genetic_code ${value} accepted"; return 1; }
        [[ "${output}" == *"genetic_code"* ]]
        no_process_ran
    done
}

@test "SS-07h --genetic_code defaults to 5" {
    run nf_flat
    [[ "${output}" == *"params.genetic_code = 5"* ]]
}

@test "SS-06f --force_combine reaches the parser and its warning is logged" {
    cp -r "${FIXTURES}/reads" "${BATS_TEST_TMPDIR}/reads"
    mkdir "${BATS_TEST_TMPDIR}/sheets"
    printf '%s\n' "sample,biosample,platform,reads_1,reads_2" \
        "mixed,BS_A,ont,../reads/ont.fastq," \
        "mixed,BS_B,illumina,../reads/ill_R1.fastq,../reads/ill_R2.fastq" \
        > "${BATS_TEST_TMPDIR}/sheets/mixed.csv"
    nf_run --input "${BATS_TEST_TMPDIR}/sheets/mixed.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"sample 'mixed' combines long and short reads"* ]]
    nf_run -stub-run --input "${BATS_TEST_TMPDIR}/sheets/mixed.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation \
           --force_combine
    [ "${status}" -eq 0 ]
    [[ "${output}" == *"WARN"*"sample 'mixed' combines long and short reads"* ]]
}

# ------------------------------------------------------------------ OUT-03

@test "OUT-03a --publish_mode defaults to copy" {
    run nf_flat
    [[ "${output}" == *"params.publish_mode = 'copy'"* ]]
}

@test "OUT-03b copy, link, symlink and rellink are accepted; others are not" {
    local mode
    for mode in copy link symlink rellink ; do
        nf_valid -stub-run --publish_mode "${mode}"
        [ "${status}" -eq 0 ] || { echo "--publish_mode ${mode} refused"; return 1; }
    done
    for mode in move copyNoFollow COPY ; do
        nf_valid --publish_mode "${mode}"
        [ "${status}" -ne 0 ] || { echo "--publish_mode ${mode} accepted"; return 1; }
        [[ "${output}" == *"'publish_mode' must be one of"* ]]
        no_process_ran
    done
}
