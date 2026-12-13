#!/usr/bin/env bats
#
# RPR-06 tools still non-deterministic at a fixed seed and thread count
#        are listed in OBS (SPECIFICATIONS.md) with the evidence, and the
#        README says how their thread count is pinned. D03 found one:
#        MEGAHIT (OBS-01), which the pipeline runs on one thread.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
}

@test "RPR-06a MEGAHIT runs on one thread, whatever the CPUs available" {
    require_tools nextflow
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/illumina.csv" \
        --max_cpus 4
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_scripts MEGAHIT_ASSEMBLE "${BATS_TEST_TMPDIR}" | head -n 1)"
    [ -f "${script}" ]
    grep -q "megahit .* -t 1$" "${script}" || { cat "${script}"; return 1; }
}

@test "RPR-06b each OBS entry names a tool the README tells how to pin" {
    local -r spec="${REPO_ROOT}/SPECIFICATIONS.md"
    local -r readme="${REPO_ROOT}/README.md"
    grep -qE '^\| OBS-01 \| .*MEGAHIT.*' "${spec}"
    grep -qiE 'MEGAHIT.*(one|1) thread' "${readme}"
}
