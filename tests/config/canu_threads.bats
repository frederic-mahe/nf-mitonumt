#!/usr/bin/env bats
#
# ASM-07 Canu runs on any thread count, one included: each of its steps
#        gets the task's CPUs (by default some steps want at least 2)

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "ASM-07a with one CPU, every Canu step is given one thread" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/pacbio_clr.csv" \
        --max_cpus 1
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_scripts CANU_ASSEMBLE "${BATS_TEST_TMPDIR}" | head -n 1)"
    [ -f "${script}" ]
    grep -q "maxThreads=1 " "${script}"
    local step
    for step in cor cormhap corovl obtovl utgovl ovb ovs red oea bat cns meryl ; do
        grep -q " ${step}Threads=1\b" "${script}" \
            || { echo "no ${step}Threads=1:"; cat "${script}"; return 1; }
    done
}
