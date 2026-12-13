#!/usr/bin/env bats
#
# Empty assemblies before the consensus (M1, D23):
#   ASM-04 an assembly with no sequence is dropped before Autocycler, with
#          a warning naming it; with fewer than 2 left the sample fails,
#          the other samples finish, the run exits non-zero
#
# Assemblies are emptied with a test-only config: afterScript truncates
# the task's FASTA output under -stub-run, as an assembler that finds
# nothing would leave it.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# empty_when GROOVY_CONDITION (on task.tag and task.process)
empty_when() {
    printf "process { withName: '.*_ASSEMBLE' { afterScript = { (%s) ? 'for f in *.fasta ; do : > \$f ; done' : 'true' } } }\n" \
        "${1}" > "${BATS_TEST_TMPDIR}/empty.config"
}

run_all_platforms() {
    nf_run -stub-run -c "${BATS_TEST_TMPDIR}/empty.config" \
        --input "${SHEETS}/all_platforms.csv" \
        --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation
}

@test "ASM-04a an empty assembly is dropped, named in a warning, and the sample goes on" {
    empty_when "task.tag == 'ont_s:sample_02' && task.process.endsWith('RAVEN_ASSEMBLE')"
    run_all_platforms
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"ont_s: empty assembly dropped before the consensus: ont_s.sample_02.raven.fasta"* ]] \
        || { echo "${output}"; return 1; }
    local staged
    staged="$(dirname "$(task_script AUTOCYCLER_CONSENSUS ont_s "${BATS_TEST_TMPDIR}")")/assemblies"
    [ -d "${staged}" ]
    [ ! -e "${staged}/ont_s.sample_02.raven.fasta" ]
    [ -e "${staged}/ont_s.sample_01.raven.fasta" ]
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
}

@test "ASM-04b with fewer than 2 assemblies left the sample fails, the others finish" {
    empty_when "task.tag.startsWith('ont_s:') && !(task.process.endsWith('FLYE_ASSEMBLE') && task.tag == 'ont_s:sample_01')"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
    grep -q "ERROR: ont_s: non-empty assemblies: 1, at least 2 needed (ASM-04)" \
        "$(dirname "$(task_script AUTOCYCLER_CONSENSUS ont_s "${BATS_TEST_TMPDIR}")")/.command.err"
    local sample
    for sample in clr_s hifi_s ill_s pair_s ; do
        [ -s "${BATS_TEST_TMPDIR}/out/${sample}/${sample}.mitogenome.fa" ] || {
            echo "${sample}: no mitogenome"; return 1
        }
    done
}
