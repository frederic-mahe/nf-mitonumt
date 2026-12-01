#!/usr/bin/env bats
#
# WF-05: each sample is processed independently. A failure in one
# sample's assembly does not alter another sample's published outputs,
# and the run still exits non-zero (WF-04; D08 option b: per-sample steps
# are ignored on failure, `workflow.failOnIgnore` turns any ignored
# failure into a non-zero exit).
#
# Failures are injected with test-only configs: `beforeScript = 'exit 1'`
# fails a task under -stub-run as a real tool failure would; a closure on
# task.tag fails one sample (or one subset) only.

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    # The reference: every sample's published files on the happy path.
    export HAPPY="${BATS_FILE_TMPDIR}/happy"
    mkdir -p "${HAPPY}"
    if command -v nextflow > /dev/null 2>&1 ; then
        (cd "${HAPPY}" && nextflow run "${REPO_ROOT}/main.nf" -ansi-log false \
            -stub-run -work-dir "${HAPPY}/work" \
            --input "${SHEETS}/all_platforms.csv" --outdir "${HAPPY}/out" \
            --mitos_refdata "${FIXTURES}/mitos_refdata" \
            > "${HAPPY}/log" 2>&1
         echo "$?" > "${HAPPY}/status") || true
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${HAPPY}/status")" = "0" ] || {
        echo "happy-path reference run failed"; cat "${HAPPY}/log"; return 1
    }
}

# fail_when PROCESS GROOVY_CONDITION_ON_task.tag
fail_when() {
    printf "process { withName: '%s' { beforeScript = { %s ? 'exit 1' : 'true' } } }\n" \
        "${1}" "${2}" > "${BATS_TEST_TMPDIR}/fail.config"
}

run_all_platforms() {
    nf_run -stub-run -c "${BATS_TEST_TMPDIR}/fail.config" \
        --input "${SHEETS}/all_platforms.csv" \
        --outdir "${BATS_TEST_TMPDIR}/out" \
        --mitos_refdata "${FIXTURES}/mitos_refdata"
}

# Every published file of SAMPLE, with its checksum, relative to the outdir.
published() {
    (cd "${1}" && find "${2}" -type f -exec md5sum {} + | LC_ALL=C sort -k2)
}

# Samples other than ${1}: identical published files in both runs.
others_unaltered() {
    local sample
    for sample in ont_s clr_s hifi_s ill_s pair_s ; do
        [ "${sample}" = "${1}" ] && continue
        [ -s "${BATS_TEST_TMPDIR}/out/${sample}/${sample}.mitogenome.fa" ] || {
            echo "${sample}: no mitogenome"; return 1
        }
        [ "$(published "${BATS_TEST_TMPDIR}/out" "${sample}")" \
          = "$(published "${HAPPY}/out" "${sample}")" ] || {
            echo "${sample}: published files differ from the happy path"; return 1
        }
    done
}

@test "WF-05a a failed assembly leaves the other samples' outputs unaltered" {
    # Canu runs for the PacBio CLR sample only. Since ASM-14 (2026-12-01)
    # the failed assembler is left out and clr_s goes on with Flye + Raven.
    fail_when CANU_ASSEMBLE "true"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    others_unaltered clr_s
    [ -s "${BATS_TEST_TMPDIR}/out/clr_s/clr_s.mitogenome.fa" ]
}

@test "WF-05b the failed sample is named in the log" {
    fail_when CANU_ASSEMBLE "true"
    run_all_platforms
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"CANU_ASSEMBLE"*"clr_s"* ]] || { echo "${output}"; return 1; }
}

@test "WF-05c one failed subset assembly leaves that assembler out, not a smaller share of it" {
    # ont_s and pair_s both go through Flye; only one of ont_s's four
    # subset assemblies fails. Since ASM-14 (2026-12-01) Flye is left out
    # whole and ont_s's consensus is built from the three others.
    fail_when FLYE_ASSEMBLE "task.tag == 'ont_s:sample_02'"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    others_unaltered ont_s
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
    run grep -c 'AUTOCYCLER_CONSENSUS (ont_s)' \
        "${BATS_TEST_TMPDIR}/out/pipeline_info/execution_trace.txt"
    [ "${output}" = "1" ]
}

@test "WF-05d a failure in one sample's last step spares the others" {
    fail_when MITOS2_ANNOTATE "task.tag == 'hifi_s'"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    others_unaltered hifi_s
}

@test "WF-05e software_versions.yml is still written after an ignored failure" {
    fail_when CANU_ASSEMBLE "true"
    run_all_platforms
    [ "${status}" -ne 0 ]
    [ -s "${BATS_TEST_TMPDIR}/out/pipeline_info/software_versions.yml" ]
}

@test "WF-05f a failure in the retry range spares the others once retries run out" {
    # Found on a real run (2026-11-29): after the last retry Nextflow
    # stopped the whole run and killed the other samples' tasks.
    printf "process { withName: 'CANU_ASSEMBLE' { beforeScript = 'exit 137' } }\n" \
        > "${BATS_TEST_TMPDIR}/fail.config"
    run_all_platforms
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    # the first attempt and two retries, per Canu task
    [ "$(grep -c 'CANU_ASSEMBLE' "${BATS_TEST_TMPDIR}/out/pipeline_info/execution_trace.txt")" -ge 3 ]
    others_unaltered clr_s
}
