#!/usr/bin/env bats
#
# RPR-09 switching a curation module on or off reruns, on -resume, only the
#        curation steps: the sample's meta map carries no `curation` entry
#        (it is an input of every task, so it would change every task's
#        hash), and the curation steps read it from the platform entry.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# Status (COMPLETED, CACHED, ...) of process $1's task in the trace under $2.
trace_status() {
    awk -F'\t' -v want="${1}" '
        NR == 1 { for (i = 1; i <= NF; i++) { if ($i == "name") n = i; if ($i == "status") s = i }; next }
        { name = $n; sub(/ \(.*$/, "", name); k = split(name, p, ":"); if (p[k] == want) print $s }
    ' "${2}/out/pipeline_info/execution_trace.txt" | sort -u
}

@test "RPR-09a turning the frame check on reruns only the curation steps" {
    valid_args
    nf_run -stub-run "${VALID_ARGS[@]}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ "$(trace_status FRAME_CHECK "${BATS_TEST_TMPDIR}")" = "" ]
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: true, frame: true]" \
        > "${BATS_TEST_TMPDIR}/frame.config"
    nf_run -stub-run "${VALID_ARGS[@]}" -resume -c "${BATS_TEST_TMPDIR}/frame.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ "$(trace_status FRAME_CHECK "${BATS_TEST_TMPDIR}")" = "COMPLETED" ] \
        || { echo "FRAME_CHECK: $(trace_status FRAME_CHECK "${BATS_TEST_TMPDIR}")"; return 1; }
    local process
    for process in CHOPPER_FILTER FLYE_ASSEMBLE AUTOCYCLER_CONSENSUS MEDAKA_CONSENSUS \
                   FINALIZE_MITOGENOME MITOS2_ANNOTATE HOMOPOLYMER_TABLE ; do
        [ "$(trace_status "${process}" "${BATS_TEST_TMPDIR}")" = "CACHED" ] \
            || { echo "${process}: $(trace_status "${process}" "${BATS_TEST_TMPDIR}")"; return 1; }
    done
}

@test "RPR-09b the curation switches still reach the curation steps" {
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: false, trna_rescue: true]" \
        > "${BATS_TEST_TMPDIR}/c.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"TRNA_RESCUE"* ]]
    [[ "${output}" != *"HOMOPOLYMER_TABLE"* ]]
}
