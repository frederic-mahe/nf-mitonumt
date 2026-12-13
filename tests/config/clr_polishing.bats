#!/usr/bin/env bats
#
# PacBio CLR polishing (D26):
#   POL-08 no long-read polisher by default; short reads (SRP) polish
#          the draft when the sample has them; Racon stays available

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# The "NAME TAG" of every task of the last run in ${BATS_TEST_TMPDIR}/out
# (short process name, alias included; TAG empty when the task has none).
tasks() {
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) if ($i == "name") col = i; next }
                { name = $col; tag = ""
                  if (match(name, / \(.*\)$/)) { tag = substr(name, RSTART + 2, RLENGTH - 3); name = substr(name, 1, RSTART - 1) }
                  n = split(name, parts, ":"); print parts[n], tag }' \
        "${BATS_TEST_TMPDIR}/out/pipeline_info/execution_trace.txt" | LC_ALL=C sort
}

@test "POL-08a a CLR sample is not polished by default" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/pacbio_clr.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run tasks
    for step in DOUBLE_SEQUENCE MINIMAP2_ALIGN SELECT_POLISH_READS SEQKIT_POLISH \
                MINIMAP2_RACON1 RACON_POLISH1 MINIMAP2_RACON2 RACON_POLISH2 \
                MEDAKA_CONSENSUS BWAMEM2_ALIGN POLYPOLISH_POLISH PYPOLCA_POLISH ; do
        if [[ "${output}" == *"${step} clr_s"* ]] ; then
            echo "${step} ran:" ; echo "${output}" ; return 1
        fi
    done
    [ -s "${BATS_TEST_TMPDIR}/out/clr_s/clr_s.mitogenome.fa" ]
}

@test "POL-08b a CLR sample with short reads is polished by them only" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/pair.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run tasks
    for step in BWAMEM2_ALIGN POLYPOLISH_POLISH PYPOLCA_POLISH ; do
        [[ "${output}" == *"${step} pair_s"* ]] \
            || { echo "${step} did not run:" ; echo "${output}" ; return 1 ; }
    done
    for step in MINIMAP2_RACON1 RACON_POLISH1 RACON_POLISH2 MEDAKA_CONSENSUS ; do
        if [[ "${output}" == *"${step} "* ]] ; then
            echo "${step} ran:" ; echo "${output}" ; return 1
        fi
    done
}

@test "POL-08c --polisher racon still polishes a CLR sample in two rounds" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/pacbio_clr.csv" \
        --polisher racon
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run tasks
    for step in "SELECT_POLISH_READS clr_s" "RACON_POLISH1 clr_s:1" \
                "RACON_POLISH2 clr_s:2" ; do
        [[ "${output}" == *"${step}"* ]] \
            || { echo "${step} did not run:" ; echo "${output}" ; return 1 ; }
    done
    grep -q "clr_s.polish_1.fastq.gz" \
        "$(task_script RACON_POLISH2 clr_s:2 "${BATS_TEST_TMPDIR}")"
}
