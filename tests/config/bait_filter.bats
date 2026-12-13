#!/usr/bin/env bats
#
# RCR-08 the nucleotide-bait hits are filtered before they recruit:
#        bin/filter_bait_hits.py keeps a read aligned over
#        --bait_nucleotides_min_aligned_fraction of its length at
#        --bait_nucleotides_min_identity (defaults 0.8, 0.8; D18)

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "RCR-08g the minimap2 bait hits are filtered, and the filtered ones are merged" {
    nf_valid -stub-run --skip_annotation --bait_nucleotides "${FIXTURES}/reads/toy_mito.fasta"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script FILTER_BAIT_HITS ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no FILTER_BAIT_HITS"; return 1; }
    grep -q "filter_bait_hits.py --paf in/ont_s.baits.paf --out ont_s.baits.paf --min-aligned-fraction 0.8 --min-identity 0.8" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script MERGE_READ_IDS ont_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--bait nucleotide=hits/ont_s.baits.paf" "${script}"
}

@test "RCR-08h the two cut-offs are parameters" {
    nf_valid -stub-run --skip_annotation --bait_nucleotides "${FIXTURES}/reads/toy_mito.fasta" \
        --bait_nucleotides_min_aligned_fraction 0.5 --bait_nucleotides_min_identity 0.9
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--min-aligned-fraction 0.5 --min-identity 0.9" \
        "$(task_script FILTER_BAIT_HITS ont_s "${BATS_TEST_TMPDIR}")"
}

@test "RCR-08i cut-offs outside (0, 1] are rejected at startup" {
    nf_valid --bait_nucleotides_min_identity 0
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"bait_nucleotides_min_identity"* ]] || { echo "${output}"; return 1; }
    no_process_ran
    nf_valid --bait_nucleotides_min_aligned_fraction 1.5
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"bait_nucleotides_min_aligned_fraction"* ]]
}

@test "RCR-08j without --bait_nucleotides nothing is filtered" {
    nf_valid -stub-run --skip_annotation
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"FILTER_BAIT_HITS"* ]]
}
