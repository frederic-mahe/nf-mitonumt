#!/usr/bin/env bats
#
# Short-read (Illumina) path, M2:
#   ASM-08 consensus 'select': GetOrganelle's and MEGAHIT's contigs pooled,
#          the mito-contig selection (ASM-02) picks (D10 amended)
#   RCR-07 MEGAHIT assembles the reads GetOrganelle recruited (platform key
#          reads_from: [megahit: 'getorganelle'], D14); all reads when
#          GetOrganelle is not among the assemblers
#   PRM-07 --getorganelle_db: an optional GetOrganelle database directory,
#          staged into the task and exported as GETORG_PATH
#   ASM-09 GetOrganelle aims at --getorganelle_coverage (default 300x):
#          deeper data tangle its graph (full kohli: 819 bp lost at ~1,000x)

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

ill_run() {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/illumina.csv" "$@"
}

# ------------------------------------------------------------------ ASM-08

@test "ASM-08a Illumina pools both assemblies and selects the mito contig" {
    ill_run
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script POOL_ASSEMBLIES ill_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no POOL_ASSEMBLIES for ill_s"; return 1; }
    grep -q "getorganelle=" "${script}"
    grep -q "megahit=" "${script}"
    [ -f "$(task_script SELECT_MITO_CONTIG ill_s "${BATS_TEST_TMPDIR}")" ]
}

# ------------------------------------------------------------------ RCR-07

@test "RCR-07a MEGAHIT assembles the reads GetOrganelle recruited" {
    ill_run
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script MEGAHIT_ASSEMBLE ill_s:all "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ]
    grep -q "megahit -1 ill_s.all.getorganelle_reads_1.fastq.gz -2 ill_s.all.getorganelle_reads_2.fastq.gz " "${script}" \
        || { cat "${script}"; return 1; }
}

@test "RCR-07b without GetOrganelle, MEGAHIT assembles all the reads" {
    ill_run --assemblers megahit
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script MEGAHIT_ASSEMBLE ill_s:all "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ]
    grep -q "megahit -1 ill_R1.fastq -2 ill_R2.fastq " "${script}" \
        || { cat "${script}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/ill_s/ill_s.mitogenome.fa" ]
}

@test "RCR-07c a reads_from naming an unknown assembler fails at startup" {
    cat > "${BATS_TEST_TMPDIR}/bad.config" <<'EOF'
params.platforms.illumina.reads_from = [megahit: 'nonesuch']
EOF
    ill_run -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"reads_from"*"nonesuch"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}

# ------------------------------------------------------------------ PRM-07

@test "PRM-07a --getorganelle_db is staged and exported as GETORG_PATH" {
    mkdir -p "${BATS_TEST_TMPDIR}/go_db/SeedDatabase" "${BATS_TEST_TMPDIR}/go_db/LabelDatabase"
    ill_run --getorganelle_db "${BATS_TEST_TMPDIR}/go_db"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script GETORGANELLE_ASSEMBLE ill_s:all "${BATS_TEST_TMPDIR}")"
    grep -qF "GETORG_PATH=\"\$PWD/go_db\" get_organelle_from_reads.py " "${script}" \
        || { cat "${script}"; return 1; }
    [ -e "$(dirname "${script}")/go_db/SeedDatabase" ]
}

@test "PRM-07b a --getorganelle_db that does not exist fails at startup" {
    ill_run --getorganelle_db "${BATS_TEST_TMPDIR}/nowhere"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"getorganelle_db"*"does not exist"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}

@test "PRM-07c without --getorganelle_db, GetOrganelle uses its own default" {
    ill_run
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script GETORGANELLE_ASSEMBLE ill_s:all "${BATS_TEST_TMPDIR}")"
    run ! grep -q "GETORG_PATH" "${script}"
}

# ------------------------------------------------------------------ ASM-09

@test "ASM-09a GetOrganelle aims at 300x by default" {
    ill_run
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--reduce-reads-for-coverage 300 --random-seed " \
        "$(task_script GETORGANELLE_ASSEMBLE ill_s:all "${BATS_TEST_TMPDIR}")"
}

@test "ASM-09b --getorganelle_coverage sets the target" {
    ill_run --getorganelle_coverage 150
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--reduce-reads-for-coverage 150 " \
        "$(task_script GETORGANELLE_ASSEMBLE ill_s:all "${BATS_TEST_TMPDIR}")"
}

@test "ASM-09c a target that is not an integer above 10 is rejected at startup" {
    local bad
    for bad in 10 abc 0 ; do
        ill_run --getorganelle_coverage "${bad}"
        [ "${status}" -ne 0 ] || { echo "accepted ${bad}"; return 1; }
        [[ "${output}" == *"'getorganelle_coverage'"* ]] || { echo "${output}"; return 1; }
        no_process_ran
    done
}
