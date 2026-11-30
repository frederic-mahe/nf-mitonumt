#!/usr/bin/env bats
#
# POL-09 short-read polishing (SRP) of a long+short pair polishes with the
#        selected short reads only: mapped to the long-read-polished draft
#        (doubled) with the short-read platform's preset, selected with its
#        identity cut-off (POL-01, pairs by POL-07), extracted, then
#        bwa-mem2 -> Polypolish -> pypolca; the table is
#        <sample>.sr_polish_reads.tsv in <sample>/polish/

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "POL-09a CLR + Illumina: the short reads are selected before bwa-mem2" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/pair.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script MINIMAP2_SR pair_s:sr_select "${run}")"
    [ -f "${script}" ] || { echo "no MINIMAP2_SR"; return 1; }
    grep -q "minimap2 -x sr -c --secondary=no -t [0-9]* pair_s.x2.fasta ill_R1.fastq ill_R2.fastq |" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script SELECT_SR_READS pair_s "${run}")"
    grep -q -- "--min-identity 0.98 " "${script}" || { cat "${script}"; return 1; }
    grep -q -- "--table pair_s.sr_polish_reads.tsv" "${script}"
    grep -q -- "--paired" "${script}"
    script="$(task_script BWAMEM2_ALIGN pair_s "${run}")"
    # bwa-mem2 maps each mate file on its own (Polypolish)
    grep -q "pair_s.sr_polish_1.fastq.gz > pair_s_1.sam" "${script}" || { cat "${script}"; return 1; }
    grep -q "pair_s.sr_polish_2.fastq.gz > pair_s_2.sam" "${script}"
    [ -s "${run}/out/pair_s/polish/pair_s.sr_polish_reads.tsv" ]
}

@test "POL-09b ONT + Illumina: both tables, one per read set" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/pair_s/polish/pair_s.polish_reads.tsv" ]
    [ -s "${BATS_TEST_TMPDIR}/out/pair_s/polish/pair_s.sr_polish_reads.tsv" ]
}

@test "POL-09c an Illumina-only sample is selected once, as before" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/illumina.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"SELECT_SR_READS"* ]]
    [[ "${output}" != *"MINIMAP2_SR"* ]]
}
