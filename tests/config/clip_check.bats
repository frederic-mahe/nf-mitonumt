#!/usr/bin/env bats
#
# ASM-10 read-clipping check (D33), wiring: with clip_check in the sample's
#        platform entry, the reads the assemblers saw are subsampled
#        (rasusa, --clip_reads, --seed), mapped to the doubled draft with
#        the platform's preset (PAF sorted), scored by
#        bin/score_clipping.py, and the selection gets --clipping and
#        --clip_max_fraction; <sample>.clipping.tsv is published in
#        <sample>/assembly/. Off for every platform by default.
#
# The score and the veto are tested in tests/python/test_score_clipping.py
# and tests/python/test_select_mito_contig_clipping.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

on_config() {
    printf '%s\n' "params.platforms.${1}.clip_check = true" > "${BATS_TEST_TMPDIR}/c.config"
}

@test "ASM-10p Illumina with clip_check: subsample, map to the doubled draft, score, veto" {
    on_config illumina
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/c.config" \
        --input "${SHEETS}/illumina.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script RASUSA_SUBSAMPLE ill_s "${run}")"
    [ -f "${script}" ] || { echo "no RASUSA_SUBSAMPLE"; return 1; }
    grep -q "rasusa reads --num 2000000 --seed 1 -o ill_s.clip_1.fastq.gz -o ill_s.clip_2.fastq.gz ill_R1.fastq ill_R2.fastq" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script DOUBLE_DRAFT ill_s "${run}")"
    [ -f "${script}" ] || { echo "no DOUBLE_DRAFT"; return 1; }
    script="$(task_script MINIMAP2_CLIP ill_s:clip "${run}")"
    [ -f "${script}" ] || { echo "no MINIMAP2_CLIP"; return 1; }
    grep -q "minimap2 -x sr -c --secondary=no -t [0-9]* ill_s.x2.fasta ill_s.clip_1.fastq.gz ill_s.clip_2.fastq.gz | LC_ALL=C sort -k1,1 -k6,6 -k8,8n -k3,3n > ill_s.clip.paf" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script SCORE_CLIPPING ill_s "${run}")"
    [ -f "${script}" ] || { echo "no SCORE_CLIPPING"; return 1; }
    grep -q "score_clipping.py --fasta input/[^ ]* --paf ill_s.clip.paf --out ill_s.clipping.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script SELECT_MITO_CONTIG ill_s "${run}")"
    grep -q -- "--clipping ill_s.clipping.tsv --max-clip-fraction 0.2 " "${script}" \
        || { cat "${script}"; return 1; }
    [ -s "${run}/out/ill_s/assembly/ill_s.clipping.tsv" ]
}

@test "ASM-10q --clip_reads, --seed and --clip_max_fraction reach the tools" {
    on_config illumina
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/c.config" \
        --input "${SHEETS}/illumina.csv" --clip_reads 500000 --seed 42 \
        --clip_max_fraction 0.35
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--num 500000 --seed 42 " "$(task_script RASUSA_SUBSAMPLE ill_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--max-clip-fraction 0.35 " "$(task_script SELECT_MITO_CONTIG ill_s "${BATS_TEST_TMPDIR}")"
}

@test "ASM-10r PacBio CLR: the recruited candidate reads are subsampled, single-end" {
    on_config pacbio_clr
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/c.config" \
        --input "${SHEETS}/pacbio_clr.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script RASUSA_SUBSAMPLE clr_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no RASUSA_SUBSAMPLE"; return 1; }
    grep -qE "rasusa reads --num 2000000 --seed 1 -o clr_s.clip_1.fastq.gz clr_s[.]candidates_1[.]fastq[.]gz\$" "${script}" \
        || { cat "${script}"; return 1; }
    run ! grep -q "clr.fastq" "${script}"
    grep -q "minimap2 -x map-pb " "$(task_script MINIMAP2_CLIP clr_s:clip "${BATS_TEST_TMPDIR}")"
}

@test "ASM-10s off by default: no subsample and a plain selection" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"RASUSA_SUBSAMPLE"* ]]
    [[ "${output}" != *"SCORE_CLIPPING"* ]]
    local file
    while read -r file ; do
        run ! grep -q -- "--clipping" "${file}"
    done < <(task_scripts SELECT_MITO_CONTIG "${BATS_TEST_TMPDIR}")
}

@test "ASM-10t bad values fail at startup" {
    local bad
    for bad in 0 -5 abc 1.5 ; do
        nf_valid -stub-run --clip_reads "${bad}"
        [ "${status}" -ne 0 ]
        [[ "${output}" == *"'clip_reads'"* ]] || { echo "${output}"; return 1; }
        no_process_ran
    done
    for bad in 0 1.5 abc ; do
        nf_valid -stub-run --clip_max_fraction "${bad}"
        [ "${status}" -ne 0 ]
        [[ "${output}" == *"'clip_max_fraction'"* ]] || { echo "${output}"; return 1; }
        no_process_ran
    done
    printf '%s\n' "params.platforms.illumina.clip_check = 'yes'" > "${BATS_TEST_TMPDIR}/bad.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"clip_check"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}
