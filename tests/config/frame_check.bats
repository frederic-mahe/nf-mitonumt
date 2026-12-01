#!/usr/bin/env bats
#
# CUR-05 frame check (D32), wiring: with curation.frame for the sample's
#        platform and annotation on, bin/frame_check.py reads the final
#        mitogenome, MITOS2's BED, the sample's genetic code, the
#        homopolymer table (CUR-01) when it is built and, for a long+short
#        sample (SRP), a second table from its selected short polishing
#        reads (minimap2 -x sr --cs); <sample>.frame.tsv and
#        <sample>.homopolymers_sr.tsv are published in <sample>/curation/.
#        Off by default on every platform.
#
# The check itself is tested in tests/python/test_frame_check.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "CUR-05n ONT with curation.frame: the check reads the homopolymer table and is published" {
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: true, frame: true]" \
        > "${BATS_TEST_TMPDIR}/f.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/f.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script FRAME_CHECK ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no FRAME_CHECK"; return 1; }
    grep -q "frame_check.py --fasta ont_s.mitogenome.fa --bed annotation/result.bed --code 5 --min-run 6 --long-table ont_s.homopolymers.tsv --out ont_s.frame.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.frame.tsv" ]
    # no short reads, no short-read table
    [ -z "$(task_script HOMOPOLYMER_TABLE_SR ont_s "${BATS_TEST_TMPDIR}")" ]
}

@test "CUR-05o the sample's genetic code and --homopolymer_min_run reach the check" {
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: true, frame: true]" \
        > "${BATS_TEST_TMPDIR}/f.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/f.config" --genetic_code 2 \
        --homopolymer_min_run 8
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script FRAME_CHECK ont_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--code 2 --min-run 8 " "${script}" || { cat "${script}"; return 1; }
}

@test "CUR-05p a long+short sample: the short polishing reads give a second table" {
    # pair.csv: PacBio CLR + Illumina; CLR has no long-read polisher, so
    # the short-read table is the only one.
    printf '%s\n' "params.platforms.pacbio_clr.curation = [homopolymers: true, frame: true]" \
        > "${BATS_TEST_TMPDIR}/f.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/f.config" --input "${SHEETS}/pair.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script MINIMAP2_CS_SR pair_s "${run}")"
    [ -f "${script}" ] || { echo "no MINIMAP2_CS_SR"; return 1; }
    grep -q "minimap2 -x sr -c --cs --secondary=no -t [0-9]* pair_s.mitogenome.fa pair_s.sr_polish" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script HOMOPOLYMER_TABLE_SR pair_s "${run}")"
    [ -f "${script}" ] || { echo "no HOMOPOLYMER_TABLE_SR"; return 1; }
    grep -q -- "--out pair_s.homopolymers_sr.tsv" "${script}" || { cat "${script}"; return 1; }
    [ -s "${run}/out/pair_s/curation/pair_s.homopolymers_sr.tsv" ]
    script="$(task_script FRAME_CHECK pair_s "${run}")"
    [ -f "${script}" ] || { echo "no FRAME_CHECK"; return 1; }
    grep -q -- "--short-table pair_s.homopolymers_sr.tsv --out pair_s.frame.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    run ! grep -q -- "--long-table" "${script}"
}

@test "CUR-05q curation.frame alone: the check runs without the long-read table" {
    # config maps merge: ONT's default homopolymers: true must be undone
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: false, frame: true]" \
        > "${BATS_TEST_TMPDIR}/f.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/f.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script FRAME_CHECK ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no FRAME_CHECK"; return 1; }
    [ -z "$(task_script HOMOPOLYMER_TABLE ont_s "${BATS_TEST_TMPDIR}")" ]
    run ! grep -q -- "--long-table" "${script}"
}

@test "CUR-05r off by default, and never without annotation" {
    nf_valid -stub-run --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"FRAME_CHECK"* ]]
    [[ "${output}" != *"HOMOPOLYMER_TABLE_SR"* ]]
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: true, frame: true]" \
        > "${BATS_TEST_TMPDIR}/f.config"
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/f.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"FRAME_CHECK"* ]]
}

@test "CUR-05s curation.frame must be true or false" {
    printf '%s\n' "params.platforms.ont.curation = [frame: 'yes']" > "${BATS_TEST_TMPDIR}/bad.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"curation.frame"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}
