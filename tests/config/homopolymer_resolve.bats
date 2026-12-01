#!/usr/bin/env bats
#
# CUR-06 homopolymer resolution (D34), wiring: with curation.resolve (it
#        needs curation.frame) and annotation on, bin/homopolymer_resolve.py
#        reads the frame check's table and the homopolymer tables (long; the
#        short-read one for a long+short sample), with --resolve_margin;
#        <sample>.homopolymer_resolve.tsv is published in <sample>/curation/.
#        Off by default on every platform.
#
# The scoring itself is tested in tests/python/test_homopolymer_resolve.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

@test "CUR-06n ONT with curation.resolve: the frame and homopolymer tables reach the module" {
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: true, frame: true, resolve: true]" \
        > "${BATS_TEST_TMPDIR}/r.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/r.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script HOMOPOLYMER_RESOLVE ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no HOMOPOLYMER_RESOLVE"; return 1; }
    grep -q "homopolymer_resolve.py --frame ont_s.frame.tsv --long-table ont_s.homopolymers.tsv --margin 0.05 --out ont_s.homopolymer_resolve.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.homopolymer_resolve.tsv" ]
}

@test "CUR-06o a long+short sample: the short-read table too; --resolve_margin reaches it" {
    printf '%s\n' "params.platforms.pacbio_clr.curation = [homopolymers: true, frame: true, resolve: true]" \
        > "${BATS_TEST_TMPDIR}/r.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/r.config" --input "${SHEETS}/pair.csv" \
        --resolve_margin 0.2
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script HOMOPOLYMER_RESOLVE pair_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no HOMOPOLYMER_RESOLVE"; return 1; }
    grep -q -- "--frame pair_s.frame.tsv --short-table pair_s.homopolymers_sr.tsv --margin 0.2 " "${script}" \
        || { cat "${script}"; return 1; }
}

@test "CUR-06p off by default, never without annotation" {
    nf_valid -stub-run --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"HOMOPOLYMER_RESOLVE"* ]]
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: true, frame: true, resolve: true]" \
        > "${BATS_TEST_TMPDIR}/r.config"
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/r.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"HOMOPOLYMER_RESOLVE"* ]]
}

@test "CUR-06q resolve needs frame; a bad --resolve_margin fails at startup" {
    printf '%s\n' "params.platforms.ont.curation = [homopolymers: true, frame: false, resolve: true]" \
        > "${BATS_TEST_TMPDIR}/bad.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"curation.resolve needs curation.frame"* ]] || { echo "${output}"; return 1; }
    no_process_ran
    local bad
    for bad in 0 -1 abc 1.5 ; do
        nf_valid -stub-run --resolve_margin "${bad}"
        [ "${status}" -ne 0 ]
        [[ "${output}" == *"'resolve_margin'"* ]] || { echo "${output}"; return 1; }
        no_process_ran
    done
}
