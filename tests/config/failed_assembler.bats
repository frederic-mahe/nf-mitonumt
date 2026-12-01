#!/usr/bin/env bats
#
# ASM-14 a failed assembler is left out: an assembler missing an assembly
#        for any read set is dropped whole (warning); the sample goes on
#        with >= 2 assemblers left (autocycler) or >= 1 (select), else it
#        is dropped with an ERROR line; <sample>.assemblers.tsv in
#        <sample>/assembly/; the run exits non-zero.
# RPT-03 every sample gets a summary row: one without a mitogenome or a
#        partial result says failed_assembly or failed.
#
# all_platforms.csv: ont_s (flye, raven, metamdbg, myloasm; autocycler,
# 4 read sets), clr_s (flye, raven, canu; select), and three others.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# Make process $1 fail when the Groovy condition $2 holds (as in WF-05).
fail_when() {
    printf "process { withName: '%s' { beforeScript = { %s ? 'exit 1' : 'true' } } }\n" \
        "${1}" "${2}" >> "${BATS_TEST_TMPDIR}/fail.config"
}

run_all() {
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/fail.config" \
        --input "${SHEETS}/all_platforms.csv"
}

# The assembly files a task staged in its work directory.
staged_assemblies() {
    local script
    script="$(task_script "${1}" "${2}" "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || return 1
    find -L "$(dirname "${script}")" -name '*.fasta' -path '*assembl*' -printf '%f\n' | LC_ALL=C sort
}

# The `source` field of a sample's own summary row (the gathered table
# takes its header from the first file; under -stub-run the SAMPLE_SUMMARY
# stub writes only sample and length).
summary_source() {
    local -r file="${BATS_TEST_TMPDIR}/out/${1}/${1}.summary.tsv"
    [ -f "${file}" ] || return 0
    awk -F'\t' '
        NR == 1 { for (i = 1; i <= NF; i++) if ($i == "source") c = i; next }
        c { print $c }
    ' "${file}"
}

# True when the gathered summary has a row for sample $1.
gathered() {
    grep -q "^${1}	" "${BATS_TEST_TMPDIR}/out/pipeline_info/summary.tsv"
}

@test "ASM-14a an assembler failing on every read set is left out; the consensus goes on" {
    fail_when FLYE_ASSEMBLE "task.tag.startsWith('ont_s:')"
    run_all
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" == *"ont_s: flye failed on 4 of 4 read sets, left out"* ]] || { echo "${output}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ] || { echo "no mitogenome"; return 1; }
    run staged_assemblies AUTOCYCLER_CONSENSUS ont_s
    [ "${status}" -eq 0 ] || { echo "no AUTOCYCLER_CONSENSUS"; return 1; }
    [ "$(grep -c . <<< "${output}")" -eq 12 ] || { echo "${output}"; return 1; }
    run ! grep -q flye <<< "${output}"
    local table="${BATS_TEST_TMPDIR}/out/ont_s/assembly/ont_s.assemblers.tsv"
    [ -s "${table}" ] || { echo "no assemblers.tsv"; return 1; }
    grep -q "^flye	4	0	failed$" "${table}" || { cat "${table}"; return 1; }
    grep -q "^raven	4	4	used$" "${table}" || { cat "${table}"; return 1; }
}

@test "ASM-14b one failed read set leaves the whole assembler out" {
    fail_when FLYE_ASSEMBLE "task.tag == 'ont_s:sample_02'"
    run_all
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"ont_s: flye failed on 1 of 4 read sets, left out"* ]] || { echo "${output}"; return 1; }
    run staged_assemblies AUTOCYCLER_CONSENSUS ont_s
    [ "$(grep -c . <<< "${output}")" -eq 12 ] || { echo "${output}"; return 1; }
    grep -q "^flye	4	3	failed$" "${BATS_TEST_TMPDIR}/out/ont_s/assembly/ont_s.assemblers.tsv"
}

@test "ASM-14c fewer than 2 assemblers left: the sample is dropped with an ERROR line" {
    fail_when FLYE_ASSEMBLE "task.tag.startsWith('ont_s:')"
    fail_when RAVEN_ASSEMBLE "task.tag.startsWith('ont_s:')"
    fail_when METAMDBG_ASSEMBLE "task.tag.startsWith('ont_s:')"
    run_all
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"ERROR: ont_s: 1 assembler(s) left (at least 2 needed); failed: flye, metamdbg, raven"* ]] \
        || { echo "${output}"; return 1; }
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
    [ "$(summary_source ont_s)" = "failed_assembly" ] || { echo "source: $(summary_source ont_s)"; return 1; }
    gathered ont_s
}

@test "ASM-14d consensus select: the failed assembler is left out of the pool" {
    fail_when CANU_ASSEMBLE "true"
    run_all
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"clr_s: canu failed on 1 of 1 read sets, left out"* ]] || { echo "${output}"; return 1; }
    local script
    script="$(task_script POOL_ASSEMBLIES clr_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no POOL_ASSEMBLIES"; return 1; }
    grep -q "flye=" "${script}"
    run ! grep -q "canu=" "${script}"
    [ -s "${BATS_TEST_TMPDIR}/out/clr_s/clr_s.mitogenome.fa" ]
}

@test "ASM-14e without failures every assembler is used" {
    : > "${BATS_TEST_TMPDIR}/fail.config"
    run_all
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"left out"* ]]
    local table="${BATS_TEST_TMPDIR}/out/ont_s/assembly/ont_s.assemblers.tsv"
    [ "$(cut -f4 "${table}" | sort -u)" = "$(printf 'status\nused')" ] || { cat "${table}"; return 1; }
}

@test "RPT-03a a sample failing before assembly gets a 'failed' summary row" {
    fail_when CHOPPER_FILTER "task.tag == 'ont_s'"
    run_all
    [ "${status}" -ne 0 ]
    [ "$(summary_source ont_s)" = "failed" ] || { echo "source: $(summary_source ont_s)"; return 1; }
    local sample
    for sample in ont_s clr_s hifi_s ill_s pair_s ; do
        gathered "${sample}" || { echo "no row for ${sample}"; return 1; }
    done
}
