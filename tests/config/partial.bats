#!/usr/bin/env bats
#
# ASM-12 partial result, wiring: a sample whose mito-contig selection finds
#        no candidate still fails the run, and gets: the reads the
#        assemblers saw mapped to the draft (platform preset, sorted PAF),
#        bin/partial_pieces.py, <sample>/partial/ (pieces, report, links)
#        and a 'partial' summary row gathered in pipeline_info/summary.tsv.
#        Samples whose selection succeeds get none of it.
#
# The pieces, depths and links are tested in tests/python/test_partial_pieces.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# Make the selection fail for one sample (as the real script does when no
# contig passes ASM-02), the way the WF-05 tests make a process fail.
fail_selection() {
    printf "process { withName: 'SELECT_MITO_CONTIG' { beforeScript = { task.tag == '%s' ? 'exit 1' : 'true' } } }\n" \
        "${1}" > "${BATS_TEST_TMPDIR}/fail.config"
}

@test "ASM-12g no candidate: the sample fails and its partial result is published" {
    fail_selection ill_s
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/fail.config" \
        --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -ne 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script MINIMAP2_PARTIAL ill_s:partial "${run}")"
    [ -f "${script}" ] || { echo "no MINIMAP2_PARTIAL"; return 1; }
    grep -q "minimap2 -x sr -c --secondary=no -t [0-9]* [^ ]*fasta ill_R1.fastq ill_R2.fastq | LC_ALL=C sort -k1,1 -k6,6 -k8,8n -k3,3n > ill_s.partial.paf" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script PARTIAL_PIECES ill_s "${run}")"
    [ -f "${script}" ] || { echo "no PARTIAL_PIECES"; return 1; }
    grep -q "partial_pieces.py --sample ill_s --fasta input/[^ ]* --hits ill_s.draft.diamond.tsv --paf ill_s.partial.paf --out-fasta ill_s.partial.fasta --report ill_s.partial.tsv --links ill_s.partial_links.tsv --summary ill_s.summary.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    local f
    for f in partial/ill_s.partial.fasta partial/ill_s.partial.tsv partial/ill_s.partial_links.tsv ill_s.summary.tsv ; do
        [ -e "${run}/out/ill_s/${f}" ] || { echo "missing ${f}"; return 1; }
    done
    [ ! -e "${run}/out/ill_s/ill_s.mitogenome.fa" ]
    grep -q "^ill_s	" "${run}/out/pipeline_info/summary.tsv" \
        || { cat "${run}/out/pipeline_info/summary.tsv"; return 1; }
}

@test "ASM-12h a selected sample gets no partial result" {
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"PARTIAL_PIECES"* ]]
    [[ "${output}" != *"MINIMAP2_PARTIAL"* ]]
    local dirs
    dirs="$(find "${BATS_TEST_TMPDIR}/out" -type d -name partial)"
    [ -z "${dirs}" ] || { echo "${dirs}"; return 1; }
}

@test "ASM-12i the other samples are unaffected by one partial sample" {
    fail_selection ill_s
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/fail.config" \
        --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -ne 0 ]
    local sample
    for sample in ont_s clr_s hifi_s pair_s ; do
        [ -s "${BATS_TEST_TMPDIR}/out/${sample}/${sample}.mitogenome.fa" ] \
            || { echo "no mitogenome for ${sample}"; return 1; }
        [ ! -e "${BATS_TEST_TMPDIR}/out/${sample}/partial" ]
    done
}
