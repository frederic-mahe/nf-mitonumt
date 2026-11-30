#!/usr/bin/env bats
#
# RPT-01 one summary row per sample (bin/sample_summary.py, tested in
#        tests/python/), published as <sample>/<sample>.summary.tsv and
#        gathered into pipeline_info/summary.tsv
# RPT-02 junction support, minimum depth and mito read share, from the
#        polishing map and the filtered-read statistics

bats_require_minimum_version 1.5.0

setup_file() {
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    export RUN="${BATS_FILE_TMPDIR}/all"
    if command -v nextflow > /dev/null 2>&1 ; then
        shared_stub_run "${RUN}" --input "${SHEETS}/all_platforms.csv" \
            --mitos_refdata "${FIXTURES}/mitos_refdata"
    fi
}

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    [ "$(cat "${RUN}/status")" = "0" ] || { cat "${RUN}/log"; return 1; }
}

@test "RPT-01f every sample gets its summary, gathered in pipeline_info/" {
    local sample
    for sample in ont_s clr_s hifi_s ill_s pair_s ; do
        [ -s "${RUN}/out/${sample}/${sample}.summary.tsv" ] || {
            echo "no summary for ${sample}"; return 1
        }
    done
    local -r all="${RUN}/out/pipeline_info/summary.tsv"
    [ -s "${all}" ]
    [ "$(head -n 1 "${all}" | cut -f 1)" = "sample" ]
    [ "$(tail -n +2 "${all}" | cut -f 1 | LC_ALL=C sort | tr '\n' ' ')" = "clr_s hifi_s ill_s ont_s pair_s " ]
}

@test "RPT-01g the summary reads the polishing table and the annotation when they exist" {
    local script
    script="$(task_script SAMPLE_SUMMARY ont_s "${RUN}")"
    grep -q -- "--polish-table ont_s.polish_reads.tsv" "${script}" || { cat "${script}"; return 1; }
    grep -q -- "--bed annotation/result.bed" "${script}"
    script="$(task_script SAMPLE_SUMMARY hifi_s "${RUN}")"
    run ! grep -q -- "--polish-table" "${script}"
}

@test "RPT-02e the summary reads the polishing map and the read statistics when they exist" {
    local script
    script="$(task_script SAMPLE_SUMMARY ont_s "${RUN}")"
    grep -q -- "--select-paf ont_s.select.paf" "${script}" || { cat "${script}"; return 1; }
    grep -q -- "--read-stats ont_s.filtered.nanoq.txt" "${script}"
    script="$(task_script SAMPLE_SUMMARY hifi_s "${RUN}")"
    run ! grep -q -- "--select-paf\|--read-stats" "${script}"
}
