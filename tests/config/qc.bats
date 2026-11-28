#!/usr/bin/env bats
#
# Read QC and filtering (M1, draft):
#   QC-01 chopper -q <min_read_quality> -l <min_read_length> on platforms
#         whose preprocess.filter is chopper (ONT); no maximum length
#   QC-02 nanoq statistics before and after filtering, in <sample>/qc/
#   QC-03 --min_read_quality / --min_read_length validated at startup
#
# Command lines are read from the stub run's .command.sh (the stubs record
# the command they stand for).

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

# ------------------------------------------------------------------ QC-01

@test "QC-01a ONT reads go through chopper -q 10 -l 300, with no maximum length" {
    local script
    script="$(task_script CHOPPER_FILTER ont_s "${RUN}")"
    [ -f "${script}" ]
    grep -q "chopper -q 10 -l 300 -t [0-9]* -i ont.fastq | gzip -n > ont_s.filtered.fastq.gz" "${script}"
    run ! grep -qE -- "--maxlength|--maxqual| -l [0-9]+ .* -l " "${script}"
}

@test "QC-01b only platforms whose preprocess.filter is chopper are filtered" {
    run awk -F'\t' 'NR > 1 && $3 ~ /CHOPPER_FILTER/ { sub(/.*\(/, "", $3); sub(/\)/, "", $3); print $3 }' \
        "${RUN}/out/pipeline_info/execution_trace.txt"
    # ont_s and pair_s (ONT + Illumina): the ONT reads only
    [ "$(LC_ALL=C sort <<< "${output}" | tr '\n' ' ')" = "ont_s pair_s " ]
}

@test "QC-01c the cut-offs are parameters" {
    nf_valid -stub-run --skip_annotation --min_read_quality 7 --min_read_length 500
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    run task_script CHOPPER_FILTER ont_s "${BATS_TEST_TMPDIR}"
    grep -q "chopper -q 7 -l 500 " "${output}"
}

@test "QC-01d the filtered reads, not the raw ones, go downstream" {
    local script
    script="$(task_script DIAMOND_READS ont_s:reads "${RUN}")"
    grep -q -- "-q ont_s.filtered.fastq.gz" "${script}"
}

# ------------------------------------------------------------------ QC-02

@test "QC-02a nanoq statistics of the raw and the filtered reads are published" {
    local stage
    for stage in raw filtered ; do
        [ -s "${RUN}/out/ont_s/qc/ont_s.${stage}.nanoq.txt" ] || {
            echo "missing ont_s.${stage}.nanoq.txt"; return 1
        }
    done
    grep -q "nanoq -i ont.fastq -s -vv" "$(task_script NANOQ_RAW ont_s:raw "${RUN}")"
    grep -q "nanoq -i ont_s.filtered.fastq.gz -s -vv" \
        "$(task_script NANOQ_FILTERED ont_s:filtered "${RUN}")"
}

@test "QC-02b no statistics for samples whose reads are not filtered" {
    [ ! -e "${RUN}/out/clr_s/qc/clr_s.raw.nanoq.txt" ]
    [ ! -e "${RUN}/out/ill_s/qc" ]
}

# ------------------------------------------------------------------ QC-03

@test "QC-03 invalid cut-offs are rejected at startup" {
    local args
    for args in "--min_read_quality abc" "--min_read_quality -1" \
                "--min_read_length 0" "--min_read_length 1.5" \
                "--min_read_length x" ; do
        # shellcheck disable=SC2086 # word splitting is the point
        nf_valid ${args}
        [ "${status}" -ne 0 ] || { echo "accepted: ${args}"; return 1; }
        [[ "${output}" == *"Parameter validation failed"* ]]
        no_process_ran
    done
    nf_valid -stub-run --skip_annotation --min_read_quality 12.5
    [ "${status}" -eq 0 ]
}

@test "QC-01e chopper runs single-threaded: its output order depends on threads (D03)" {
    # even when the task is given several CPUs
    printf "process { withName: 'CHOPPER_FILTER' { cpus = 4 } }\n" > "${BATS_TEST_TMPDIR}/cpus.config"
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/cpus.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q "chopper -q 10 -l 300 -t 1 -i " "$(task_script CHOPPER_FILTER ont_s "${BATS_TEST_TMPDIR}")"
}
