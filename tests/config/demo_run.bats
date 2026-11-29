#!/usr/bin/env bats
#
# The demo, run for real (needs an engine and the MITOS2 reference data):
#   DEM-01 `-profile demo,<engine> --mitos_refdata <path>` runs from a
#          fresh clone with no other flag and publishes into demo_results/
#   RPR-05 two such runs give byte-identical mitogenome and annotation files
#   DEM-04 the demo completes in under 10 minutes on 4 CPUs / 8 GB RAM
#
# Skipped unless the developer sets:
#   NFM_DEMO_ENGINE    apptainer, docker, singularity or conda
#   NFM_MITOS_REFDATA  the MITOS2 reference directory (e.g. .../refseq89m)
# and optionally NFM_DEMO_CONFIG, one extra `-c` file (only for a machine
# that cannot build the environments itself, e.g. prebuilt conda
# environments; DEM-01 proper is without it).
#
# The clone is of the committed HEAD: uncommitted changes are not tested.
# Images and environments should be cached beforehand: DEM-04 times the
# third run, so the downloads are done by then.

bats_require_minimum_version 1.5.0

readonly LIMIT_SECONDS=600

# One demo run in directory $1, extra arguments passed through; leaves
# status, seconds and log there.
demo_run() {
    local -r dir="${1}"
    shift
    local -a extra=()
    if [ -n "${NFM_DEMO_CONFIG:-}" ] ; then
        extra=(-c "${NFM_DEMO_CONFIG}")
    fi
    mkdir -p "${dir}"
    local start
    start="$(date +%s)"
    (cd "${dir}" && nextflow run "${CLONE}/main.nf" -ansi-log false \
        -profile "demo,${NFM_DEMO_ENGINE}" \
        --mitos_refdata "${NFM_MITOS_REFDATA}" "${extra[@]}" "$@" \
        > log 2>&1
     echo "$?" > status) || true
    echo "$(( $(date +%s) - start ))" > "${dir}/seconds"
}

setup_file() {
    [ -n "${NFM_DEMO_ENGINE:-}" ] && [ -n "${NFM_MITOS_REFDATA:-}" ] || return 0
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    # One image / environment cache for the three runs (unless the
    # developer has one): run3, the timed one, then downloads nothing.
    local -r cache="${BATS_FILE_TMPDIR}/cache"
    export NXF_APPTAINER_CACHEDIR="${NXF_APPTAINER_CACHEDIR:-${cache}/apptainer}"
    export NXF_SINGULARITY_CACHEDIR="${NXF_SINGULARITY_CACHEDIR:-${cache}/singularity}"
    export NXF_CONDA_CACHEDIR="${NXF_CONDA_CACHEDIR:-${cache}/conda}"
    export CLONE="${BATS_FILE_TMPDIR}/clone"
    git clone --quiet "${REPO_ROOT}" "${CLONE}" 2> /dev/null
    demo_run "${BATS_FILE_TMPDIR}/run1"
    demo_run "${BATS_FILE_TMPDIR}/run2"
    demo_run "${BATS_FILE_TMPDIR}/run3" --max_cpus 4 --max_memory 8.GB
}

setup() {
    [ -n "${NFM_DEMO_ENGINE:-}" ] && [ -n "${NFM_MITOS_REFDATA:-}" ] \
        || skip "set NFM_DEMO_ENGINE and NFM_MITOS_REFDATA to run the real demo"
    RUN1="${BATS_FILE_TMPDIR}/run1"
    RUN2="${BATS_FILE_TMPDIR}/run2"
    RUN3="${BATS_FILE_TMPDIR}/run3"
}

# The files RPR-05 compares, relative to demo_results/.
compared_files() {
    printf '%s\n' \
        biroi_demo/biroi_demo.mitogenome.fa \
        biroi_demo/annotation/mitos2/result.bed \
        biroi_demo/annotation/mitos2/result.gff \
        biroi_demo/annotation/trnascan/biroi_demo.trnascan.txt \
        biroi_demo/annotation/trnascan/biroi_demo.trnascan.ss
}

@test "DEM-01a the demo runs from a fresh clone and publishes into demo_results/" {
    [ "$(cat "${RUN1}/status")" = "0" ] || { tail -n 40 "${RUN1}/log"; return 1; }
    local f
    while read -r f ; do
        [ -s "${RUN1}/demo_results/${f}" ] || { echo "missing ${f}"; return 1; }
    done < <(compared_files)
    [ -s "${RUN1}/demo_results/pipeline_info/execution_trace.txt" ]
}

@test "RPR-05a two demo runs give byte-identical mitogenome and annotation" {
    [ "$(cat "${RUN1}/status")" = "0" ] || { tail -n 40 "${RUN1}/log"; return 1; }
    [ "$(cat "${RUN2}/status")" = "0" ] || { tail -n 40 "${RUN2}/log"; return 1; }
    local f
    while read -r f ; do
        cmp "${RUN1}/demo_results/${f}" "${RUN2}/demo_results/${f}" \
            || { echo "differs: ${f}"; return 1; }
    done < <(compared_files)
}

@test "DEM-04a the demo completes in under 10 minutes on 4 CPUs / 8 GB" {
    [ "$(cat "${RUN3}/status")" = "0" ] || { tail -n 40 "${RUN3}/log"; return 1; }
    local seconds
    seconds="$(cat "${RUN3}/seconds")"
    echo "# demo on 4 CPUs / 8 GB: ${seconds} s" >&3
    [ "${seconds}" -lt "${LIMIT_SECONDS}" ]
}
