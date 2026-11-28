# Shared helpers for the bats suites that start the pipeline.
#
#   load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
#
# Every run starts from ${BATS_TEST_TMPDIR}, with its own work directory and
# output directory there, so nothing lands in the checkout or in
# tests/fixtures/ (the hermeticity check in run_all.sh enforces that).

REPO_ROOT="$(cd "${BATS_TEST_DIRNAME}/../.." && pwd)"
FIXTURES="${REPO_ROOT}/tests/fixtures"
SHEETS="${FIXTURES}/samplesheets"

# No "is there a newer Nextflow?" request on every run: it slows the suite
# down and fails outright on a machine without network access.
export NXF_DISABLE_CHECK_LATEST=true

# The smallest valid invocation: one ONT sample, an output directory and
# the MITOS2 stand-in. Tests append to it, or build their own list when
# they need to leave one of these out.
valid_args() {
    VALID_ARGS=(
        --input "${SHEETS}/ont.csv"
        --outdir "${BATS_TEST_TMPDIR}/out"
        --mitos_refdata "${FIXTURES}/mitos_refdata"
    )
}

# nextflow run main.nf <args>, from the test's scratch directory.
# Sets bats' ${status} and ${output} (stdout and stderr together).
nf_run() {
    cd "${BATS_TEST_TMPDIR}" || return 1
    run nextflow run "${REPO_ROOT}/main.nf" \
        -ansi-log false \
        -work-dir "${BATS_TEST_TMPDIR}/work" \
        "$@"
}

# A valid run plus extra arguments.
nf_valid() {
    valid_args
    nf_run "${VALID_ARGS[@]}" "$@"
}

# True when no process was launched. With -ansi-log false, Nextflow prints
# one line per task: "[xx/xxxxxx] Submitted process > NAME" up to 25.10,
# "[PROCESS xx/xxxxxx] NAME" from 26.04 on.
# ${output} is set by bats' `run`, which shellcheck cannot see.
# shellcheck disable=SC2154
no_process_ran() {
    [[ "${output}" != *"Submitted process"* ]] \
        && [[ "${output}" != *"Cached process"* ]] \
        && [[ "${output}" != *"[PROCESS "* ]]
}

# True when at least one process was launched (either log format).
some_process_ran() {
    ! no_process_ran
}

# nextflow config -flat from the repository root, for config-resolution
# tests. Extra arguments (-profile x, a -c file) are passed through.
nf_flat() {
    (cd "${REPO_ROOT}" && nextflow config -flat "$@" 2> /dev/null)
}

# nextflow config -properties: one "a.b.c=value" line per leaf, nested maps
# included, in the same format on 25.10 and 26.x (-flat prints a nested map
# whole, on one line, up to 25.10).
nf_props() {
    (cd "${REPO_ROOT}" && nextflow config -properties "$@" 2> /dev/null)
}
