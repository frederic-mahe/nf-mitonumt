#!/usr/bin/env bats
#
# Acceptance tests on real data (never in CI). Each test runs the whole
# pipeline on one dataset and compares the mitogenome with its reference
# (tests/acceptance/compare.py, minimap2 against the doubled reference).
# A test skips unless its data are given.
#
# Common settings:
#   NFM_ACC_ENGINE     apptainer, docker, singularity or conda
#   NFM_MITOS_REFDATA  MITOS2 reference directory
#   NFM_ACC_CONFIG     optional extra `-c` file (e.g. prebuilt environments)
#   NFM_ACC_WORK       where runs go (default: a bats temporary directory;
#                      the work directories are deleted after each test)
# Per dataset:
#   F192 (private, ONT):          NFM_F192_READS, NFM_F192_V3
#   ERR8136047 (D. kohli, Illumina): NFM_KOHLI_R1, NFM_KOHLI_R2,
#                                 NFM_KOHLI_GUIDE, optional
#                                 NFM_GETORGANELLE_DB
#   SRR31046669 (D. orientalis, CLR): NFM_ORIENTALIS_CLR, NFM_ORIENTALIS_COPY,
#                                 optional NFM_ORIENTALIS_SR1/_SR2 (the
#                                 BGISEQ pairs SRR31149479: short-read
#                                 polishing, POL-09)
#
# Pass criteria (proposed, night of 2026-11-29, DECISIONS.md D25 for F192):
#   F192        no mismatch, at most 2 indel events and 40 indel bases from
#               v3 (the two hand-curated sites, D25)
#   kohli       gap-compressed identity >= 0.995 over >= 15,000 bp of the
#               guide
#   orientalis  gap-compressed identity >= 0.975 over >= 14,000 bp of the
#               GenBank copy (which comes from the same CLR data and lacks
#               the control region; D24, D26)
#   genes       (developer, 2026-11-30) the 13 protein-coding genes found
#               and none split by MITOS2 (summary columns pcgs, pcgs_split):
#               required for kohli, and for orientalis with short reads
#               (CLR alone leaves nad1 split); reported only for F192 until
#               homopolymer curation can edit (nad5, D25)
# No F192 file, sequence or result is written inside the repository.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    [ -n "${NFM_ACC_ENGINE:-}" ] && [ -n "${NFM_MITOS_REFDATA:-}" ] \
        || skip "set NFM_ACC_ENGINE and NFM_MITOS_REFDATA"
    require_tools nextflow minimap2
    BASE="${NFM_ACC_WORK:-${BATS_TEST_TMPDIR}}"
}

# Run the pipeline on samplesheet $2 into ${BASE}/$1; extra args follow.
acc_run() {
    local -r name="${1}"
    local -r sheet="${2}"
    shift 2
    local -r dir="${BASE}/${name}"
    local -a extra=()
    if [ -n "${NFM_ACC_CONFIG:-}" ] ; then
        extra=(-c "${NFM_ACC_CONFIG}")
    fi
    mkdir -p "${dir}"
    (cd "${dir}" && nextflow run "${REPO_ROOT}/main.nf" -ansi-log false \
        -profile "${NFM_ACC_ENGINE}" --input "${sheet}" --outdir "${dir}/out" \
        -work-dir "${dir}/work" --mitos_refdata "${NFM_MITOS_REFDATA}" \
        "${extra[@]}" "$@" > "${dir}/log" 2>&1)
    local -r status=$?
    rm -rf "${dir}/work"
    return "${status}"
}

# compare.py's key=value lines for mitogenome $1 against reference $2.
compare() {
    local -r query="${1}"
    local -r reference="${2}"
    local -r x2="${BATS_TEST_TMPDIR}/ref_x2.fa"
    awk '/^>/ { next } { s = s $0 } END { print ">ref_x2"; print s s }' "${reference}" > "${x2}"
    minimap2 -c --cs -x asm20 "${x2}" "${query}" 2> /dev/null \
        | python3 "${BATS_TEST_DIRNAME}/compare.py"
}

# "pcgs pcgs_split" from the summary row of sample $2 under ${BASE}/$1.
genes() {
    awk -F'\t' 'NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
                { print $c["pcgs"], ($c["pcgs_split"] == "" ? "-" : $c["pcgs_split"]) }' \
        "${BASE}/${1}/out/${2}/${2}.summary.tsv"
}

# The value of key $1 in compare.py output $2.
value() {
    sed -n "s/^${1}=//p" <<< "${2}"
}

@test "ACC-F192 the ONT run reaches v3 apart from the two curated sites" {
    [ -n "${NFM_F192_READS:-}" ] && [ -n "${NFM_F192_V3:-}" ] \
        || skip "set NFM_F192_READS and NFM_F192_V3"
    local -r sheet="${BATS_TEST_TMPDIR}/f192.csv"
    printf '%s\n' "sample,biosample,platform,reads_1,reads_2,genetic_code" \
        "F192,F192,ont,${NFM_F192_READS},,5" > "${sheet}"
    acc_run f192 "${sheet}" || { tail -n 30 "${BASE}/f192/log"; return 1; }
    local result
    result="$(compare "${BASE}/f192/out/F192/F192.mitogenome.fa" "${NFM_F192_V3}")"
    echo "# F192 vs v3: $(tr '\n' ' ' <<< "${result}")" >&3
    echo "# F192 genes (reported, not required): $(genes f192 F192)" >&3
    [ "$(value mismatches "${result}")" -eq 0 ]
    [ "$(value indel_events "${result}")" -le 2 ]
    [ "$(value indel_bases "${result}")" -le 40 ]
}

@test "ACC-KOHLI the Illumina run matches the kohli guide" {
    [ -n "${NFM_KOHLI_R1:-}" ] && [ -n "${NFM_KOHLI_R2:-}" ] && [ -n "${NFM_KOHLI_GUIDE:-}" ] \
        || skip "set NFM_KOHLI_R1, NFM_KOHLI_R2 and NFM_KOHLI_GUIDE"
    local -r sheet="${BATS_TEST_TMPDIR}/kohli.csv"
    printf '%s\n' "sample,biosample,platform,reads_1,reads_2,genetic_code" \
        "kohli,DKO,illumina,${NFM_KOHLI_R1},${NFM_KOHLI_R2},5" > "${sheet}"
    local -a db=()
    if [ -n "${NFM_GETORGANELLE_DB:-}" ] ; then
        db=(--getorganelle_db "${NFM_GETORGANELLE_DB}")
    fi
    acc_run kohli "${sheet}" "${db[@]}" || { tail -n 30 "${BASE}/kohli/log"; return 1; }
    local result
    result="$(compare "${BASE}/kohli/out/kohli/kohli.mitogenome.fa" "${NFM_KOHLI_GUIDE}")"
    echo "# kohli vs guide: $(tr '\n' ' ' <<< "${result}")" >&3
    awk -v x="$(value gc_identity "${result}")" 'BEGIN { exit !(x >= 0.995) }'
    [ "$(value aligned "${result}")" -ge 15000 ]
    [ "$(genes kohli kohli)" = "13 -" ] || { echo "genes: $(genes kohli kohli)"; return 1; }
}

@test "ACC-ORIENTALIS the PacBio CLR run matches the GenBank copy" {
    [ -n "${NFM_ORIENTALIS_CLR:-}" ] && [ -n "${NFM_ORIENTALIS_COPY:-}" ] \
        || skip "set NFM_ORIENTALIS_CLR and NFM_ORIENTALIS_COPY"
    local -r sheet="${BATS_TEST_TMPDIR}/orientalis.csv"
    printf '%s\n' "sample,biosample,platform,reads_1,reads_2,genetic_code" \
        "orientalis,KIZ239,pacbio_clr,${NFM_ORIENTALIS_CLR},,5" > "${sheet}"
    if [ -n "${NFM_ORIENTALIS_SR1:-}" ] && [ -n "${NFM_ORIENTALIS_SR2:-}" ] ; then
        echo "orientalis,KIZ239,illumina,${NFM_ORIENTALIS_SR1},${NFM_ORIENTALIS_SR2},5" >> "${sheet}"
    fi
    acc_run orientalis "${sheet}" || { tail -n 30 "${BASE}/orientalis/log"; return 1; }
    local result
    result="$(compare "${BASE}/orientalis/out/orientalis/orientalis.mitogenome.fa" "${NFM_ORIENTALIS_COPY}")"
    echo "# orientalis vs GenBank copy: $(tr '\n' ' ' <<< "${result}")" >&3
    awk -v x="$(value gc_identity "${result}")" 'BEGIN { exit !(x >= 0.975) }'
    [ "$(value aligned "${result}")" -ge 14000 ]
    echo "# orientalis genes: $(genes orientalis orientalis)" >&3
    if [ -n "${NFM_ORIENTALIS_SR1:-}" ] ; then
        [ "$(genes orientalis orientalis)" = "13 -" ] || { echo "genes: $(genes orientalis orientalis)"; return 1; }
    fi
}
