#!/usr/bin/env bats
#
# Output layout:
#   OUT-01 everything lands under --outdir; nothing beside the input reads
#   OUT-02 <outdir>/<sample>/<sample>.mitogenome.fa
#   OUT-03 --publish_mode is honoured (validation is in params.bats)

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

# A scratch copy of the fixtures, so OUT-01 can watch the input tree.
scratch_inputs() {
    cp -r "${FIXTURES}/reads" "${FIXTURES}/samplesheets" "${BATS_TEST_TMPDIR}/"
}

listing() {
    (cd "${BATS_TEST_TMPDIR}" && find reads samplesheets | LC_ALL=C sort)
}

@test "OUT-01a nothing is written beside the input reads or the samplesheet" {
    scratch_inputs
    local before
    before="$(listing)"
    nf_run -stub-run --input "${BATS_TEST_TMPDIR}/samplesheets/all_platforms.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --mitos_refdata "${FIXTURES}/mitos_refdata"
    [ "${status}" -eq 0 ]
    [ "$(listing)" = "${before}" ]
}

@test "OUT-01b every published file is under --outdir" {
    scratch_inputs
    nf_run -stub-run --input "${BATS_TEST_TMPDIR}/samplesheets/all_platforms.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --mitos_refdata "${FIXTURES}/mitos_refdata"
    [ "${status}" -eq 0 ]
    # The launch directory holds only Nextflow's own files, the work
    # directory, the copied inputs and the output directory.
    run bash -c "cd '${BATS_TEST_TMPDIR}' && ls -A | LC_ALL=C sort | tr '\n' ' '"
    [ "${output}" = ".nextflow .nextflow.log out reads samplesheets work " ]
}

@test "OUT-02a each sample's mitogenome is <outdir>/<sample>/<sample>.mitogenome.fa" {
    nf_run -stub-run --input "${SHEETS}/all_platforms.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --mitos_refdata "${FIXTURES}/mitos_refdata"
    [ "${status}" -eq 0 ]
    local sample
    for sample in ont_s clr_s hifi_s ill_s pair_s ; do
        [ -s "${BATS_TEST_TMPDIR}/out/${sample}/${sample}.mitogenome.fa" ] || {
            echo "missing ${sample}/${sample}.mitogenome.fa"; return 1
        }
        [ -d "${BATS_TEST_TMPDIR}/out/${sample}/annotation" ]
    done
    # one directory per sample plus pipeline_info, nothing else
    run bash -c "ls '${BATS_TEST_TMPDIR}/out' | LC_ALL=C sort | tr '\n' ' '"
    [ "${output}" = "clr_s hifi_s ill_s ont_s pair_s pipeline_info " ]
}

@test "OUT-02b the published mitogenome is the last polishing step's output" {
    # pair_s (CLR + Illumina): the pypolca output, after two Racon rounds,
    # then rotated (FIN-01): the rotated record names its source.
    nf_run -stub-run --input "${SHEETS}/pair.csv" \
           --outdir "${BATS_TEST_TMPDIR}/out" --skip_annotation
    [ "${status}" -eq 0 ]
    run head -n 1 "${BATS_TEST_TMPDIR}/out/pair_s/pair_s.mitogenome.fa"
    [[ "${output}" == ">pair_s "*" source=pair_s.pypolca" ]]
}

@test "OUT-03c --publish_mode symlink publishes links, copy publishes files" {
    nf_valid -stub-run --publish_mode symlink
    [ "${status}" -eq 0 ]
    [ -L "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
    rm -rf "${BATS_TEST_TMPDIR}/out"
    nf_valid -stub-run
    [ "${status}" -eq 0 ]
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
    [ ! -L "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
}
