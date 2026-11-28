#!/usr/bin/env bats
#
# Rotation and annotation, wiring (M1, draft):
#   FIN-01 DIAMOND on the polished mitogenome, rotated before publication
#   FIN-03 no cox1 hit: published unrotated, a warning names the sample,
#          the run does not fail
#   ANN-01 MITOS2: the sample's genetic code, --mitos_refdata as reference
#          set; published in annotation/mitos2/
#   ANN-02 tRNAscan-SE -O; published in annotation/trnascan/; not with
#          --skip_annotation
#
# The rotation itself is tested in tests/python/test_rotate_mitogenome.py.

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

# ------------------------------------------------------------------ FIN-01

@test "FIN-01h the polished mitogenome is searched on the baits and rotated" {
    local sample
    for sample in ont_s clr_s hifi_s ill_s pair_s ; do
        grep -q "diamond blastx -d baits.dmnd -q .* --long-reads .* > ${sample}.mito.diamond.tsv" \
            "$(task_script DIAMOND_MITO "${sample}:mito" "${RUN}")" || {
            echo "${sample}: no DIAMOND_MITO"; return 1
        }
        grep -q "rotate_mitogenome.py --fasta input/.* --hits ${sample}.mito.diamond.tsv --name ${sample}" \
            "$(task_script ROTATE_MITOGENOME "${sample}" "${RUN}")"
    done
}

@test "FIN-01i the published mitogenome is the rotation's output" {
    run head -n 1 "${RUN}/out/ont_s/ont_s.mitogenome.fa"
    [[ "${output}" == ">ont_s rotated="* ]]
}

# ------------------------------------------------------------------ FIN-03

@test "FIN-03b with no cox1 hit the run succeeds and warns, naming the sample" {
    # Under -stub-run DIAMOND finds nothing.
    grep -q "ont_s: no cox1 hit on the bait proteins, mitogenome left unrotated" "${RUN}/log"
    run head -n 1 "${RUN}/out/ont_s/ont_s.mitogenome.fa"
    [[ "${output}" == ">ont_s rotated=no length=4 source="* ]]
}

# ------------------------------------------------------------------ ANN-01

@test "ANN-01a MITOS2 runs with the sample's genetic code and the reference set" {
    local script
    script="$(task_script MITOS2_ANNOTATE ont_s "${RUN}")"
    grep -q "runmitos -i ont_s.mitogenome.fa -c 5 -o mitos_out -R . -r mitos_refdata" "${script}"
    # ill_s carries genetic_code 2 in the samplesheet
    grep -q -- "-c 2 " "$(task_script MITOS2_ANNOTATE ill_s "${RUN}")"
}

@test "ANN-01b MITOS2 output is published in annotation/mitos2/" {
    [ -d "${RUN}/out/ont_s/annotation/mitos2" ]
    [ ! -e "${RUN}/out/ont_s/annotation/annotation" ]
}

# ------------------------------------------------------------------ ANN-02

@test "ANN-02a tRNAscan-SE runs in organellar mode on the final mitogenome" {
    grep -q "tRNAscan-SE -O -q --thread [0-9]* -o ont_s.trnascan.txt -f ont_s.trnascan.ss ont_s.mitogenome.fa" \
        "$(task_script TRNASCAN_SE ont_s "${RUN}")"
    [ -f "${RUN}/out/ont_s/annotation/trnascan/ont_s.trnascan.txt" ]
    [ -f "${RUN}/out/ont_s/annotation/trnascan/ont_s.trnascan.ss" ]
}

@test "ANN-02b --skip_annotation skips tRNAscan-SE as well as MITOS2" {
    nf_valid -stub-run --skip_annotation
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ -z "$(task_scripts TRNASCAN_SE "${BATS_TEST_TMPDIR}")" ]
    [ -z "$(task_scripts MITOS2_ANNOTATE "${BATS_TEST_TMPDIR}")" ]
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/annotation" ]
}
