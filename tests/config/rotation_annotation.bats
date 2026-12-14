#!/usr/bin/env bats
#
# Rotation and annotation, wiring (M1, draft):
#   FIN-01 DIAMOND on the polished mitogenome, rotated before publication
#   FIN-03 no cox1 hit: published unrotated, a warning names the sample,
#          the run does not fail
#   FIN-04 with annotation, MITOS2 on the rotated sequence moves the start
#          onto its cox1 start (refine_rotation.py); the final sequence is
#          annotated again, and only that annotation is published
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

# ------------------------------------------------------------------ FIN-04

@test "FIN-04a MITOS2 locates cox1 on the rotated sequence, then the start is refined" {
    local sample
    for sample in ont_s ill_s pair_s ; do
        grep -q "runmitos -i ${sample}.rotated.fasta -c [0-9]* -o mitos_out" \
            "$(task_script MITOS2_LOCATE "${sample}" "${RUN}")" || {
            echo "${sample}: no MITOS2_LOCATE"; return 1
        }
        grep -q "refine_rotation.py --fasta input/${sample}.rotated.fasta --bed annotation/result.bed --max-shift 300 --code [0-9]* > ${sample}.refined.fasta" \
            "$(task_script REFINE_ROTATION "${sample}" "${RUN}")"
        grep -q "${sample}.refined.fasta" \
            "$(task_script FINALIZE_MITOGENOME "${sample}" "${RUN}")"
    done
}

@test "FIN-04b only the annotation of the final sequence is published" {
    grep -q "runmitos -i ont_s.mitogenome.fa " \
        "${RUN}/out/ont_s/annotation/mitos2/stub_command.txt"
    [ "$(find "${RUN}/out/ont_s" -name stub_command.txt | wc -l)" -eq 1 ]
}

@test "FIN-04c the largest shift is a parameter, validated at startup" {
    nf_valid -stub-run --rotation_max_shift 30
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--max-shift 30 " \
        "$(task_script REFINE_ROTATION ont_s "${BATS_TEST_TMPDIR}")"
    local value
    for value in -1 abc 1.5 ; do
        nf_valid --rotation_max_shift "${value}"
        [ "${status}" -ne 0 ] || { echo "accepted: ${value}"; return 1; }
        [[ "${output}" == *"'rotation_max_shift' must be an integer"* ]]
        no_process_ran
    done
}

@test "FIN-04d --skip_annotation publishes the DIAMOND rotation" {
    nf_valid -stub-run --skip_annotation
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ -z "$(task_scripts MITOS2_LOCATE "${BATS_TEST_TMPDIR}")" ]
    [ -z "$(task_scripts REFINE_ROTATION "${BATS_TEST_TMPDIR}")" ]
    grep -q "ont_s.rotated.fasta" \
        "$(task_script FINALIZE_MITOGENOME ont_s "${BATS_TEST_TMPDIR}")"
}

@test "FIN-04e the start is refined with the sample's genetic code" {
    grep -q -- "--max-shift 300 --code 5 > ont_s.refined.fasta" \
        "$(task_script REFINE_ROTATION ont_s "${RUN}")"
    # ill_s carries genetic_code 2 in the samplesheet
    grep -q -- "--max-shift 300 --code 2 > ill_s.refined.fasta" \
        "$(task_script REFINE_ROTATION ill_s "${RUN}")"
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
