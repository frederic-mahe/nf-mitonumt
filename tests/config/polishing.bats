#!/usr/bin/env bats
#
# NUMT-aware polishing, wiring (M1, draft):
#   POL-02 the per-read table is published in <sample>/polish/
#   POL-04 the selection maps the reads to the doubled draft
#   POL-05 the polisher gets only the selected reads (seqkit grep)
#   POL-06 --polish_min_aligned_fraction validated at startup
#   POL-01 the cut-offs reaching bin/select_polish_reads.py
#
# The selection rule itself is tested in tests/python/; DEM-05 (the rule
# on the demo reads, with a real minimap2) in demo_polish.bats.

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

# ------------------------------------------------------------------ POL-04

@test "POL-04b the selection maps the filtered reads to the doubled draft" {
    local doubled
    doubled="$(dirname "$(task_script DOUBLE_SEQUENCE ont_s "${RUN}")")/ont_s.x2.fasta"
    [ -s "${doubled}" ]
    # the stub draft (ACGT) written twice
    [ "$(sed -n 2p "${doubled}")" = "ACGTACGT" ]
    grep -q "minimap2 -x map-ont -c --secondary=no -t [0-9]* ont_s.x2.fasta ont_s.filtered.fastq.gz" \
        "$(task_script MINIMAP2_ALIGN ont_s:select "${RUN}")"
}

@test "POL-04c paired short reads are mapped as two files, not as a list" {
    local script
    script="$(task_script MINIMAP2_ALIGN ill_s:select "${RUN}")"
    grep -q "minimap2 -x sr -c --secondary=no -t [0-9]* ill_s.x2.fasta ill_R1.fastq ill_R2.fastq |" "${script}"
    run ! grep -q "\[" "${script}"
}

# ------------------------------------------------------------------ POL-01

@test "POL-01l the platform's identity cut-off and the aligned fraction reach the selection" {
    local script
    script="$(task_script SELECT_POLISH_READS ont_s "${RUN}")"
    grep -q -- "--min-identity 0.95" "${script}"
    grep -q -- "--min-aligned-fraction 0.8" "${script}"
    # CLR is not polished by default (POL-08): Illumina is the second case.
    script="$(task_script SELECT_POLISH_READS ill_s "${RUN}")"
    grep -q -- "--min-identity 0.98" "${script}"
}

@test "POL-01m --polish_min_aligned_fraction and --polish_min_identity reach it" {
    nf_valid -stub-run --skip_annotation --polish_min_aligned_fraction 0.7 \
        --polish_min_identity 0.9
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script SELECT_POLISH_READS ont_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--min-identity 0.9 " "${script}"
    grep -q -- "--min-aligned-fraction 0.7 " "${script}"
}

# ------------------------------------------------------------------ POL-05

@test "POL-05a Medaka gets only the selected reads" {
    grep -q "seqkit grep -j [0-9]* -f ont_s.polish_reads.ids in/ont_s.filtered.fastq.gz" \
        "$(task_script SEQKIT_POLISH ont_s:polish "${RUN}")"
    grep -q -- "-i ont_s.polish_1.fastq.gz" \
        "$(task_script MEDAKA_CONSENSUS ont_s "${RUN}")"
}

@test "POL-05b both Racon rounds get only the selected reads" {
    # Racon is no platform's default (POL-08): its own run, CLR + --polisher racon.
    nf_valid -stub-run --skip_annotation --input "${SHEETS}/pacbio_clr.csv" \
        --polisher racon
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local -r run="${BATS_TEST_TMPDIR}"
    grep -q "clr_s.polish_1.fastq.gz" "$(task_script MINIMAP2_RACON1 clr_s:racon1 "${run}")"
    grep -q "clr_s.polish_1.fastq.gz" "$(task_script MINIMAP2_RACON2 clr_s:racon2 "${run}")"
    grep -q "clr_s.polish_1.fastq.gz" "$(task_script RACON_POLISH1 clr_s:1 "${run}")"
}

@test "POL-05c paired short reads are extracted file by file with one list" {
    local script
    script="$(task_script SEQKIT_POLISH ill_s:polish "${RUN}")"
    grep -q "f ill_s.polish_reads.ids in/ill_R1.fastq | gzip -n > ill_s.polish_1.fastq.gz" "${script}"
    grep -q "f ill_s.polish_reads.ids in/ill_R2.fastq | gzip -n > ill_s.polish_2.fastq.gz" "${script}"
}

@test "POL-05d no selection when the polisher is none" {
    [ -z "$(task_script SELECT_POLISH_READS hifi_s "${RUN}")" ]
    [ -z "$(task_script SEQKIT_POLISH hifi_s:polish "${RUN}")" ]
}

# ------------------------------------------------------------------ POL-02

@test "POL-02g the per-read table is published in <sample>/polish/" {
    local sample
    # clr_s: no selection, hence no table, by default (POL-08).
    for sample in ont_s ill_s pair_s ; do
        [ -f "${RUN}/out/${sample}/polish/${sample}.polish_reads.tsv" ] || {
            echo "missing ${sample}.polish_reads.tsv"; return 1
        }
        head -n 1 "${RUN}/out/${sample}/polish/${sample}.polish_reads.tsv" \
            | grep -qx "read	length	aligned_bp	aligned_fraction	matches	identity	class"
    done
}

# ------------------------------------------------------------------ POL-06

@test "POL-07g paired short reads are selected by pair, long reads one by one" {
    grep -q -- "--paired" "$(task_script SELECT_POLISH_READS ill_s "${RUN}")"
    run ! grep -q -- "--paired" "$(task_script SELECT_POLISH_READS ont_s "${RUN}")"
    run ! grep -q -- "--paired" "$(task_script SELECT_POLISH_READS clr_s "${RUN}")"
}

@test "POL-06 an aligned fraction outside (0, 1] is rejected at startup" {
    local value
    for value in 0 1.5 abc -0.2 ; do
        nf_valid --polish_min_aligned_fraction "${value}"
        [ "${status}" -ne 0 ] || { echo "accepted: ${value}"; return 1; }
        [[ "${output}" == *"'polish_min_aligned_fraction' must be a number in (0, 1]"* ]]
        no_process_ran
    done
}
