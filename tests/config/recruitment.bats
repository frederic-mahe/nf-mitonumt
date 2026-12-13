#!/usr/bin/env bats
#
# Recruitment of candidate mito reads and the assembly input (M1, draft):
#   RCR-01 DIAMOND blastx --long-reads on the bait proteins, sorted
#   RCR-02 minimap2 on --bait_nucleotides, only when given, sorted
#   RCR-04 the assemblers get the candidate reads; polishing gets all the
#          filtered reads; platforms with preprocess.recruit false pass all
#          their reads
#   RCR-05 --bait_proteins / --bait_nucleotides must exist
#   ASM-01 the M0 ASSEMBLE subworkflow runs on the candidates
#
# RCR-03 (the union) and the shipped bait set (RCR-05) are tested in
# tests/python/.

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

ran() {
    awk -F'\t' -v want="${1}" 'NR > 1 { n = $3; sub(/ \(.*$/, "", n); k = split(n, p, ":"); if (p[k] == want) c++ } END { print c + 0 }' \
        "${2}/out/pipeline_info/execution_trace.txt"
}

# ------------------------------------------------------------------ RCR-01

@test "RCR-01a the bait proteins are indexed once, the shipped set by default" {
    [ "$(ran DIAMOND_MAKEDB "${RUN}")" -eq 1 ]
    grep -q "diamond makedb --in hymenoptera_mito_proteins.faa.gz -d baits" \
        "$(task_scripts DIAMOND_MAKEDB "${RUN}")"
}

@test "RCR-01b reads are searched with blastx --long-reads and the table is sorted" {
    local script
    script="$(task_script DIAMOND_READS ont_s:reads "${RUN}")"
    grep -q "diamond blastx -d baits.dmnd -q ont_s.filtered.fastq.gz --long-reads " "${script}"
    grep -q "outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore | LC_ALL=C sort > ont_s.reads.diamond.tsv" "${script}"
}

@test "RCR-01c --bait_proteins replaces the shipped set" {
    cp "${REPO_ROOT}/assets/baits/hymenoptera_mito_proteins.faa.gz" \
        "${BATS_TEST_TMPDIR}/my_baits.faa.gz"
    nf_valid -stub-run --skip_annotation --bait_proteins "${BATS_TEST_TMPDIR}/my_baits.faa.gz"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q "diamond makedb --in my_baits.faa.gz " \
        "$(task_scripts DIAMOND_MAKEDB "${BATS_TEST_TMPDIR}")"
}

# ------------------------------------------------------------------ RCR-02

@test "RCR-02a without --bait_nucleotides there is no nucleotide bait" {
    [ "$(ran MINIMAP2_BAITS "${RUN}")" -eq 0 ]
    grep -q -- "--bait protein=" "$(task_script MERGE_READ_IDS ont_s "${RUN}")"
    run ! grep -q -- "--bait nucleotide=" "$(task_script MERGE_READ_IDS ont_s "${RUN}")"
}

@test "RCR-02b --bait_nucleotides adds a sorted minimap2 bait, merged with the protein bait" {
    nf_valid -stub-run --skip_annotation \
        --bait_nucleotides "${FIXTURES}/reads/toy_mito.fasta"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script MINIMAP2_BAITS ont_s:baits "${BATS_TEST_TMPDIR}")"
    grep -q "minimap2 -x map-ont -c --secondary=no -t [0-9]* toy_mito.fasta ont_s.filtered.fastq.gz | LC_ALL=C sort " "${script}"
    script="$(task_script MERGE_READ_IDS ont_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--bait protein=hits/ont_s.reads.diamond.tsv" "${script}"
    grep -q -- "--bait nucleotide=hits/ont_s.baits.paf" "${script}"
}

# ------------------------------------------------------------------ RCR-04 / ASM-01

@test "RCR-04a ASM-01 the assembly starts from the candidate reads" {
    grep -q "seqkit grep -j [0-9]* -f ont_s.candidates.ids in/ont_s.filtered.fastq.gz" \
        "$(task_script SEQKIT_CANDIDATES ont_s:candidates "${RUN}")"
    grep -q -- "--reads ont_s.candidates_1.fastq.gz" \
        "$(task_script AUTOCYCLER_SUBSAMPLE ont_s "${RUN}")"
}

@test "RCR-04b polishing-read selection maps all the filtered reads" {
    grep -q "ont_s.x2.fasta ont_s.filtered.fastq.gz" \
        "$(task_script MINIMAP2_ALIGN ont_s:select "${RUN}")"
}

@test "RCR-04c a platform without recruitment assembles all its reads" {
    # Illumina: preprocess.recruit is false (D14)
    [ -z "$(task_script DIAMOND_READS ill_s:reads "${RUN}")" ]
    grep -q "ill_R1.fastq" "$(task_script GETORGANELLE_ASSEMBLE ill_s:all "${RUN}")"
}

@test "RCR-04d recruitment runs for every long-read platform" {
    local sample
    for sample in ont_s clr_s hifi_s pair_s ; do
        [ -n "$(task_script DIAMOND_READS "${sample}:reads" "${RUN}")" ] || {
            echo "${sample}: no DIAMOND_READS"; return 1
        }
        [ -s "${RUN}/out/${sample}/qc/${sample}.recruitment.tsv" ]
    done
}

# ------------------------------------------------------------------ RCR-05

@test "RCR-05a missing bait files are rejected at startup" {
    nf_valid --bait_proteins "${BATS_TEST_TMPDIR}/nope.faa"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'bait_proteins' (${BATS_TEST_TMPDIR}/nope.faa) does not exist."* ]]
    no_process_ran
    nf_valid --bait_nucleotides "${BATS_TEST_TMPDIR}/nope.fa"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'bait_nucleotides' (${BATS_TEST_TMPDIR}/nope.fa) does not exist."* ]]
    no_process_ran
}

@test "RCR-05b a platform entry without preprocess fails startup validation" {
    cat > "${BATS_TEST_TMPDIR}/broken.config" <<'EOF'
params.platforms.nanopore_r9 = [mapping_preset: 'map-ont', polish_min_identity: 0.9, assemblers: ['flye'], consensus: 'autocycler', polisher: 'medaka', read_type_args: [flye: '--nano-raw'], suitable: [assemblers: ['flye'], polishers: ['medaka'], mapping_presets: ['map-ont']], preprocess: [filter: 'trim']]
EOF
    nf_valid -c "${BATS_TEST_TMPDIR}/broken.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'nanopore_r9' in conf/platforms.config: preprocess.filter must be chopper, length or none (got: 'trim')."* ]] \
        || { echo "${output}"; return 1; }
    [[ "${output}" == *"preprocess.recruit must be true or false"* ]]
}
