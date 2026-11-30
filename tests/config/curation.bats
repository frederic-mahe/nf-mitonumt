#!/usr/bin/env bats
#
# Curation modules (M3), wiring:
#   CUR-01 homopolymer table: the polishing reads mapped to the final
#          mitogenome (minimap2 --cs), bin/homopolymer_table.py, published
#          in <sample>/curation/; on for a platform whose entry has
#          curation.homopolymers true (on for ONT by default, D27);
#          --homopolymer_min_run
#   CUR-02 tRNA rescue: tRNAscan-SE hits MITOS2 lacks, added to a curated
#          BED with the overlapping genes trimmed; curation.trna_rescue,
#          only when annotating
#   CUR-03 rRNA ends: MITOS2's rRNA pieces merged, ends set at tRNA
#          boundaries; curation.rrna_ends; reads the tRNA-rescue BED when
#          that runs too, else MITOS2's; with --rrna_hmms, nhmmer on the
#          final mitogenome sets the free ends (CUR-04 profiles)
#
# The table itself is tested in tests/python/test_homopolymer_table.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    cat > "${BATS_TEST_TMPDIR}/on.config" <<'EOF'
params.platforms.ont.curation = [homopolymers: true]
EOF
}

@test "CUR-01i ONT with curation.homopolymers: the table is built and published" {
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/on.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local map
    map="$(task_script MINIMAP2_CS ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${map}" ] || { echo "no MINIMAP2_CS"; return 1; }
    grep -q "minimap2 -x map-ont -c --cs --secondary=no -t [0-9]* ont_s.mitogenome.fa ont_s.polish_1.fastq.gz |" "${map}" \
        || { cat "${map}"; return 1; }
    local table
    table="$(task_script HOMOPOLYMER_TABLE ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${table}" ]
    grep -q "homopolymer_table.py --fasta ont_s.mitogenome.fa --paf ont_s.cs.paf --min-run 6 --bed annotation/result.bed --out ont_s.homopolymers.tsv" "${table}" \
        || { cat "${table}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.homopolymers.tsv" ]
}

@test "CUR-01j by default only ONT samples build the table; the other modules stay off" {
    nf_valid -stub-run --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    # ont_s and pair_s (ONT + Illumina) are ONT; the others are not.
    [ -n "$(task_script HOMOPOLYMER_TABLE ont_s "${BATS_TEST_TMPDIR}")" ]
    [ -n "$(task_script HOMOPOLYMER_TABLE pair_s "${BATS_TEST_TMPDIR}")" ]
    local sample
    for sample in clr_s hifi_s ill_s ; do
        [ -z "$(task_script HOMOPOLYMER_TABLE "${sample}" "${BATS_TEST_TMPDIR}")" ] \
            || { echo "table for ${sample}"; return 1; }
    done
    [[ "${output}" != *"TRNA_RESCUE"* ]]
    [[ "${output}" != *"RRNA_ENDS"* ]]
}

@test "CUR-01k without annotation the table has no gene column source" {
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/on.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local table
    table="$(task_script HOMOPOLYMER_TABLE ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${table}" ]
    run ! grep -q -- "--bed" "${table}"
}

@test "CUR-01l --homopolymer_min_run reaches the table; a bad value is rejected" {
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/on.config" \
        --homopolymer_min_run 8
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--min-run 8 " "$(task_script HOMOPOLYMER_TABLE ont_s "${BATS_TEST_TMPDIR}")"
    nf_valid -stub-run --homopolymer_min_run 1
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"homopolymer_min_run"* ]]
    no_process_ran
}

@test "CUR-01m a malformed curation map fails at startup" {
    cat > "${BATS_TEST_TMPDIR}/bad.config" <<'EOF'
params.platforms.ont.curation = [homopolymers: 'yes', other: true]
EOF
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/bad.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"curation"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}

@test "CUR-02i with curation.trna_rescue, the curated BED is built from MITOS2 and tRNAscan-SE" {
    printf '%s\n' "params.platforms.ont.curation = [trna_rescue: true]" > "${BATS_TEST_TMPDIR}/trna.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/trna.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script TRNA_RESCUE ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no TRNA_RESCUE"; return 1; }
    grep -q "trna_rescue.py --fasta ont_s.mitogenome.fa --bed annotation/result.bed --trnascan ont_s.trnascan.txt --out-bed ont_s.curated.bed --report ont_s.trna_rescue.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.curated.bed" ]
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.trna_rescue.tsv" ]
}

@test "CUR-02j no tRNA rescue without annotation, nor by default" {
    printf '%s\n' "params.platforms.ont.curation = [trna_rescue: true]" > "${BATS_TEST_TMPDIR}/trna.config"
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/trna.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"TRNA_RESCUE"* ]]
    nf_valid -stub-run
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"TRNA_RESCUE"* ]]
}

@test "CUR-03i rRNA ends read MITOS2's BED, or the tRNA-rescue BED when that runs" {
    printf '%s\n' "params.platforms.ont.curation = [rrna_ends: true]" > "${BATS_TEST_TMPDIR}/r.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/r.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script RRNA_ENDS ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no RRNA_ENDS"; return 1; }
    grep -q "rrna_ends.py --bed result.bed --out-bed ont_s.rrna_ends.bed --report ont_s.rrna_ends.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.rrna_ends.bed" ]
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.rrna_ends.tsv" ]
    printf '%s\n' "params.platforms.ont.curation = [rrna_ends: true, trna_rescue: true]" > "${BATS_TEST_TMPDIR}/r.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/r.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    script="$(task_script RRNA_ENDS ont_s "${BATS_TEST_TMPDIR}")"
    grep -q "rrna_ends.py --bed ont_s.curated.bed " "${script}" || { cat "${script}"; return 1; }
}

@test "CUR-03j no rRNA ends without annotation" {
    printf '%s\n' "params.platforms.ont.curation = [rrna_ends: true]" > "${BATS_TEST_TMPDIR}/r.config"
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/r.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"RRNA_ENDS"* ]]
}

@test "CUR-03k --rrna_hmms runs nhmmer on the mitogenome and passes its table to the rRNA ends" {
    printf '%s\n' "params.platforms.ont.curation = [rrna_ends: true]" > "${BATS_TEST_TMPDIR}/r.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/r.config" \
        --rrna_hmms "${REPO_ROOT}/assets/rrna/formicidae_rrna.hmm"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script NHMMER_RRNA ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no NHMMER_RRNA"; return 1; }
    grep -q "nhmmer --dna --cpu 1 --noali --tblout ont_s.rrna.tbl formicidae_rrna.hmm ont_s.mitogenome.fa" "${script}" \
        || { cat "${script}"; return 1; }
    grep -q -- "--report ont_s.rrna_ends.tsv --nhmmer ont_s.rrna.tbl" \
        "$(task_script RRNA_ENDS ont_s "${BATS_TEST_TMPDIR}")"
}

@test "CUR-03l no nhmmer without rrna_ends, and a missing --rrna_hmms fails at startup" {
    nf_valid -stub-run --rrna_hmms "${REPO_ROOT}/assets/rrna/formicidae_rrna.hmm"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"NHMMER_RRNA"* ]]
    nf_valid -stub-run --rrna_hmms "${BATS_TEST_TMPDIR}/none.hmm"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'rrna_hmms'"*"does not exist"* ]] || { echo "${output}"; return 1; }
    no_process_ran
}
