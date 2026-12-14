#!/usr/bin/env bats
#
# Gene boundaries and the final annotation (D39), wiring:
#   CUR-07 gene boundaries: the bait proteins aligned to the final
#          mitogenome (miniprot -T <code>, sorted), bin/gene_ends.py on the
#          latest corrected BED; curation.gene_ends, only when annotating
#   CUR-08 short tRNAs: MITOS2's tRNA covariance models over the final
#          mitogenome (cmsearch -g, sorted), bin/trna_realign.py on the
#          tRNA-rescue BED when that runs, else MITOS2's;
#          curation.trna_realign, only when annotating
#   CUR-09 final annotation: <sample>.mitogenome.bed from the last BED of
#          the chain, whenever annotation is on
#
# The decisions themselves are tested in tests/python/test_trna_realign.py,
# test_gene_ends.py and test_final_annotation.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
}

curation_config() {
    printf '%s\n' "params.platforms.ont.curation = [${1}]" > "${BATS_TEST_TMPDIR}/c.config"
}

# ------------------------------------------------------------------ CUR-08

@test "CUR-08j with curation.trna_realign, cmsearch runs MITOS2's tRNA models on the mitogenome" {
    curation_config "trna_realign: true"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script INFERNAL_CMSEARCH ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no INFERNAL_CMSEARCH"; return 1; }
    grep -q "cat mitos_refdata/ncRNA/trn\*.cm > trna.cm && cmsearch -g --max --cpu [0-9]* -o /dev/null --tblout /dev/stdout trna.cm ont_s.mitogenome.fa | grep -v '^#' | LC_ALL=C sort > ont_s.trna_cm.tbl" "${script}" \
        || { cat "${script}"; return 1; }
}

@test "CUR-08k the short tRNAs are checked on MITOS2's BED, or on the tRNA-rescue BED when that runs" {
    curation_config "trna_realign: true"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script TRNA_REALIGN ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no TRNA_REALIGN"; return 1; }
    grep -q "trna_realign.py --bed result.bed --trnascan ont_s.trnascan.txt --cmsearch ont_s.trna_cm.tbl --out-bed ont_s.trna_realign.bed --report ont_s.trna_realign.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.trna_realign.bed" ]
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.trna_realign.tsv" ]
    curation_config "trna_realign: true, trna_rescue: true"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q "trna_realign.py --bed ont_s.curated.bed " \
        "$(task_script TRNA_REALIGN ont_s "${BATS_TEST_TMPDIR}")"
}

@test "CUR-08l the rRNA ends read the short-tRNA BED when that runs" {
    curation_config "trna_realign: true, rrna_ends: true"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q "rrna_ends.py --bed ont_s.trna_realign.bed " \
        "$(task_script RRNA_ENDS ont_s "${BATS_TEST_TMPDIR}")"
}

@test "CUR-08m no short-tRNA check without annotation, nor by default" {
    curation_config "trna_realign: true"
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"INFERNAL_CMSEARCH"* ]]
    [[ "${output}" != *"TRNA_REALIGN"* ]]
    nf_valid -stub-run --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"INFERNAL_CMSEARCH"* ]]
    [[ "${output}" != *"TRNA_REALIGN"* ]]
}
