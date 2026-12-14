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
#          the chain, with the control region, whenever annotation is on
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

# ------------------------------------------------------------------ CUR-07

@test "CUR-07l with curation.gene_ends, miniprot aligns the bait proteins with the sample's genetic code" {
    printf '%s\n' "params.platforms.ont.curation = [gene_ends: true]" \
        "params.platforms.illumina.curation = [gene_ends: true]" > "${BATS_TEST_TMPDIR}/c.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config" --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script MINIPROT_ALIGN ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no MINIPROT_ALIGN"; return 1; }
    grep -q "miniprot -T 5 --gff -t [0-9]* ont_s.mitogenome.fa hymenoptera_mito_proteins.faa.gz | LC_ALL=C sort > ont_s.miniprot.gff" "${script}" \
        || { cat "${script}"; return 1; }
    # ill_s carries genetic_code 2 in the samplesheet
    grep -q "miniprot -T 2 --gff " "$(task_script MINIPROT_ALIGN ill_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--code 2 " "$(task_script GENE_ENDS ill_s "${BATS_TEST_TMPDIR}")"
}

@test "CUR-07m the gene ends are set on MITOS2's BED, published in curation/" {
    curation_config "gene_ends: true"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script GENE_ENDS ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no GENE_ENDS"; return 1; }
    grep -q "gene_ends.py --fasta ont_s.mitogenome.fa --bed result.bed --miniprot ont_s.miniprot.gff --baits hymenoptera_mito_proteins.faa.gz --code 5 --out-bed ont_s.gene_ends.bed --report ont_s.gene_ends.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.gene_ends.bed" ]
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/curation/ont_s.gene_ends.tsv" ]
}

@test "CUR-07n the gene ends read the last corrected BED: rRNA ends, else short tRNAs" {
    curation_config "gene_ends: true, trna_realign: true"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--bed ont_s.trna_realign.bed " "$(task_script GENE_ENDS ont_s "${BATS_TEST_TMPDIR}")"
    curation_config "gene_ends: true, trna_realign: true, trna_rescue: true, rrna_ends: true"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--bed ont_s.rrna_ends.bed " "$(task_script GENE_ENDS ont_s "${BATS_TEST_TMPDIR}")"
}

@test "CUR-07o no gene ends without annotation, nor by default" {
    curation_config "gene_ends: true"
    nf_valid -stub-run --skip_annotation -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"MINIPROT_ALIGN"* ]]
    [[ "${output}" != *"GENE_ENDS"* ]]
    nf_valid -stub-run --input "${SHEETS}/all_platforms.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"MINIPROT_ALIGN"* ]]
    [[ "${output}" != *"GENE_ENDS"* ]]
}

# ------------------------------------------------------------------ CUR-09

@test "CUR-09e an annotated run publishes <sample>.mitogenome.bed from MITOS2's BED by default" {
    nf_valid -stub-run
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script FINAL_ANNOTATION ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no FINAL_ANNOTATION"; return 1; }
    grep -q "final_annotation.py --fasta ont_s.mitogenome.fa --bed result.bed --out-bed ont_s.mitogenome.bed" "${script}" \
        || { cat "${script}"; return 1; }
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.bed" ]
    [ -f "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.fa" ]
}

@test "CUR-09f the final BED is the last of the chain: gene ends, rRNA ends, short tRNAs, tRNA rescue" {
    local -a cases=(
        "trna_rescue: true|ont_s.curated.bed"
        "trna_rescue: true, trna_realign: true|ont_s.trna_realign.bed"
        "trna_realign: true, rrna_ends: true|ont_s.rrna_ends.bed"
        "rrna_ends: true, gene_ends: true|ont_s.gene_ends.bed"
    )
    local c
    for c in "${cases[@]}" ; do
        curation_config "${c%%|*}"
        nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
        [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
        grep -q "final_annotation.py --fasta ont_s.mitogenome.fa --bed ${c##*|} " \
            "$(task_script FINAL_ANNOTATION ont_s "${BATS_TEST_TMPDIR}")" \
            || { echo "${c}"; return 1; }
    done
}

@test "CUR-09g no final BED without annotation" {
    nf_valid -stub-run --skip_annotation
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [[ "${output}" != *"FINAL_ANNOTATION"* ]]
    [ ! -e "${BATS_TEST_TMPDIR}/out/ont_s/ont_s.mitogenome.bed" ]
}
