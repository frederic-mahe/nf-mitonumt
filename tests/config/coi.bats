#!/usr/bin/env bats
#
# COI-01 parameters: --coi_primers (two primers; Leray shipped as the
#        default), --coi_references, --coi_mito_identity,
#        --coi_min_identity, --coi_cluster_identity (D38).
# COI-02 .. COI-06 wiring, with numt.coi for the sample's platform: the
#        primer region on the final mitogenome, the spanning reads' amplicons
#        (from the NUM-02 alignments), vsearch assignment and clustering,
#        the group table (copies per diploid genome when NUM-08 ran).
#
# The scripts are tested in tests/python/test_coi_*.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    printf '%s\n' "params.platforms.ont.numt = [coi: true]" > "${BATS_TEST_TMPDIR}/c.config"
}

@test "COI-01a the shipped primers are Leray's mlCOIintF and jgHCO2198, the default" {
    local primers="${REPO_ROOT}/assets/coi/leray_primers.fa"
    [ "$(grep -c '^>' "${primers}")" -eq 2 ]
    grep -qx '>mlCOIintF' "${primers}"
    grep -qx 'GGWACWGGWTGAACWGTWTAYCCYCC' "${primers}"
    grep -qx '>jgHCO2198' "${primers}"
    grep -qx 'TANACYTCNGGRTGNCCRAARAAYCA' "${primers}"
    run nf_flat
    [ "${status}" -eq 0 ]
    grep -q "^params.coi_primers = .*assets/coi/leray_primers.fa'$" <<< "${output}" \
        || { grep coi_ <<< "${output}"; return 1; }
    grep -qx "params.coi_mito_identity = 0.95" <<< "${output}"
    grep -qx "params.coi_min_identity = 0.93" <<< "${output}"
    grep -qx "params.coi_cluster_identity = 0.95" <<< "${output}"
}

@test "COI-01b a primer file without two sequences fails at startup" {
    printf '>one\nACGTACGTACGT\n' > "${BATS_TEST_TMPDIR}/p.fa"
    nf_valid -c "${BATS_TEST_TMPDIR}/c.config" --coi_primers "${BATS_TEST_TMPDIR}/p.fa"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'coi_primers' (${BATS_TEST_TMPDIR}/p.fa) must hold two primers, forward then reverse (got 1)"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "COI-01c identities out of (0, 1] and a missing reference file fail at startup, together" {
    nf_valid -c "${BATS_TEST_TMPDIR}/c.config" --coi_mito_identity 95 \
        --coi_min_identity 0 --coi_cluster_identity x \
        --coi_references "${BATS_TEST_TMPDIR}/none.fa"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'coi_mito_identity' must be a number in (0, 1] (got: '95')"* ]] \
        || { echo "${output}"; return 1; }
    [[ "${output}" == *"'coi_min_identity' must be a number in (0, 1] (got: '0')"* ]] \
        || { echo "${output}"; return 1; }
    [[ "${output}" == *"'coi_cluster_identity' must be a number in (0, 1] (got: 'x')"* ]] \
        || { echo "${output}"; return 1; }
    [[ "${output}" == *"'coi_references' (${BATS_TEST_TMPDIR}/none.fa) does not exist"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "COI-02..06 numt.coi: region, amplicons, vsearch, groups; published in <sample>/coi/" {
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script COI_REGION ont_s "${run}")"
    [ -f "${script}" ] || { echo "no COI_REGION"; return 1; }
    grep -q "coi_region.py --fasta ont_s.mitogenome.fa --primers leray_primers.fa --sample ont_s --out-tsv ont_s.coi_region.tsv --out-fasta ont_s.coi_amplicon.fa" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script COI_EXTRACT ont_s "${run}")"
    grep -q "coi_extract.py --fasta ont_s.mitogenome.fa --region ont_s.coi_region.tsv --primers leray_primers.fa --paf ont_s.cs.paf --reads ont_s.filtered" "${script}" \
        || { cat "${script}"; return 1; }
    grep -q -- "--out-tsv ont_s.coi_reads.tsv --out-fasta ont_s.coi_reads.fa" "${script}" || { cat "${script}"; return 1; }
    script="$(task_script VSEARCH_GLOBAL ont_s "${run}")"
    grep -q "cat ont_s.coi_amplicon.fa > ont_s.coi_db.fa" "${script}" || { cat "${script}"; return 1; }
    grep -q "vsearch --usearch_global ont_s.coi_reads.fa --db ont_s.coi_db.fa --id 0.93 --maxaccepts 0 --maxrejects 0 --qmask none --dbmask none --userfields query+target+id --userout ont_s.coi_hits.raw --threads [0-9]*" "${script}" \
        || { cat "${script}"; return 1; }
    grep -q "LC_ALL=C sort ont_s.coi_hits.raw > ont_s.coi_hits.tsv" "${script}" || { cat "${script}"; return 1; }
    script="$(task_script COI_ASSIGN ont_s "${run}")"
    grep -q "coi_assign.py --hits ont_s.coi_hits.tsv --reads ont_s.coi_reads.fa --sample ont_s --mito-identity 0.95 --min-identity 0.93 --out ont_s.coi_assign.tsv --out-unassigned ont_s.coi_unassigned.fa" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script VSEARCH_CLUSTER ont_s "${run}")"
    grep -q "vsearch --cluster_size ont_s.coi_unassigned.fa --id 0.95 --qmask none --threads 1 --uc ont_s.coi_clusters.uc" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script COI_TABLE ont_s "${run}")"
    grep -q "coi_table.py --fasta ont_s.mitogenome.fa --region ont_s.coi_region.tsv --paf ont_s.cs.paf --classes ont_s.read_classes.tsv --assignments ont_s.coi_assign.tsv --clusters ont_s.coi_clusters.uc --extract ont_s.coi_reads.tsv --out ont_s.coi_groups.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    run ! grep -q -- "--depth" "${script}"
    local f
    for f in coi_region.tsv coi_amplicon.fa coi_reads.tsv coi_reads.fa coi_assign.tsv coi_clusters.uc coi_groups.tsv ; do
        [ -s "${run}/out/ont_s/coi/ont_s.${f}" ] || { echo "missing ${f}"; return 1; }
    done
    # the read classes are built for COI too
    [ -s "${run}/out/ont_s/numt/ont_s.read_classes.tsv" ]
}

@test "COI-04b --coi_references and the identities reach vsearch and the assignment" {
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config" \
        --coi_references "${FIXTURES}/reference/coi_refs.fasta" \
        --coi_mito_identity 0.97 --coi_min_identity 0.9 --coi_cluster_identity 0.96
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script VSEARCH_GLOBAL ont_s "${run}")"
    grep -q "cat ont_s.coi_amplicon.fa coi_refs.fasta > ont_s.coi_db.fa" "${script}" || { cat "${script}"; return 1; }
    grep -q -- "--id 0.9 " "${script}" || { cat "${script}"; return 1; }
    script="$(task_script COI_ASSIGN ont_s "${run}")"
    grep -q -- "--mito-identity 0.97 --min-identity 0.9 " "${script}" || { cat "${script}"; return 1; }
    script="$(task_script VSEARCH_CLUSTER ont_s "${run}")"
    grep -q -- "--id 0.96 " "${script}" || { cat "${script}"; return 1; }
}

@test "COI-05b with numt.sites the group table reads the nuclear depth" {
    printf '%s\n' "params.platforms.ont.numt = [coi: true, sites: true]" > "${BATS_TEST_TMPDIR}/c.config"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/c.config" \
        --nuclear_reference "${FIXTURES}/reference/nuclear.fasta"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script COI_TABLE ont_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--extract ont_s.coi_reads.tsv --depth ont_s.nuclear_depth.tsv --out ont_s.coi_groups.tsv" "${script}" \
        || { cat "${script}"; return 1; }
}
