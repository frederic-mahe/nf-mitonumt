#!/usr/bin/env bats
#
# NUM-01 the `numt` map of a platform entry (landscape, sites, coi; each
#        true or false), its `suitable.numt` list, and --nuclear_reference
#        for numt.sites; off for every platform by default (D37).
# NUM-02 read classes: the filtered long reads mapped to the doubled final
#        mitogenome with the cs tag, classed by bin/numt_classes.py.
# NUM-03 the NUMT landscape, on the final annotation's BED.
# NUM-04 the mito copy in the congener genome masked; its NUMTs by BLAST
#        dc-megablast (one database per run).
# NUM-05 .. NUM-08 flanks, junction sites and molecule controls, nuclear
#        depth: wiring and published files.
#
# The scripts are tested in tests/python/test_numt_*.py,
# test_mito_copy_mask.py and test_nuclear_depth.py.

bats_require_minimum_version 1.5.0

setup() {
    load "${BATS_TEST_DIRNAME}/../lib/guards.bash"
    load "${BATS_TEST_DIRNAME}/../lib/pipeline.bash"
    require_tools nextflow
    REFERENCE="${FIXTURES}/reference/nuclear.fasta"
}

config() {
    printf '%s\n' "$@" > "${BATS_TEST_TMPDIR}/n.config"
}

@test "NUM-01a off for every platform by default; suitable.numt as shipped" {
    local props
    props="$(nf_props)"
    run ! grep -E '^params\.platforms\.[a-z_]+\.numt\.' <<< "${props}"
    local p
    for p in ont pacbio_clr pacbio_hifi ; do
        grep -qxF "params.platforms.${p}.suitable.numt=[landscape, sites, coi]" <<< "${props}" \
            || { echo "${p}"; grep "platforms.${p}.suitable" <<< "${props}"; return 1; }
    done
    grep -qxF "params.platforms.illumina.suitable.numt=[landscape]" <<< "${props}" \
        || { grep 'platforms.illumina.suitable' <<< "${props}"; return 1; }
}

@test "NUM-01b a numt map with an unknown name or a non-boolean fails at startup" {
    config "params.platforms.ont.numt = [landscape: 'yes', depth: true]"
    nf_valid -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'ont' in conf/platforms.config: numt names depth"* ]] \
        || { echo "${output}"; return 1; }
    [[ "${output}" == *"numt.landscape must be true or false"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "NUM-01c a numt module the platform's suitable.numt lacks fails at startup" {
    config "params.platforms.illumina.numt = [sites: true]"
    nf_valid -c "${BATS_TEST_TMPDIR}/n.config" --input "${SHEETS}/illumina.csv" \
        --nuclear_reference "${REFERENCE}"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"platform 'illumina' in conf/platforms.config: numt.sites does not suit it (suitable.numt: landscape)"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
}

@test "NUM-01d numt.sites without --nuclear_reference, or with a missing file, fails at startup" {
    config "params.platforms.ont.numt = [sites: true]"
    nf_valid -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"numt.sites (platform ont) needs --nuclear_reference"* ]] \
        || { echo "${output}"; return 1; }
    no_process_ran
    nf_valid -c "${BATS_TEST_TMPDIR}/n.config" --nuclear_reference "${BATS_TEST_TMPDIR}/none.fa"
    [ "${status}" -ne 0 ]
    [[ "${output}" == *"'nuclear_reference' (${BATS_TEST_TMPDIR}/none.fa) does not exist"* ]] \
        || { echo "${output}"; return 1; }
}

@test "NUM-01e a platform absent from the samplesheet does not need the reference" {
    config "params.platforms.pacbio_clr.numt = [sites: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ -z "$(task_script NUMT_CLASSES ont_s "${BATS_TEST_TMPDIR}")" ]
}

@test "NUM-02a numt.landscape: reads mapped with the cs tag to the doubled mitogenome, classed, published" {
    config "params.platforms.ont.numt = [landscape: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script MINIMAP2_NUMT ont_s "${run}")"
    [ -f "${script}" ] || { echo "no MINIMAP2_NUMT"; return 1; }
    grep -q "minimap2 -x map-ont -c --cs --secondary=no -t [0-9]* ont_s.x2.fasta ont_s.filtered" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script NUMT_CLASSES ont_s "${run}")"
    grep -q "numt_classes.py --fasta ont_s.mitogenome.fa --paf ont_s.cs.paf --min-identity 0.95 --out ont_s.read_classes.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -s "${run}/out/ont_s/numt/ont_s.read_classes.tsv" ]
}

@test "NUM-02b the platform's polish_min_identity is the class cut" {
    config "params.platforms.pacbio_clr.numt = [landscape: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config" --input "${SHEETS}/pacbio_clr.csv"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script NUMT_CLASSES clr_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--min-identity 0.85 " "${script}" || { cat "${script}"; return 1; }
}

@test "NUM-03a the landscape reads the final annotation, also when the rRNA ends run" {
    config "params.platforms.ont.numt = [landscape: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script NUMT_LANDSCAPE ont_s "${BATS_TEST_TMPDIR}")"
    grep -q "numt_landscape.py --fasta ont_s.mitogenome.fa --paf ont_s.cs.paf --classes ont_s.read_classes.tsv --min-identity 0.95 --bed ont_s.mitogenome.bed --out ont_s.numt_landscape.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    [ -s "${BATS_TEST_TMPDIR}/out/ont_s/numt/ont_s.numt_landscape.tsv" ]
    rm -rf "${BATS_TEST_TMPDIR}/out" "${BATS_TEST_TMPDIR}/work"
    config "params.platforms.ont.numt = [landscape: true]" \
           "params.platforms.ont.curation = [rrna_ends: true, trna_rescue: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    script="$(task_script NUMT_LANDSCAPE ont_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--bed ont_s.mitogenome.bed " "${script}" || { cat "${script}"; return 1; }
}

@test "NUM-03b with --skip_annotation the landscape has no BED" {
    config "params.platforms.ont.numt = [landscape: true]"
    valid_args
    nf_run --input "${SHEETS}/ont.csv" --outdir "${BATS_TEST_TMPDIR}/out" \
        --skip_annotation -stub-run -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script NUMT_LANDSCAPE ont_s "${BATS_TEST_TMPDIR}")"
    [ -f "${script}" ] || { echo "no NUMT_LANDSCAPE"; return 1; }
    run ! grep -q -- "--bed" "${script}"
}

@test "NUM-04..08 numt.sites: the reference steps, flanks, sites and depth, published" {
    config "params.platforms.ont.numt = [sites: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config" --nuclear_reference "${REFERENCE}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local run="${BATS_TEST_TMPDIR}"
    local script
    script="$(task_script MINIMAP2_MITOCOPY ont_s:mitocopy "${run}")"
    [ -f "${script}" ] || { echo "no MINIMAP2_MITOCOPY"; return 1; }
    grep -q "minimap2 -x map-ont -c --secondary=no -t [0-9]* nuclear.fasta ont_s.mitogenome.fa " "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_scripts BLAST_MAKEDB "${run}")"
    grep -q "makeblastdb -in nuclear.fasta -dbtype nucl -out nuclear_db/nuclear" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script BLASTN_DB ont_s "${run}")"
    grep -q "blastn -task dc-megablast -evalue 1e-5 -query ont_s.mitogenome.fa -db nuclear_db/nuclear -outfmt 6 -num_threads [0-9]* | LC_ALL=C sort" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script MITO_COPY_MASK ont_s "${run}")"
    grep -q "mito_copy_mask.py --fasta ont_s.mitogenome.fa --paf ont_s.mitocopy.paf --blast ont_s.reference_blast.tsv --out-mask ont_s.reference_mito_copy.tsv --out-numts ont_s.reference_numts.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script NUMT_FLANKS ont_s "${run}")"
    grep -q "numt_flanks.py --fasta ont_s.mitogenome.fa --paf ont_s.cs.paf --min-identity 0.95 --reads ont_s.filtered" "${script}" \
        || { cat "${script}"; return 1; }
    grep -q -- "--out-tsv ont_s.flanks.tsv --out-fasta ont_s.flanks.fa" "${script}" || { cat "${script}"; return 1; }
    script="$(task_script BLASTN_SUBJECT ont_s "${run}")"
    grep -q "blastn -task dc-megablast -evalue 1e-5 -query ont_s.flanks.fa -subject ont_s.mitogenome.fa -outfmt 6 | LC_ALL=C sort" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script MINIMAP2_FLANKS ont_s:flanks "${run}")"
    grep -q "minimap2 -x map-ont -c --secondary=no -t [0-9]* nuclear.fasta ont_s.flanks.fa " "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script NUMT_SITES ont_s "${run}")"
    grep -q "numt_sites.py --fasta ont_s.mitogenome.fa --flanks ont_s.flanks.tsv --paf ont_s.flanks.paf --mask ont_s.reference_mito_copy.tsv --mitolike ont_s.flanks_mito.tsv --reference-numts ont_s.reference_numts.tsv --out-sites ont_s.numt_sites.tsv --out-reads ont_s.numt_site_reads.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script MINIMAP2_NUCLEAR ont_s:nuclear "${run}")"
    grep -q "minimap2 -x map-ont -c --secondary=no -t [0-9]* nuclear.fasta ont_s.filtered" "${script}" \
        || { cat "${script}"; return 1; }
    script="$(task_script NUCLEAR_DEPTH ont_s "${run}")"
    grep -q "nuclear_depth.py --reference nuclear.fasta --paf ont_s.nuclear.paf --classes ont_s.read_classes.tsv --mask ont_s.reference_mito_copy.tsv --out ont_s.nuclear_depth.tsv" "${script}" \
        || { cat "${script}"; return 1; }
    local f
    for f in read_classes reference_mito_copy reference_numts flanks numt_sites numt_site_reads nuclear_depth ; do
        [ -s "${run}/out/ont_s/numt/ont_s.${f}.tsv" ] || { echo "missing ${f}"; return 1; }
    done
    # sites alone: no landscape
    [ -z "$(task_script NUMT_LANDSCAPE ont_s "${run}")" ]
}

@test "NUM-04b one BLAST database per run, whatever the number of samples" {
    config "params.platforms.ont.numt = [sites: true]" \
           "params.platforms.pacbio_hifi.numt = [sites: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config" --input "${SHEETS}/long_reads.csv" \
        --nuclear_reference "${REFERENCE}"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    [ "$(task_scripts BLAST_MAKEDB "${BATS_TEST_TMPDIR}" | wc -l)" -eq 1 ]
    [ "$(task_scripts BLASTN_DB "${BATS_TEST_TMPDIR}" | wc -l)" -eq 2 ]
}

@test "NUM-03h the landscape reads the final annotation, <sample>.mitogenome.bed (CUR-09)" {
    config "params.platforms.ont.numt = [landscape: true]" \
           "params.platforms.ont.curation = [rrna_ends: true, gene_ends: true]"
    nf_valid -stub-run -c "${BATS_TEST_TMPDIR}/n.config"
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    local script
    script="$(task_script NUMT_LANDSCAPE ont_s "${BATS_TEST_TMPDIR}")"
    grep -q -- "--bed ont_s.mitogenome.bed " "${script}" || { cat "${script}"; return 1; }
}
