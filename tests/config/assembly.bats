#!/usr/bin/env bats
#
# Mito contig selection, wiring (M1, draft):
#   ASM-02 the draft is searched on the baits and the mitogenome contig is
#          kept before polishing; the per-contig report is published
#   ASM-03 the thresholds are parameters, validated at startup
#   ASM-05 Canu corrects every read (corOutCoverage=999)
#   ASM-06 consensus 'select' (PacBio CLR): each assembler once on all
#          candidates, contigs pooled, the mito-contig selection picks one;
#          Flye marks its circular contigs circular=true
#
# The selection rule is tested in tests/python/test_select_mito_contig.py.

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

# ------------------------------------------------------------------ ASM-02

@test "ASM-02j every sample's draft is searched on the baits, then one contig is kept" {
    local sample
    for sample in ont_s clr_s hifi_s ill_s pair_s ; do
        grep -q "diamond blastx -d baits.dmnd -q [^ ]*.fasta --long-reads .* > ${sample}.draft.diamond.tsv" \
            "$(task_script DIAMOND_DRAFT "${sample}:draft" "${RUN}")" || {
            echo "${sample}: no DIAMOND_DRAFT"; return 1
        }
        grep -q "select_mito_contig.py --fasta input/[^ ]*.fasta --hits ${sample}.draft.diamond.tsv" \
            "$(task_script SELECT_MITO_CONTIG "${sample}" "${RUN}")"
        [ -f "${RUN}/out/${sample}/assembly/${sample}.contigs.tsv" ]
    done
}

@test "ASM-02k polishing starts from the kept contig" {
    grep -q "ont_s.mito_draft.fasta" "$(task_script DOUBLE_SEQUENCE ont_s "${RUN}")"
    grep -q -- "-d ont_s.mito_draft.fasta" "$(task_script MEDAKA_CONSENSUS ont_s "${RUN}")"
}

# ------------------------------------------------------------------ ASM-03

@test "ASM-03a the thresholds default to 14-25 kb and 10 PCGs" {
    grep -q -- "--min-length 14000 --max-length 25000 --min-pcgs 10 " \
        "$(task_script SELECT_MITO_CONTIG ont_s "${RUN}")"
}

@test "ASM-03b the thresholds are parameters" {
    nf_valid -stub-run --skip_annotation --mito_min_length 12000 \
        --mito_max_length 20000 --mito_min_pcgs 8
    [ "${status}" -eq 0 ] || { echo "${output}"; return 1; }
    grep -q -- "--min-length 12000 --max-length 20000 --min-pcgs 8 " \
        "$(task_script SELECT_MITO_CONTIG ont_s "${BATS_TEST_TMPDIR}")"
}

@test "ASM-03c invalid thresholds are rejected at startup" {
    local args
    for args in "--mito_min_length 0" "--mito_max_length abc" \
                "--mito_min_length 30000" "--mito_min_pcgs 14" \
                "--mito_min_pcgs -1" ; do
        # shellcheck disable=SC2086 # word splitting is the point
        nf_valid ${args}
        [ "${status}" -ne 0 ] || { echo "accepted: ${args}"; return 1; }
        [[ "${output}" == *"Parameter validation failed"* ]]
        no_process_ran
    done
}

# ------------------------------------------------------------------ ASM-05

@test "ASM-05a Canu corrects every read, not only the longest 40x" {
    local script
    script="$(task_scripts CANU_ASSEMBLE "${RUN}" | head -n 1)"
    [ -f "${script}" ]
    grep -q "canu -p clr_s -d canu_out genomeSize=18k corOutCoverage=999 maxThreads=[0-9]* useGrid=false -pacbio " "${script}"
}

# ------------------------------------------------------------------ ASM-06

@test "ASM-06a CLR: each assembler runs once on all candidates, no Autocycler" {
    local a
    for a in FLYE RAVEN CANU ; do
        [ "$(task_scripts "${a}_ASSEMBLE" "${RUN}" | while read -r f ; do grep -l "clr_s" "${f}" ; done | wc -l)" -eq 1 ] || {
            echo "${a}: not exactly one clr_s task"; return 1
        }
    done
    [ -f "$(task_script FLYE_ASSEMBLE clr_s:all "${RUN}")" ]
    [ -z "$(task_script AUTOCYCLER_CONSENSUS clr_s "${RUN}")" ]
}

@test "ASM-06b CLR: the assemblies are pooled, then the selection picks a contig" {
    local script
    script="$(task_script POOL_ASSEMBLIES clr_s "${RUN}")"
    grep -q "pool_assemblies.py canu=assemblies/clr_s.all.canu.fasta flye=assemblies/clr_s.all.flye.fasta raven=assemblies/clr_s.all.raven.fasta > clr_s.pool.fasta" "${script}"
    grep -q "clr_s.pool.fasta" "$(task_script DIAMOND_DRAFT clr_s:draft "${RUN}")"
    [ -f "${RUN}/out/clr_s/assembly/clr_s.contigs.tsv" ]
}

@test "ASM-06c Flye marks its circular contigs circular=true" {
    local fasta
    fasta="$(dirname "$(task_script FLYE_ASSEMBLE clr_s:all "${RUN}")")/clr_s.all.flye.fasta"
    run head -n 1 "${fasta}"
    [[ "${output}" == ">contig_1 circular=true" ]] || { echo "${output}"; return 1; }
}
