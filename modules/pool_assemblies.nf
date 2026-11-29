// Pool a sample's whole-set assemblies into one FASTA, contigs renamed
// ASSEMBLER:NAME (ASM-06), for platforms whose consensus is 'select': the
// mito-contig selection (ASM-02) then picks among all of them.
//
// Standard-library Python (bin/pool_assemblies.py) and no external tool:
// exempt from the stub requirement (STB-01).

process POOL_ASSEMBLIES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/pool_assemblies.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), val(names), path(assemblies, stageAs: 'assemblies/*')

    output:
    tuple val(meta), path("${meta.id}.pool.fasta"), emit: draft
    path 'versions.tsv', emit: versions

    script:
    def files = [assemblies].flatten()
    def pairs = [names, files].transpose().collect { n, f -> "${n}=${f}" }.sort()
    """
    pool_assemblies.py ${pairs.join(' ')} > ${meta.id}.pool.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """
}
