// Assignment of the marker amplicons (COI-04, D38): the sample's mito
// haplotype, a reference, or clustering.
def coi_assign_command(meta, hits, reads) {
    "coi_assign.py --hits ${hits} --reads ${reads} --sample ${meta.id} --mito-identity ${params.coi_mito_identity} --min-identity ${params.coi_min_identity} --out ${meta.id}.coi_assign.tsv --out-unassigned ${meta.id}.coi_unassigned.fa"
}

process COI_ASSIGN {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/coi_assign.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { coi_assign_command(meta, hits, reads) }

    publishDir { "${params.outdir}/${meta.id}/coi" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.coi_assign.tsv') ? name : null }

    input:
    tuple val(meta), path(hits), path(reads)

    output:
    tuple val(meta), path("${meta.id}.coi_assign.tsv"), emit: assignments
    tuple val(meta), path("${meta.id}.coi_unassigned.fa"), emit: unassigned
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'read\\tgroup\\tkind\\tidentity\\n' > ${meta.id}.coi_assign.tsv
    printf '>r2\\nACGT\\n' > ${meta.id}.coi_unassigned.fa
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
