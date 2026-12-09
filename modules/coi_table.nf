// Marker groups, copies per diploid genome and primer bias (COI-05,
// COI-06, D38); the copies need the nuclear depth (NUM-08).
def coi_table_command(meta, fasta, region, paf, classes, assignments, clusters, extract, depth) {
    def depth_arg = depth ? " --depth ${depth}" : ''
    "coi_table.py --fasta ${fasta} --region ${region} --paf ${paf} --classes ${classes} --assignments ${assignments} --clusters ${clusters} --extract ${extract}${depth_arg} --out ${meta.id}.coi_groups.tsv"
}

process COI_TABLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/coi_table.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { coi_table_command(meta, fasta, region, paf, classes, assignments, clusters, extract, depth) }

    publishDir { "${params.outdir}/${meta.id}/coi" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(region), path(paf), path(classes), path(assignments), path(clusters), path(extract), path(depth)

    output:
    tuple val(meta), path("${meta.id}.coi_groups.tsv"), emit: groups
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'group\\tkind\\treads\\tmedian_identity\\tcopies_per_diploid\\tforward_median_mismatches\\tforward_3prime_share\\treverse_median_mismatches\\treverse_3prime_share\\tmito_depth\\tf\\td\\tmtdna_copies_per_diploid\\n' > ${meta.id}.coi_groups.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
