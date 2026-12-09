// Haploid nuclear depth d on the congener genome (NUM-08, D37): median
// depth of 100 kb windows of the reads with no mito alignment.
def nuclear_depth_command(meta, reference, paf, classes, mask) {
    "nuclear_depth.py --reference ${reference} --paf ${paf} --classes ${classes} --mask ${mask} --out ${meta.id}.nuclear_depth.tsv"
}

process NUCLEAR_DEPTH {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/nuclear_depth.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { nuclear_depth_command(meta, reference, paf, classes, mask) }

    publishDir { "${params.outdir}/${meta.id}/numt" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(paf), path(classes), path(mask)
    path reference

    output:
    tuple val(meta), path("${meta.id}.nuclear_depth.tsv"), emit: depth
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'windows\\twindow_size\\tcontigs\\tmedian\\tq1\\tq3\\n' > ${meta.id}.nuclear_depth.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
