// NUMT landscape (NUM-03, D37): mt and NUMT depth folded onto the circle,
// per gene of the final annotation (the BED, when annotating) and the
// longest non-coding stretch.
def numt_landscape_command(meta, fasta, paf, classes, bed) {
    def bed_arg = bed ? " --bed ${bed}" : ''
    "numt_landscape.py --fasta ${fasta} --paf ${paf} --classes ${classes} --min-identity ${meta.polish_min_identity}${bed_arg} --out ${meta.id}.numt_landscape.tsv"
}

process NUMT_LANDSCAPE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/numt_landscape.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { numt_landscape_command(meta, fasta, paf, classes, bed) }

    publishDir { "${params.outdir}/${meta.id}/numt" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(paf), path(classes), path(bed)

    output:
    tuple val(meta), path("${meta.id}.numt_landscape.tsv"), emit: landscape
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'region\\tstart\\tend\\tmt_depth\\tnumt_depth\\tratio\\tmedian_numt_identity\\n' > ${meta.id}.numt_landscape.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
