// Read classes against the final mitogenome (NUM-02, D37): each read's
// longest alignment on the doubled mitogenome makes it mt, numt_like or
// other, at the platform's polish_min_identity.
def numt_classes_command(meta, fasta, paf) {
    "numt_classes.py --fasta ${fasta} --paf ${paf} --min-identity ${meta.polish_min_identity} --out ${meta.id}.read_classes.tsv"
}

process NUMT_CLASSES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/numt_classes.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { numt_classes_command(meta, fasta, paf) }

    publishDir { "${params.outdir}/${meta.id}/numt" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(paf)

    output:
    tuple val(meta), path("${meta.id}.read_classes.tsv"), emit: classes
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'read\\tread_length\\tquery_span\\tidentity\\tblock_length\\ttarget_start\\ttarget_end\\tclass\\n' > ${meta.id}.read_classes.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
