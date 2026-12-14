// Final annotation (CUR-09, D39): the sample's last corrected BED, without
// MITOS2's origin calls, with the control region (the longest stretch the
// annotation leaves empty), published as <sample>.mitogenome.bed next to
// <sample>.mitogenome.fa. Runs whenever annotation is on.
def final_annotation_command(meta, fasta, bed) {
    "final_annotation.py --fasta ${fasta} --bed ${bed} --out-bed ${meta.id}.mitogenome.bed"
}

process FINAL_ANNOTATION {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/final_annotation.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { final_annotation_command(meta, fasta, bed) }

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(bed)

    output:
    tuple val(meta), path("${meta.id}.mitogenome.bed"), emit: bed
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.mitogenome.bed
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
