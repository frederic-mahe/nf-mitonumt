// tRNA rescue (CUR-02, Magnan proposal §11.3 module 2): tRNAscan-SE hits
// that MITOS2 lacks are added to a curated BED, and a gene whose stop end
// runs into one is trimmed to an incomplete T / TA stop. A report, not an
// edit of the mitogenome.
def trna_rescue_command(meta, fasta, annotation, trnas) {
    "trna_rescue.py --fasta ${fasta} --bed ${annotation}/result.bed --trnascan ${trnas} --out-bed ${meta.id}.curated.bed --report ${meta.id}.trna_rescue.tsv"
}

process TRNA_RESCUE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/trna_rescue.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { trna_rescue_command(meta, fasta, annotation, trnas) }

    publishDir { "${params.outdir}/${meta.id}/curation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(annotation), path(trnas)

    output:
    tuple val(meta), path("${meta.id}.curated.bed"), emit: bed
    tuple val(meta), path("${meta.id}.trna_rescue.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.curated.bed
    printf 'action\\tfeature\\tstart\\tend\\tstrand\\tdetail\\n' > ${meta.id}.trna_rescue.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
