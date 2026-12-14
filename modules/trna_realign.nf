// Short tRNAs (CUR-08, D39): a tRNA under 60 bp takes the tRNAscan-SE call
// of the same name, else its own covariance model's hit (cmsearch); one
// still short is flagged. A report and a BED, not an edit of the
// mitogenome.
def trna_realign_command(meta, bed, trnas, table) {
    "trna_realign.py --bed ${bed} --trnascan ${trnas} --cmsearch ${table} --out-bed ${meta.id}.trna_realign.bed --report ${meta.id}.trna_realign.tsv"
}

process TRNA_REALIGN {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/trna_realign.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { trna_realign_command(meta, bed, trnas, table) }

    publishDir { "${params.outdir}/${meta.id}/curation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(bed), path(trnas), path(table)

    output:
    tuple val(meta), path("${meta.id}.trna_realign.bed"), emit: bed
    tuple val(meta), path("${meta.id}.trna_realign.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.trna_realign.bed
    printf 'feature\\tmitos2_start\\tmitos2_end\\tstrand\\tnew_start\\tnew_end\\tsource\\tevalue\\tflag\\n' > ${meta.id}.trna_realign.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
