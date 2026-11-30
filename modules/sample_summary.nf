// One summary row per sample (RPT-01), from files already published: the
// mitogenome, the contig report, and, when they exist, the polishing
// table, the MITOS2 BED and the curation outputs.
def summary_option(flag, value) {
    value ? " ${flag} ${value}" : ''
}

def sample_summary_command(meta, mito, contigs, polish, annotation, homopolymers, rescue, paf, stats) {
    "sample_summary.py --sample ${meta.id} --mitogenome ${mito} --contigs ${contigs}" +
        summary_option('--polish-table', polish) +
        (annotation ? " --bed ${annotation}/result.bed" : '') +
        summary_option('--homopolymers', homopolymers) +
        summary_option('--trna-rescue', rescue) +
        summary_option('--select-paf', paf) +
        summary_option('--read-stats', stats) +
        " --out ${meta.id}.summary.tsv"
}

process SAMPLE_SUMMARY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/sample_summary.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { sample_summary_command(meta, mito, contigs, polish, annotation, homopolymers, rescue, paf, stats) }

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(mito), path(contigs), path(polish), path(annotation), path(homopolymers), path(rescue), path(paf), path(stats)

    output:
    tuple val(meta), path("${meta.id}.summary.tsv"), emit: summary
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'sample\\tlength\\n${meta.id}\\t4\\n' > ${meta.id}.summary.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
