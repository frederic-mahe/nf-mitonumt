// Homopolymer table of the final mitogenome (CUR-01, Magnan proposal
// §11.3 module 1): per run of at least --homopolymer_min_run bases, the
// run lengths the polishing reads support, flagged where they disagree
// with the consensus. A report, not an edit. The gene names come from the
// MITOS2 BED when annotation runs.
def homopolymer_table_command(meta, fasta, paf, annotation) {
    def bed = annotation ? " --bed ${annotation}/result.bed" : ''
    "homopolymer_table.py --fasta ${fasta} --paf ${paf} --min-run ${params.homopolymer_min_run}${bed} --out ${meta.id}.${meta.hp_label ?: 'homopolymers'}.tsv"
}

process HOMOPOLYMER_TABLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/homopolymer_table.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { homopolymer_table_command(meta, fasta, paf, annotation) }

    publishDir { "${params.outdir}/${meta.id}/curation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(paf), path(annotation)

    output:
    tuple val(meta), path("${meta.id}.${meta.hp_label ?: 'homopolymers'}.tsv"), emit: table
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'position\\tbase\\tlength\\tgene\\treads\\tcounts\\tshorter\\tlonger\\tflag\\n' > ${meta.id}.${meta.hp_label ?: 'homopolymers'}.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
