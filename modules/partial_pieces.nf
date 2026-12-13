// Partial result of a sample whose selection found no mitogenome (ASM-12):
// the draft's contigs carrying PCGs, their end depths, the read links
// between their ends, and a 'partial' summary row. The sample still fails
// (its selection task failed). Pieces, report and links are published in
// <outdir>/<sample>/partial/, the summary row next to them as
// <sample>/<sample>.summary.tsv.
def partial_pieces_command(meta, draft, hits, paf) {
    "partial_pieces.py --sample ${meta.id} --fasta ${draft} --hits ${hits} --paf ${paf} --out-fasta ${meta.id}.partial.fasta --report ${meta.id}.partial.tsv --links ${meta.id}.partial_links.tsv --summary ${meta.id}.summary.tsv"
}

process PARTIAL_PIECES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/partial_pieces.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { partial_pieces_command(meta, draft, hits, paf) }

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : (name.endsWith('.summary.tsv') ? name : "partial/${name}") }

    input:
    tuple val(meta), path(draft, stageAs: 'input/*'), path(hits), path(paf)

    output:
    tuple val(meta), path("${meta.id}.partial.fasta"), path("${meta.id}.partial.tsv"), path("${meta.id}.partial_links.tsv"), emit: partial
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
    : > ${meta.id}.partial.fasta
    printf 'contig\\tlength\\tcircular\\tpcgs\\tgenes\\tdepth_start\\tdepth_end\\n' > ${meta.id}.partial.tsv
    printf 'contig_a\\tend_a\\tcontig_b\\tend_b\\treads\\n' > ${meta.id}.partial_links.tsv
    printf 'sample\\tlength\\n${meta.id}\\t\\n' > ${meta.id}.summary.tsv   # SAMPLE_SUMMARY's stub columns
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
