// Keep the reads whose protein-bait hits cover at least the platform's
// preprocess.min_bait_density of their length (RCR-06, D22): NUMT-carrying
// nuclear reads, with one short mito segment, stay out of the candidates.
// Writes the kept reads' hit lines (MERGE_READ_IDS reads them) and the
// per-read table, published in <outdir>/<sample>/qc/.
//
// Standard-library Python (bin/filter_bait_density.py) and no external
// tool: exempt from the stub requirement (STB-01).

process FILTER_BAIT_DENSITY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/filter_bait_density.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/qc" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.bait_density.tsv') ? name : null }

    input:
    tuple val(meta), path(reads), path(hits)

    output:
    tuple val(meta), path("${meta.id}.reads.dense.tsv"), emit: hits
    tuple val(meta), path("${meta.id}.bait_density.tsv"), emit: table
    path 'versions.tsv', emit: versions

    script:
    """
    filter_bait_density.py --reads ${reads} --hits ${hits} --min-density ${meta.preprocess.min_bait_density} --table ${meta.id}.bait_density.tsv --out ${meta.id}.reads.dense.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """
}
