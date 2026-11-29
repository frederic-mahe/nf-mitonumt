// The candidate mito reads: the union of the read IDs the baits hit
// (RCR-03). A DIAMOND table is the protein bait, a PAF the nucleotide
// bait. The count table is published in <outdir>/<sample>/qc/.
//
// Standard-library Python (bin/merge_read_ids.py) and no external tool:
// exempt from the stub requirement (STB-01).

process MERGE_READ_IDS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/merge_read_ids.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/qc" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.recruitment.tsv') ? name : null }

    input:
    tuple val(meta), path(hits, stageAs: 'hits/*')

    output:
    tuple val(meta), path("${meta.id}.candidates.ids"), emit: ids
    tuple val(meta), path("${meta.id}.recruitment.tsv"), emit: counts
    path 'versions.tsv', emit: versions

    script:
    def baits = [hits].flatten().collect { f ->
        "--bait ${f.name.endsWith('.paf') ? 'nucleotide' : 'protein'}=${f}"
    }.join(' ')
    """
    merge_read_ids.py ${baits} \\
        --ids ${meta.id}.candidates.ids --counts ${meta.id}.recruitment.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """
}
