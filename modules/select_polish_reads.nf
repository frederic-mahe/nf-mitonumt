// Keep the reads that align to the doubled draft at or above the sample's
// identity cut-off and over most of their length (POL-01, POL-02):
// NUMT-like reads (below polish_min_identity) stay out of polishing.
// Writes the read IDs; SEQKIT_GREP extracts the reads (POL-05). `paired`
// (two read files): a pair polishes only when both mates do (POL-07).
//
// Standard-library Python (bin/select_polish_reads.py) and no external
// tool: exempt from the stub requirement (STB-01), so it runs for real
// under -stub-run. The per-read table is published in
// <outdir>/<sample>/polish/.

process SELECT_POLISH_READS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/select_polish_reads.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}/polish" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.tsv') && name != 'versions.tsv' ? name : null }

    input:
    tuple val(meta), path(paf), val(paired)

    output:
    tuple val(meta), path("${meta.id}.${meta.polish_label ?: 'polish_reads'}.ids"), emit: ids
    tuple val(meta), path("${meta.id}.${meta.polish_label ?: 'polish_reads'}.tsv"), emit: table
    path 'versions.tsv', emit: versions

    script:
    """
    select_polish_reads.py --paf ${paf} \\
        --min-identity ${meta.polish_min_identity} \\
        --min-aligned-fraction ${params.polish_min_aligned_fraction} \\
        --table ${meta.id}.${meta.polish_label ?: 'polish_reads'}.tsv --ids ${meta.id}.${meta.polish_label ?: 'polish_reads'}.ids${paired ? ' --paired' : ''}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """
}
