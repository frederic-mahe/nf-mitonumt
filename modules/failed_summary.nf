// The summary row of a sample without a mitogenome or a partial result
// (RPT-03): source failed_assembly (dropped at the assembly gather, ASM-14)
// or failed. Published as <outdir>/<sample>/<sample>.summary.tsv and
// gathered with the others in pipeline_info/summary.tsv.
//
// Standard-library Python (bin/failed_summary.py) and no external tool: the
// stub runs the same script, so a stub run writes the real row.

process FAILED_SUMMARY {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/failed_summary.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    publishDir { "${params.outdir}/${meta.id}" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), val(reason)

    output:
    tuple val(meta), path("${meta.id}.summary.tsv"), emit: summary
    path 'versions.tsv', emit: versions

    script:
    """
    failed_summary.py --sample ${meta.id} --source ${reason} --out ${meta.id}.summary.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    failed_summary.py --sample ${meta.id} --source ${reason} --out ${meta.id}.summary.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
