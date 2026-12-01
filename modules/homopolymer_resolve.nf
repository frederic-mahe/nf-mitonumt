// Homopolymer resolution (CUR-06, D34): for each change the frame check
// proposes, the run lengths scored against a read-error profile calibrated
// on the run's own homopolymers in intact genes; resolved only when the
// frame and the reads clearly agree (per-read log10 likelihood margin
// --resolve_margin), wide histograms flagged. A report, not an edit.
def homopolymer_resolve_command(meta, frame, long_table, short_table) {
    def long_arg = long_table ? " --long-table ${long_table}" : ''
    def short_arg = short_table ? " --short-table ${short_table}" : ''
    "homopolymer_resolve.py --frame ${frame}${long_arg}${short_arg} --margin ${params.resolve_margin} --out ${meta.id}.homopolymer_resolve.tsv"
}

process HOMOPOLYMER_RESOLVE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/homopolymer_resolve.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { homopolymer_resolve_command(meta, frame, long_table, short_table) }

    publishDir { "${params.outdir}/${meta.id}/curation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(frame), path(long_table), path(short_table)

    output:
    tuple val(meta), path("${meta.id}.homopolymer_resolve.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'gene\\tchanges\\tposition\\tbase\\tconsensus\\treads\\tdepth\\tvalid\\tbest_valid\\tbest_reads\\tmargin\\tcalibration\\textrapolated\\tspread\\tspread_expected\\twide\\tstatus\\tsite_status\\tresolved_length\\n' > ${meta.id}.homopolymer_resolve.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
