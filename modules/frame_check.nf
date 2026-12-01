// Frame check of the protein-coding genes (CUR-05, D32): MITOS2's pieces
// of each gene merged, stop codons counted in frame for the sample's
// genetic code, and the smallest set of homopolymers whose lengths,
// changed by one base, restore the frame, with the read counts of the
// homopolymer tables (long polishing reads, CUR-01; short ones of a
// long+short sample). A report, not an edit.
def frame_check_command(meta, fasta, annotation, long_table, short_table) {
    def long_arg = long_table ? " --long-table ${long_table}" : ''
    def short_arg = short_table ? " --short-table ${short_table}" : ''
    "frame_check.py --fasta ${fasta} --bed ${annotation}/result.bed --code ${meta.genetic_code} --min-run ${params.homopolymer_min_run}${long_arg}${short_arg} --out ${meta.id}.frame.tsv"
}

process FRAME_CHECK {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/frame_check.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { frame_check_command(meta, fasta, annotation, long_table, short_table) }

    publishDir { "${params.outdir}/${meta.id}/curation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(annotation), path(long_table), path(short_table)

    output:
    tuple val(meta), path("${meta.id}.frame.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'gene\\tstrand\\tstart\\tend\\tpieces\\tstops\\tstatus\\tsets\\tchanges\\tweakest\\tlong_counts\\tshort_counts\\n' > ${meta.id}.frame.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
