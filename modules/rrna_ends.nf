// rRNA ends (CUR-03, Magnan proposal §11.3 module 3, first part): MITOS2's
// rRNA pieces merged, ends next to a tRNA set at its boundary, free ends
// flagged approximate. Reads the tRNA-rescue BED when that runs, else
// MITOS2's; with both on, its BED is the fully curated table.
def rrna_ends_command(meta, bed, nhmmer) {
    def hmm = nhmmer ? " --nhmmer ${nhmmer}" : ''
    "rrna_ends.py --bed ${bed} --out-bed ${meta.id}.rrna_ends.bed --report ${meta.id}.rrna_ends.tsv${hmm}"
}

process RRNA_ENDS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/rrna_ends.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { rrna_ends_command(meta, bed, nhmmer) }

    publishDir { "${params.outdir}/${meta.id}/curation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(bed), path(nhmmer)

    output:
    tuple val(meta), path("${meta.id}.rrna_ends.bed"), emit: bed
    tuple val(meta), path("${meta.id}.rrna_ends.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.rrna_ends.bed
    printf 'rrna\\tpieces\\tmitos2_start\\tmitos2_end\\tstart\\tend\\tstrand\\tstart_end\\tend_end\\n' > ${meta.id}.rrna_ends.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
