// Clipped read ends per contig of the draft (ASM-10, D33): the subsample
// mapped to the doubled draft, alignments at or above the platform's
// polish_min_identity; the most clipped 400 bp window of each contig. The
// selection report (ASM-02) shows it; a report, the choice is unchanged.
// Published in <outdir>/<sample>/assembly/.
def score_clipping_command(meta, draft, paf) {
    "score_clipping.py --fasta ${draft} --paf ${paf} --min-identity ${meta.polish_min_identity} --out ${meta.id}.clipping.tsv"
}

process SCORE_CLIPPING {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/score_clipping.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { score_clipping_command(meta, draft, paf) }

    publishDir { "${params.outdir}/${meta.id}/assembly" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(draft, stageAs: 'input/*'), path(paf)

    output:
    tuple val(meta), path("${meta.id}.clipping.tsv"), emit: table
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'contig\\tlength\\tcircular\\tends\\twindow_start\\twindow_ends\\twindow_clipped\\tclip_fraction\\n' > ${meta.id}.clipping.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
