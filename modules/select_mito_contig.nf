// Keep the mitogenome among the draft's contigs (ASM-02): length in range,
// enough distinct PCGs (DIAMOND hits of the draft on the bait proteins),
// circular first. On the demo, Autocycler also returns a nuclear contig
// carrying a NUMT. The per-contig report is published in
// <outdir>/<sample>/assembly/. No candidate: the task fails, so the sample
// fails (WF-05) and the run exits non-zero (WF-04).
//
// Standard-library Python (bin/select_mito_contig.py). It has a stub:
// under -stub-run DIAMOND finds no gene, so the real script would reject
// every stub draft; the stub keeps the first contig.

def select_mito_contig_command(meta, draft, hits, clipping) {
    def clip = clipping ? " --clipping ${clipping} --max-clip-fraction ${params.clip_max_fraction}" : ''
    "select_mito_contig.py --fasta ${draft} --hits ${hits} --report ${meta.id}.contigs.tsv --min-length ${params.mito_min_length} --max-length ${params.mito_max_length} --min-pcgs ${params.mito_min_pcgs}${clip} > ${meta.id}.mito_draft.fasta"
}

process SELECT_MITO_CONTIG {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/select_mito_contig.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { select_mito_contig_command(meta, draft, hits, clipping) }

    publishDir { "${params.outdir}/${meta.id}/assembly" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.contigs.tsv') ? name : null }

    input:
    tuple val(meta), path(draft, stageAs: 'input/*'), path(hits), path(clipping)

    output:
    tuple val(meta), path("${meta.id}.mito_draft.fasta"), emit: draft
    tuple val(meta), path("${meta.id}.contigs.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    awk '/^>/ { n++ } n == 1' ${draft} > ${meta.id}.mito_draft.fasta
    printf 'contig\\tlength\\tcircular\\tpcgs\\tselected\\n' > ${meta.id}.contigs.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
