// The mito copy of the congener genome, masked, and the reference's NUMTs
// (NUM-04, D37): the final mitogenome's alignments on --nuclear_reference
// at >= 95% identity covering >= 50% of it, per contig; the BLAST hits
// outside them.
def mito_copy_mask_command(meta, fasta, paf, blast) {
    "mito_copy_mask.py --fasta ${fasta} --paf ${paf} --blast ${blast} --out-mask ${meta.id}.reference_mito_copy.tsv --out-numts ${meta.id}.reference_numts.tsv"
}

process MITO_COPY_MASK {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/mito_copy_mask.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { mito_copy_mask_command(meta, fasta, paf, blast) }

    publishDir { "${params.outdir}/${meta.id}/numt" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(paf), path(blast)

    output:
    tuple val(meta), path("${meta.id}.reference_mito_copy.tsv"), emit: mask
    tuple val(meta), path("${meta.id}.reference_numts.tsv"), emit: numts
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'contig\\tstart\\tend\\tidentity\\n' > ${meta.id}.reference_mito_copy.tsv
    printf 'qseqid\\tsseqid\\tpident\\tlength\\tmismatch\\tgapopen\\tqstart\\tqend\\tsstart\\tsend\\tevalue\\tbitscore\\n' > ${meta.id}.reference_numts.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
