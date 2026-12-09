// Nuclear flanks of the reads that carry a mito-like segment (NUM-05,
// D37), with the read's header tags (ch, st, du, pi) for the molecule
// controls. The flank sequences go on to the reference mapping.
def numt_flanks_command(meta, fasta, paf, reads) {
    def files = [reads].flatten().join(' ')
    "numt_flanks.py --fasta ${fasta} --paf ${paf} --min-identity ${meta.polish_min_identity} --reads ${files} --out-tsv ${meta.id}.flanks.tsv --out-fasta ${meta.id}.flanks.fa"
}

process NUMT_FLANKS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/numt_flanks.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { numt_flanks_command(meta, fasta, paf, reads) }

    publishDir { "${params.outdir}/${meta.id}/numt" }, mode: params.publish_mode,
               saveAs: { name -> name.endsWith('.tsv') && name != 'versions.tsv' ? name : null }

    input:
    tuple val(meta), path(fasta), path(paf), path(reads)

    output:
    tuple val(meta), path("${meta.id}.flanks.tsv"), emit: table
    tuple val(meta), path("${meta.id}.flanks.fa"), emit: fasta
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'flank\\tread\\tread_length\\tside\\tflank_length\\tmito_strand\\tmito_junction\\tread_identity\\tmito_aligned\\tchannel\\tstart_time\\tduration\\tparent\\n' > ${meta.id}.flanks.tsv
    printf '>r1|L\\nACGT\\n' > ${meta.id}.flanks.fa
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
