// nhmmer: the rRNA profiles (--rrna_hmms, e.g. assets/rrna/
// formicidae_rrna.hmm, CUR-04) on the final mitogenome; the table sets the
// rRNA ends that no tRNA fixes (CUR-03). One thread: nhmmer's output then
// does not depend on the thread count.
def nhmmer_rrna_command(meta, hmms, fasta) {
    "nhmmer --dna --cpu 1 --noali --tblout ${meta.id}.rrna.tbl ${hmms} ${fasta} > /dev/null"
}

process NHMMER_RRNA {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/nhmmer_rrna.yml"
    container 'quay.io/biocontainers/hmmer:3.4--hdbdd923_0'
    ext command: { nhmmer_rrna_command(meta, hmms, fasta) }

    input:
    tuple val(meta), path(fasta)
    path hmms

    output:
    tuple val(meta), path("${meta.id}.rrna.tbl"), emit: table
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'hmmer' "\$(nhmmer -h 2>&1 | grep -m 1 HMMER | awk '{print \$3}' || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '# nhmmer stub\\n' > ${meta.id}.rrna.tbl
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'hmmer' 'n/a' > versions.tsv
    """
}
