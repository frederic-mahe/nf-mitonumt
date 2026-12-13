// blastn dc-megablast of the NUMT flanks against the final mitogenome
// (NUM-06, D37): a flank with a hit of >= 80 bp is still mito-like and is
// left out of the junctions. Tabular output, sorted (RPR-04).
def blastn_subject_command(meta, query, subject) {
    "blastn -task dc-megablast -evalue 1e-5 -query ${query} -subject ${subject} -outfmt 6 | LC_ALL=C sort -k1,1 -k7,7n -k9,9n > ${meta.id}.flanks_mito.tsv"
}

process BLASTN_SUBJECT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/blastn_subject.yml"
    container 'quay.io/biocontainers/blast:2.17.0--hb02a186_1'
    ext command: { blastn_subject_command(meta, query, subject) }

    input:
    tuple val(meta), path(query), path(subject)

    output:
    tuple val(meta), path("${meta.id}.flanks_mito.tsv"), emit: hits
    path 'versions.tsv', emit: versions

    script:
    """
    set -o pipefail
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'blast' "\$(blastn -version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.flanks_mito.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'blast' 'n/a' > versions.tsv
    """
}
