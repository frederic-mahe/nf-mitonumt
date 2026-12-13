// blastn dc-megablast of the final mitogenome against the congener genome's
// database (NUM-04, D37): its NUMTs, old ones included. Tabular output,
// sorted (the hit order depends on the thread count, RPR-04).
def blastn_db_command(meta, query, db, cpus) {
    "blastn -task dc-megablast -evalue 1e-5 -query ${query} -db ${db}/nuclear -outfmt 6 -num_threads ${cpus} | LC_ALL=C sort -k2,2 -k9,9n -k7,7n > ${meta.id}.reference_blast.tsv"
}

process BLASTN_DB {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/envs/blastn_db.yml"
    container 'quay.io/biocontainers/blast:2.17.0--hb02a186_1'
    ext command: { blastn_db_command(meta, query, db, task.cpus) }

    input:
    tuple val(meta), path(query)
    path db

    output:
    tuple val(meta), path("${meta.id}.reference_blast.tsv"), emit: hits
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
    touch ${meta.id}.reference_blast.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'blast' 'n/a' > versions.tsv
    """
}
