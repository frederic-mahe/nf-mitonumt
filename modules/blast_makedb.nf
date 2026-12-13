// makeblastdb: the congener genome as a BLAST nucleotide database (NUM-04,
// D37), once per run. A gzipped reference is read from stdin.
def blast_makedb_command(reference) {
    "${reference}".endsWith('.gz')
        ? "gzip -dc ${reference} | makeblastdb -in - -title nuclear -dbtype nucl -out nuclear_db/nuclear"
        : "makeblastdb -in ${reference} -dbtype nucl -out nuclear_db/nuclear"
}

process BLAST_MAKEDB {
    tag "${reference.name}"
    label 'process_single'

    conda "${moduleDir}/envs/blast_makedb.yml"
    container 'quay.io/biocontainers/blast:2.17.0--hb02a186_1'
    ext command: { blast_makedb_command(reference) }

    input:
    path reference

    output:
    path 'nuclear_db', emit: db
    path 'versions.tsv', emit: versions

    script:
    """
    set -o pipefail
    mkdir -p nuclear_db
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'blast' "\$(makeblastdb -version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    mkdir -p nuclear_db
    touch nuclear_db/nuclear.nsq
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'blast' 'n/a' > versions.tsv
    """
}
