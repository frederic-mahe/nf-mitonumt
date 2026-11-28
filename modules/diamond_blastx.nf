// DIAMOND blastx against the bait proteins: the reads (protein bait,
// RCR-01) or the polished mitogenome (cox1 position for rotation, FIN-01).
// `label` names the use (reads, mito) and the output file.
//
// --long-reads (range culling) keeps the best hits along a long query, so
// a read or a mitogenome carrying several genes gets a hit per gene. The
// table is sorted (LC_ALL=C, whole line): DIAMOND's record order depends on
// the thread count (RPR-04). The command line is built by
// diamond_blastx_command(), shared by script: and stub:.

def diamond_blastx_command(meta, query, db, label, cpus) {
    "diamond blastx -d ${db} -q ${query} --long-reads --threads ${cpus} --outfmt 6 qseqid sseqid pident length qstart qend sstart send evalue bitscore | LC_ALL=C sort > ${meta.id}.${label}.diamond.tsv"
}

process DIAMOND_BLASTX {
    tag "${meta.id}:${label}"
    label 'mapper'

    conda "${moduleDir}/envs/diamond_blastx.yml"
    container 'quay.io/biocontainers/diamond:2.2.9--he361c42_0'

    input:
    tuple val(meta), path(query)
    path db
    val label

    output:
    tuple val(meta), path("${meta.id}.${label}.diamond.tsv"), emit: hits
    path 'versions.tsv', emit: versions

    script:
    def command = diamond_blastx_command(meta, query, db, label, task.cpus)
    """
    set -o pipefail
    ${command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'diamond' "\$(diamond version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = diamond_blastx_command(meta, query, db, label, task.cpus)
    """
    # stub of: ${command}
    touch ${meta.id}.${label}.diamond.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'diamond' 'n/a' > versions.tsv
    """
}
