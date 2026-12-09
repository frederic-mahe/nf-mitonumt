// vsearch --cluster_size of the marker amplicons no reference took
// (COI-04, D38), on one thread so that the clusters do not depend on the
// thread count (RPR-04).
def vsearch_cluster_command(meta, reads) {
    "vsearch --cluster_size ${reads} --id ${params.coi_cluster_identity} --qmask none --threads 1 --uc ${meta.id}.coi_clusters.uc"
}

process VSEARCH_CLUSTER {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/vsearch_cluster.yml"
    container 'quay.io/biocontainers/vsearch:2.32.0--hd2be7a0_0'
    ext command: { vsearch_cluster_command(meta, reads) }

    publishDir { "${params.outdir}/${meta.id}/coi" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.coi_clusters.uc"), emit: clusters
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'vsearch' "\$(vsearch --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'S\\t0\\t4\\t*\\t*\\t*\\t*\\t*\\tr2\\t*\\n' > ${meta.id}.coi_clusters.uc
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'vsearch' 'n/a' > versions.tsv
    """
}
