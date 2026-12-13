// minimap2: map reads to the final mitogenome with the cs tag (CUR-01),
// for the per-base read counts of the curation modules. A module of its
// own: the polishing maps (minimap2_align.nf) carry no cs tag.
// Output sorted like every PAF the pipeline reads (RPR-04).
def minimap2_cs_command(meta, mito, reads, cpus) {
    def files = [reads].flatten().join(' ')
    "minimap2 -x ${meta.mapping_preset} -c --cs --secondary=no -t ${cpus} ${mito} ${files} | LC_ALL=C sort -k1,1 -k6,6 -k8,8n -k3,3n > ${meta.id}.cs.paf"
}

process MINIMAP2_CS {
    tag "${meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/minimap2_cs.yml"
    container 'quay.io/biocontainers/minimap2:2.31--h118bc1c_0'
    ext command: { minimap2_cs_command(meta, mito, reads, task.cpus) }

    input:
    tuple val(meta), path(mito), path(reads)

    output:
    tuple val(meta), path("${meta.id}.cs.paf"), emit: paf
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'minimap2' "\$(minimap2 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.cs.paf
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'minimap2' 'n/a' > versions.tsv
    """
}
