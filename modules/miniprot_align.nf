// miniprot: the bait proteins (--bait_proteins) aligned to the final
// mitogenome with the sample's genetic code, for the gene boundaries
// (CUR-07, D39). The GFF is sorted: its row order would otherwise follow
// the threads (RPR-04).
def miniprot_align_command(meta, fasta, baits, cpus) {
    "miniprot -T ${meta.genetic_code} --gff -t ${cpus} ${fasta} ${baits} | LC_ALL=C sort > ${meta.id}.miniprot.gff"
}

process MINIPROT_ALIGN {
    tag "${meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/miniprot_align.yml"
    container 'quay.io/biocontainers/miniprot:0.18--h577a1d6_0'
    ext command: { miniprot_align_command(meta, fasta, baits, task.cpus) }

    input:
    tuple val(meta), path(fasta)
    path baits

    output:
    tuple val(meta), path("${meta.id}.miniprot.gff"), emit: gff
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'miniprot' "\$(miniprot --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.miniprot.gff
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'miniprot' 'n/a' > versions.tsv
    """
}
