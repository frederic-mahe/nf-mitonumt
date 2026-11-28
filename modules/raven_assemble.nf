// Raven: assemble one read set.
//
// Raven takes no seed and has no read-type option.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// raven_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def raven_command(meta, reads, cpus) {
    "raven --threads ${cpus} ${reads} > ${meta.id}.${meta.subset}.raven.fasta"
}

process RAVEN_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/raven_assemble.yml"
    container 'quay.io/biocontainers/raven-assembler:1.8.3--h5ca1c30_3'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.raven.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = raven_command(meta, reads, task.cpus)
    """
    ${command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'raven' "\$(raven --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = raven_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.raven' > ${meta.id}.${meta.subset}.raven.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'raven' 'n/a' > versions.tsv
    """
}
