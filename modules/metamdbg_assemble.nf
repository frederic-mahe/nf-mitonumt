// metaMDBG: assemble one read set.
//
// Read type from the platform entry (read_type_args.metamdbg).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// metamdbg_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def metamdbg_command(meta, reads, cpus) {
    def mode = meta.read_type_args.metamdbg ?: '--in-ont'
    "metaMDBG asm --out-dir mdbg_out ${mode} ${reads} --threads ${cpus}"
}

process METAMDBG_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/metamdbg_assemble.yml"
    container 'quay.io/biocontainers/metamdbg:1.4--h3be2455_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.metamdbg.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = metamdbg_command(meta, reads, task.cpus)
    """
    ${command}
    gzip -dc mdbg_out/contigs.fasta.gz > ${meta.id}.${meta.subset}.metamdbg.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'metaMDBG' "\$(metaMDBG --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = metamdbg_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.metamdbg' > ${meta.id}.${meta.subset}.metamdbg.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'metaMDBG' 'n/a' > versions.tsv
    """
}
