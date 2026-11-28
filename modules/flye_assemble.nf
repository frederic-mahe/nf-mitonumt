// Flye: assemble one read set.
//
// Read type from the platform entry (read_type_args.flye); --deterministic
// unless --flye_deterministic false (RPR-03).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// flye_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def flye_command(meta, reads, cpus) {
    def mode = meta.read_type_args.flye ?: '--nano-hq'
    def deterministic = "${params.flye_deterministic}" == 'true' ? ' --deterministic' : ''
    "flye ${mode} ${reads} --genome-size 18k --out-dir flye_out --threads ${cpus}${deterministic}"
}

process FLYE_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/flye_assemble.yml"
    container 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.flye.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = flye_command(meta, reads, task.cpus)
    """
    ${command}
    cp flye_out/assembly.fasta ${meta.id}.${meta.subset}.flye.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'flye' "\$(flye --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = flye_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.flye' > ${meta.id}.${meta.subset}.flye.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'flye' 'n/a' > versions.tsv
    """
}
