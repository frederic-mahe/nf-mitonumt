// myloasm: assemble one read set.
//
// myloasm has a seed-free, deterministic default; the option it warns
// makes results non-deterministic is never set (D03).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// myloasm_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def myloasm_command(meta, reads, cpus) {
    "myloasm ${reads} -o myloasm_out -t ${cpus}"
}

process MYLOASM_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/myloasm_assemble.yml"
    container 'quay.io/biocontainers/myloasm:0.7.1--h7f49ad2_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.myloasm.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = myloasm_command(meta, reads, task.cpus)
    """
    ${command}
    cp myloasm_out/assembly_primary.fa ${meta.id}.${meta.subset}.myloasm.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'myloasm' "\$(myloasm --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = myloasm_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.myloasm' > ${meta.id}.${meta.subset}.myloasm.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'myloasm' 'n/a' > versions.tsv
    """
}
