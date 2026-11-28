// MEGAHIT: assemble one short-read set.
//
// MEGAHIT takes no seed and is deterministic at a fixed thread count.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// megahit_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def megahit_command(meta, reads, cpus) {
    def files = [reads].flatten()
    def input = files.size() == 2 ? "-1 ${files[0]} -2 ${files[1]}" : "-r ${files[0]}"
    "megahit ${input} -o megahit_out -t ${cpus}"
}

process MEGAHIT_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/megahit_assemble.yml"
    container 'quay.io/biocontainers/megahit:1.2.9--haf24da9_8'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.megahit.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = megahit_command(meta, reads, task.cpus)
    """
    ${command}
    cp megahit_out/final.contigs.fa ${meta.id}.${meta.subset}.megahit.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'megahit' "\$(megahit --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = megahit_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.megahit' > ${meta.id}.${meta.subset}.megahit.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'megahit' 'n/a' > versions.tsv
    """
}
