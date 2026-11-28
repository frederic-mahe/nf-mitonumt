// GetOrganelle: assemble one short-read set (animal_mt).
//
// Seeded with --random-seed (RPR-02; to confirm in D03). Needs the
// animal_mt database inside the environment (get_organelle_config.py -a
// animal_mt), which the image does not ship: M2 adds it.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// getorganelle_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def getorganelle_command(meta, reads, cpus) {
    def files = [reads].flatten()
    def input = files.size() == 2 ? "-1 ${files[0]} -2 ${files[1]}" : "-u ${files[0]}"
    "get_organelle_from_reads.py ${input} -o getorganelle_out -F animal_mt -t ${cpus} --random-seed ${params.seed}"
}

process GETORGANELLE_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/getorganelle_assemble.yml"
    container 'quay.io/biocontainers/getorganelle:1.7.7.1--pyhdfd78af_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.getorganelle.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = getorganelle_command(meta, reads, task.cpus)
    """
    ${command}
    cat getorganelle_out/*.path_sequence.fasta > ${meta.id}.${meta.subset}.getorganelle.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' "\$(get_organelle_from_reads.py --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = getorganelle_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.getorganelle' > ${meta.id}.${meta.subset}.getorganelle.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' 'n/a' > versions.tsv
    """
}
