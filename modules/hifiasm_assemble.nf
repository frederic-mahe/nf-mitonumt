// hifiasm: assemble one read set.
//
// Read type from the platform entry (read_type_args.hifiasm; empty for HiFi).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// hifiasm_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def hifiasm_command(meta, reads, cpus) {
    def mode = meta.read_type_args.hifiasm ?: ''
    "hifiasm -o hifiasm_out -t ${cpus} ${mode} ${reads}"
}

process HIFIASM_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/hifiasm_assemble.yml"
    container 'quay.io/biocontainers/hifiasm:0.25.0--h5ca1c30_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.hifiasm.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = hifiasm_command(meta, reads, task.cpus)
    """
    ${command}
    awk '\$1 == "S" { print ">" \$2; print \$3 }' hifiasm_out.bp.p_ctg.gfa > ${meta.id}.${meta.subset}.hifiasm.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'hifiasm' "\$(hifiasm --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = hifiasm_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.hifiasm' > ${meta.id}.${meta.subset}.hifiasm.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'hifiasm' 'n/a' > versions.tsv
    """
}
