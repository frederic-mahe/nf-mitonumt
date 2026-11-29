// Canu: assemble one read set.
//
// Read type from the platform entry (read_type_args.canu).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M2. The M0 suite
// runs the stub:, which records the same command line, built by
// canu_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
// corOutCoverage=999: correct every read (ASM-05). By default Canu corrects
// only the longest reads, up to 40x of genomeSize; in a recruited mito read
// set those are nuclear reads carrying NUMTs, longer than the mito reads
// (D24).
// Every step gets the task's CPUs (ASM-07): by default some steps (obtovl,
// cor) want at least 2 threads, and Canu stops on a 1-CPU task. The output
// does not depend on the thread count (D03).
def canu_command(meta, reads, cpus) {
    def mode = meta.read_type_args.canu ?: '-pacbio'
    def steps = ['cor', 'cormhap', 'corovl', 'obtovl', 'utgovl', 'ovb', 'ovs',
                 'red', 'oea', 'bat', 'cns', 'meryl']
    def threads = steps.collect { "${it}Threads=${cpus}" }.join(' ')
    "canu -p ${meta.id} -d canu_out genomeSize=18k corOutCoverage=999 maxThreads=${cpus} useGrid=false ${mode} ${reads} ${threads}"
}

process CANU_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/canu_assemble.yml"
    container 'quay.io/biocontainers/canu:2.3--h636b4d1_3'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.canu.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = canu_command(meta, reads, task.cpus)
    """
    ${command}
    cp canu_out/${meta.id}.contigs.fasta ${meta.id}.${meta.subset}.canu.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'canu' "\$(canu -version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = canu_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.canu' > ${meta.id}.${meta.subset}.canu.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'canu' 'n/a' > versions.tsv
    """
}
