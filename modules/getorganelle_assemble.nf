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
// db: the staged --getorganelle_db directory, or [] for GetOrganelle's
// default location (PRM-07). --reduce-reads-for-coverage: GetOrganelle
// reads only as many reads as this mito coverage needs (ASM-09); deeper
// data tangle its graph.
def getorganelle_command(meta, reads, db, cpus) {
    def files = [reads].flatten()
    def input = files.size() == 2 ? "-1 ${files[0]} -2 ${files[1]}" : "-u ${files[0]}"
    def env = db ? "GETORG_PATH=\"\$PWD/${db}\" " : ''
    "${env}get_organelle_from_reads.py ${input} -o getorganelle_out -F animal_mt -t ${cpus} --reduce-reads-for-coverage ${params.getorganelle_coverage} --random-seed ${params.seed}"
}

// The reads GetOrganelle recruited (its extended_*.fq), for an assembler
// that reads from it (RCR-07, D14): the two mates when the input is
// paired, else one file.
def getorganelle_reads_command(meta, reads) {
    def prefix = "${meta.id}.${meta.subset}.getorganelle_reads"
    [reads].flatten().size() == 2
        ? "gzip -nc getorganelle_out/extended_1_paired.fq > ${prefix}_1.fastq.gz && gzip -nc getorganelle_out/extended_2_paired.fq > ${prefix}_2.fastq.gz"
        : "cat getorganelle_out/extended_*.fq | gzip -n > ${prefix}_1.fastq.gz"
}

process GETORGANELLE_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/getorganelle_assemble.yml"
    container 'quay.io/biocontainers/getorganelle:1.7.7.1--pyhdfd78af_0'
    ext command: { getorganelle_command(meta, reads, db, task.cpus) },
        recruited: { getorganelle_reads_command(meta, reads) }

    input:
    tuple val(meta), path(reads)
    path db

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.getorganelle.fasta"), emit: assembly
    tuple val(meta), path("${meta.id}.${meta.subset}.getorganelle_reads_*.fastq.gz"), emit: recruited
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    cat getorganelle_out/*.path_sequence.fasta > ${meta.id}.${meta.subset}.getorganelle.fasta
    ${task.ext.recruited}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' "\$(get_organelle_from_reads.py --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf '>%s\\nACGT\\n' '${meta.id}.${meta.subset}.getorganelle' > ${meta.id}.${meta.subset}.getorganelle.fasta
    # stub of: ${task.ext.recruited}
    for f in ${[reads].flatten().size() == 2 ? '1 2' : '1'} ; do printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.${meta.subset}.getorganelle_reads_\$f.fastq.gz ; done
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'getorganelle' 'n/a' > versions.tsv
    """
}
