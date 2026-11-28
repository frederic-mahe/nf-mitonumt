// Autocycler: subsample one read set into four.
//
// Seeded with --seed (RPR-02). Genome size: a mitogenome estimate;
// the depth gate of §4.2 (subsample only above ~150x) comes with ASM-*.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// autocycler_subsample_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def autocycler_subsample_command(meta, reads) {
    "autocycler subsample --reads ${reads} --out_dir subsets --genome_size 18000 --count 4 --seed ${params.seed}"
}

process AUTOCYCLER_SUBSAMPLE {
    tag "${meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/autocycler_subsample.yml"
    container 'quay.io/biocontainers/autocycler:0.8.1--h79ce301_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("subsets/sample_*.fastq"), emit: subsets
    path 'versions.tsv', emit: versions

    script:
    def command = autocycler_subsample_command(meta, reads)
    """
    ${command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'autocycler' "\$(autocycler --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = autocycler_subsample_command(meta, reads)
    """
    # stub of: ${command}
    mkdir subsets
    for i in 01 02 03 04 ; do printf '@r\\nACGT\\n+\\nIIII\\n' > subsets/sample_\${i}.fastq ; done
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'autocycler' 'n/a' > versions.tsv
    """
}
