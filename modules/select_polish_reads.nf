// Keep the reads that map to the draft at or above the platform's identity cut-off.
//
// NUMT-like reads (below polish_min_identity) stay out of polishing.
// bin/select_polish_reads.py lands with POL-* in M1; until then only the
// stub runs. Standard-library Python: the stub goes when the script lands.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// select_polish_reads_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def select_polish_reads_command(meta, paf, reads) {
    "select_polish_reads.py --paf ${paf} --min-identity ${meta.polish_min_identity} --prefix ${meta.id}.selected ${reads}"
}

process SELECT_POLISH_READS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/select_polish_reads.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(paf), path(reads)

    output:
    tuple val(meta), path("${meta.id}.selected*.fastq"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    def files = [reads].flatten()
    def command = select_polish_reads_command(meta, paf, reads)
    """
    ${command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def files = [reads].flatten()
    def command = select_polish_reads_command(meta, paf, reads)
    """
    # stub of: ${command}
    for i in \$(seq 1 ${files.size()}) ; do printf '@r\\nACGT\\n+\\nIIII\\n' > ${meta.id}.selected_\${i}.fastq ; done
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
