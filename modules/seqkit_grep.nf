// seqkit grep: extract the reads whose IDs are listed (RCR-04: the
// candidate reads for assembly; POL-05: the polishing reads). `label`
// names the read set (candidates, polish). Paired files are extracted
// one by one with the same list, so mates stay paired.
//
// Output order is the input file's order. Gzipped output, without a time
// stamp. The command line is built by seqkit_grep_command(), shared by
// script: and stub:.

def seqkit_grep_command(meta, reads, ids, label, cpus) {
    def files = [reads].flatten()
    (1..files.size()).collect { i ->
        "seqkit grep -j ${cpus} -f ${ids} ${files[i - 1]} | gzip -n > ${meta.id}.${label}_${i}.fastq.gz"
    }.join(' && ')
}

process SEQKIT_GREP {
    tag "${meta.id}:${label}"
    label 'process_low'

    conda "${moduleDir}/envs/seqkit_grep.yml"
    container 'quay.io/biocontainers/seqkit:2.14.0--hb192632_0'

    input:
    tuple val(meta), path(reads, stageAs: 'in/*'), path(ids)
    val label

    output:
    tuple val(meta), path("${meta.id}.${label}_*.fastq.gz"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    def command = seqkit_grep_command(meta, reads, ids, label, task.cpus)
    """
    set -o pipefail
    ${command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' "\$(seqkit version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def files = [reads].flatten()
    def command = seqkit_grep_command(meta, reads, ids, label, task.cpus)
    """
    # stub of: ${command}
    for i in \$(seq 1 ${files.size()}) ; do printf '@r1\\nACGT\\n+\\nIIII\\n' | gzip -n > ${meta.id}.${label}_\${i}.fastq.gz ; done
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'seqkit' 'n/a' > versions.tsv
    """
}
