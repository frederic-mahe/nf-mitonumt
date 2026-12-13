// rasusa: a seeded subsample of the reads the assemblers saw, for the
// read-clipping check (ASM-10, D33): --clip_reads reads per file, mates
// kept together. A sample with fewer reads keeps them all.
def rasusa_subsample_command(meta, reads) {
    def files = [reads].flatten()
    def outputs = (1..files.size()).collect { i -> "-o ${meta.id}.clip_${i}.fastq.gz" }.join(' ')
    "rasusa reads --num ${params.clip_reads} --seed ${params.seed} ${outputs} ${files.join(' ')}"
}

process RASUSA_SUBSAMPLE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/rasusa_subsample.yml"
    container 'quay.io/biocontainers/rasusa:5.1.0--hfa8f182_0'
    ext command: { rasusa_subsample_command(meta, reads) }

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.clip_*.fastq.gz"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'rasusa' "\$(rasusa --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def n = [reads].flatten().size()
    """
    # stub of: ${task.ext.command}
    for i in \$(seq 1 ${n}) ; do printf '' | gzip > ${meta.id}.clip_\${i}.fastq.gz ; done
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'rasusa' 'n/a' > versions.tsv
    """
}
