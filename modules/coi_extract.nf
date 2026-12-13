// The amplicon and primer-site mismatches of each read spanning the marker
// region (COI-03, D38), from the read-class alignments (NUM-02, cs tag).
def coi_extract_command(meta, fasta, region, primers, paf, reads) {
    def files = [reads].flatten().join(' ')
    "coi_extract.py --fasta ${fasta} --region ${region} --primers ${primers} --paf ${paf} --reads ${files} --out-tsv ${meta.id}.coi_reads.tsv --out-fasta ${meta.id}.coi_reads.fa"
}

process COI_EXTRACT {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/coi_extract.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { coi_extract_command(meta, fasta, region, primers, paf, reads) }

    publishDir { "${params.outdir}/${meta.id}/coi" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(region), path(paf), path(reads)
    path primers

    output:
    tuple val(meta), path("${meta.id}.coi_reads.tsv"), emit: table
    tuple val(meta), path("${meta.id}.coi_reads.fa"), emit: fasta
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'read\\tstrand\\tamplicon_length\\tforward_mismatches\\tforward_3prime_distance\\treverse_mismatches\\treverse_3prime_distance\\n' > ${meta.id}.coi_reads.tsv
    printf '>r1\\nACGT\\n' > ${meta.id}.coi_reads.fa
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
