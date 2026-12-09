// vsearch --usearch_global of the marker amplicons against the sample's
// own amplicon and the optional references (COI-04, D38): every hit at or
// above the lower of the two identity cuts, sorted (the order depends on
// the thread count, RPR-04). The database is the two files end to end.
def vsearch_global_command(meta, reads, amplicon, references, cpus) {
    def refs = references ? " ${references}" : ''
    def id = Math.min(params.coi_mito_identity as double, params.coi_min_identity as double)
    "cat ${amplicon}${refs} > ${meta.id}.coi_db.fa && " +
    "vsearch --usearch_global ${reads} --db ${meta.id}.coi_db.fa --id ${id} --maxaccepts 0 --maxrejects 0 --qmask none --dbmask none --userfields query+target+id --userout ${meta.id}.coi_hits.raw --threads ${cpus} && " +
    "LC_ALL=C sort ${meta.id}.coi_hits.raw > ${meta.id}.coi_hits.tsv"
}

process VSEARCH_GLOBAL {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/envs/vsearch_global.yml"
    container 'quay.io/biocontainers/vsearch:2.32.0--hd2be7a0_0'
    ext command: { vsearch_global_command(meta, reads, amplicon, references, task.cpus) }

    input:
    tuple val(meta), path(reads), path(amplicon)
    path references

    output:
    tuple val(meta), path("${meta.id}.coi_hits.tsv"), emit: hits
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'vsearch' "\$(vsearch --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.coi_hits.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'vsearch' 'n/a' > versions.tsv
    """
}
