// NUMT insertion sites on the congener genome (NUM-06, NUM-07, D37):
// flank junctions clustered, clusters of >= 2 molecules merged into sites,
// sites kept from >= 2 channels when the reads carry the tags.
def numt_sites_command(meta, fasta, flanks, paf, mask, mitolike, numts) {
    "numt_sites.py --fasta ${fasta} --flanks ${flanks} --paf ${paf} --mask ${mask} --mitolike ${mitolike} --reference-numts ${numts} --out-sites ${meta.id}.numt_sites.tsv --out-reads ${meta.id}.numt_site_reads.tsv"
}

process NUMT_SITES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/numt_sites.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { numt_sites_command(meta, fasta, flanks, paf, mask, mitolike, numts) }

    publishDir { "${params.outdir}/${meta.id}/numt" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(flanks), path(paf), path(mask), path(mitolike), path(numts)

    output:
    tuple val(meta), path("${meta.id}.numt_sites.tsv"), emit: sites
    tuple val(meta), path("${meta.id}.numt_site_reads.tsv"), emit: reads
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'site\\tcontig\\tstart\\tend\\tjunctions\\treads\\tmolecules\\tchannels\\tmito_junctions\\tmedian_identity\\tmax_mito_segment\\tboth_ends\\tin_reference\\treference_identity\\tmolecule_control\\n' > ${meta.id}.numt_sites.tsv
    printf 'site\\tread\\tside\\tcontig\\tgenome_position\\tmito_position\\tidentity\\n' > ${meta.id}.numt_site_reads.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
