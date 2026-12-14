// Gene boundaries (CUR-07, D39): each protein-coding gene's start and end
// from the bait proteins miniprot aligned, on the last corrected BED. A
// report and a BED, not an edit of the mitogenome.
def gene_ends_command(meta, fasta, bed, gff, baits) {
    "gene_ends.py --fasta ${fasta} --bed ${bed} --miniprot ${gff} --baits ${baits} --code ${meta.genetic_code} --out-bed ${meta.id}.gene_ends.bed --report ${meta.id}.gene_ends.tsv"
}

process GENE_ENDS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/gene_ends.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { gene_ends_command(meta, fasta, bed, gff, baits) }

    publishDir { "${params.outdir}/${meta.id}/curation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta), path(bed), path(gff)
    path baits

    output:
    tuple val(meta), path("${meta.id}.gene_ends.bed"), emit: bed
    tuple val(meta), path("${meta.id}.gene_ends.tsv"), emit: report
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.gene_ends.bed
    printf 'gene\\tstrand\\tmitos2_start\\tmitos2_end\\tnew_start\\tnew_end\\tstart_codon\\talternative\\tstop\\tset_by\\tbait\\tstatus\\n' > ${meta.id}.gene_ends.tsv
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
