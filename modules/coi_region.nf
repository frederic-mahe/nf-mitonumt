// The marker region on the final mitogenome, from the primer pair
// (COI-02, D38): an empty amplicon FASTA when a primer is not found, and
// the COI module stops there for the sample.
def coi_region_command(meta, fasta, primers) {
    "coi_region.py --fasta ${fasta} --primers ${primers} --sample ${meta.id} --out-tsv ${meta.id}.coi_region.tsv --out-fasta ${meta.id}.coi_amplicon.fa"
}

process COI_REGION {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/coi_region.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { coi_region_command(meta, fasta, primers) }

    publishDir { "${params.outdir}/${meta.id}/coi" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta)
    path primers

    output:
    tuple val(meta), path("${meta.id}.coi_region.tsv"), path("${meta.id}.coi_amplicon.fa"), emit: region
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    printf 'feature\\tname\\tstart\\tend\\tstrand\\tmismatches\\tstatus\\n' > ${meta.id}.coi_region.tsv
    printf '>${meta.id}_mito\\nACGT\\n' > ${meta.id}.coi_amplicon.fa
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
