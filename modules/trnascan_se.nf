// tRNAscan-SE 2 in organellar mode (-O): the second opinion on the tRNAs
// MITOS2 calls (ANN-02, Magnan proposal §4.4). Published in
// <outdir>/<sample>/annotation/trnascan/.
//
// The command line is built by trnascan_se_command(), shared by script:
// and stub:.

def trnascan_se_command(meta, fasta, cpus) {
    "tRNAscan-SE -O -q --thread ${cpus} -o ${meta.id}.trnascan.txt -f ${meta.id}.trnascan.ss ${fasta}"
}

process TRNASCAN_SE {
    tag "${meta.id}"
    label 'process_low'

    conda "${moduleDir}/envs/trnascan_se.yml"
    container 'quay.io/biocontainers/trnascan-se:2.0.13--pl5321hab16a5f_0'

    publishDir { "${params.outdir}/${meta.id}/annotation/trnascan" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : name }

    input:
    tuple val(meta), path(fasta)

    output:
    tuple val(meta), path("${meta.id}.trnascan.txt"), path("${meta.id}.trnascan.ss"), emit: trnas
    path 'versions.tsv', emit: versions

    script:
    def command = trnascan_se_command(meta, fasta, task.cpus)
    """
    ${command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'trnascan-se' "\$(tRNAscan-SE -h 2>&1 | grep -m 1 -o 'tRNAscan-SE [0-9.]*' || true)" > versions.tsv
    """

    stub:
    def command = trnascan_se_command(meta, fasta, task.cpus)
    """
    # stub of: ${command}
    touch ${meta.id}.trnascan.txt ${meta.id}.trnascan.ss
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'trnascan-se' 'n/a' > versions.tsv
    """
}
