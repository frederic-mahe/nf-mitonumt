// cmsearch (Infernal): MITOS2's tRNA covariance models (--mitos_refdata,
// ncRNA/trn*.cm) over the final mitogenome, in glocal mode (-g: the whole
// model is aligned), for the short-tRNA check (CUR-08, D39). The table is
// sorted: its row order would otherwise follow the threads (RPR-04).
def infernal_cmsearch_command(meta, fasta, refdata, cpus) {
    "cat ${refdata}/ncRNA/trn*.cm > trna.cm && cmsearch -g --max --cpu ${cpus} -o /dev/null --tblout /dev/stdout trna.cm ${fasta} | grep -v '^#' | LC_ALL=C sort > ${meta.id}.trna_cm.tbl"
}

process INFERNAL_CMSEARCH {
    tag "${meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/infernal_cmsearch.yml"
    container 'quay.io/biocontainers/infernal:1.1.5--pl5321h7b50bb2_4'
    ext command: { infernal_cmsearch_command(meta, fasta, refdata, task.cpus) }

    input:
    tuple val(meta), path(fasta)
    path refdata

    output:
    tuple val(meta), path("${meta.id}.trna_cm.tbl"), emit: table
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'infernal' "\$(cmsearch -h 2>&1 | grep -m 1 INFERNAL | awk '{print \$3}' || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.trna_cm.tbl
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'infernal' 'n/a' > versions.tsv
    """
}
