// MITOS2: annotate the final mitogenome.
//
// Genetic code from the samplesheet (SS-07). --mitos_refdata is the
// reference set directory (e.g. .../refseq89m): -R is its parent, -r its
// name. Kept in its own environment: its pins clash with the rest (ENV-02).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// mitos2_annotate_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def mitos2_annotate_command(meta, fasta, refdata) {
    "mkdir -p mitos_out && runmitos -i ${fasta} -c ${meta.genetic_code} -o mitos_out -R . -r ${refdata}"
}

process MITOS2_ANNOTATE {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/mitos2_annotate.yml"
    container 'quay.io/biocontainers/mitos:2.1.10--pyhdfd78af_0'

    // Published as <outdir>/<sample>/annotation/mitos2/ (ANN-01), beside
    // tRNAscan-SE's annotation/trnascan/ (ANN-02).
    publishDir { "${params.outdir}/${meta.id}/annotation" }, mode: params.publish_mode,
               saveAs: { name -> name == 'versions.tsv' ? null : (name == 'annotation' ? 'mitos2' : name) }

    input:
    tuple val(meta), path(fasta)
    path refdata

    output:
    tuple val(meta), path("annotation"), emit: annotation
    path 'versions.tsv', emit: versions

    script:
    def command = mitos2_annotate_command(meta, fasta, refdata)
    """
    ${command}
    mv mitos_out annotation
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'mitos' "\$(runmitos --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = mitos2_annotate_command(meta, fasta, refdata)
    """
    # stub of: ${command}
    mkdir annotation
    touch annotation/result.bed annotation/result.gff annotation/result.fas
    echo '${command}' > annotation/stub_command.txt
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'mitos' 'n/a' > versions.tsv
    """
}
