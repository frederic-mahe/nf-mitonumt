// Autocycler: combine the assemblies of one sample into a consensus.
//
// compress -> cluster -> trim/resolve each passing cluster -> combine,
// all subcommands of one tool.
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// autocycler_consensus_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def autocycler_consensus_command(meta) {
    "autocycler compress -i assemblies -a autocycler_out && autocycler cluster -a autocycler_out && for c in autocycler_out/clustering/qc_pass/cluster_* ; do autocycler trim -c \$c && autocycler resolve -c \$c ; done && autocycler combine -a autocycler_out -i autocycler_out/clustering/qc_pass/cluster_*/5_final.gfa"
}

// Empty assemblies are dropped upstream (subworkflows/assemble.nf); fewer
// than 2 left fails the sample here (ASM-04), in script: and stub: alike.
def autocycler_input_check(meta) {
    "mkdir -p assemblies && n=\$(find assemblies -mindepth 1 -maxdepth 1 | wc -l) && { [ \"\$n\" -ge 2 ] || { echo \"ERROR: ${meta.id}: non-empty assemblies: \$n, at least 2 needed (ASM-04)\" >&2 ; exit 1 ; } ; }"
}

process AUTOCYCLER_CONSENSUS {
    tag "${meta.id}"
    label 'mapper'

    conda "${moduleDir}/envs/autocycler_consensus.yml"
    container 'quay.io/biocontainers/autocycler:0.8.1--h79ce301_0'

    input:
    tuple val(meta), path(assemblies, stageAs: 'assemblies/*')

    output:
    tuple val(meta), path("${meta.id}.draft.fasta"), emit: draft
    path 'versions.tsv', emit: versions

    script:
    def command = autocycler_consensus_command(meta)
    def check = autocycler_input_check(meta)
    """
    ${check}
    ${command}
    cp autocycler_out/consensus_assembly.fasta ${meta.id}.draft.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'autocycler' "\$(autocycler --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = autocycler_consensus_command(meta)
    def check = autocycler_input_check(meta)
    """
    ${check}
    # stub of: ${command}
    printf '>%s\\nACGT\\n' '${meta.id}.draft' > ${meta.id}.draft.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'autocycler' 'n/a' > versions.tsv
    """
}
