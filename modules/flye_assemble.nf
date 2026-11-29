// Flye: assemble one read set.
//
// Read type from the platform entry (read_type_args.flye); --deterministic
// unless --flye_deterministic false (RPR-03).
//
// M0: the script: block is a draft (Magnan proposal §4 / §11.2) that no
// test runs yet; it is exercised for real from M1. The M0 suite
// runs the stub:, which records the same command line, built by
// flye_command()
// so the two cannot drift (RPR-02 reads it in .command.sh).
def flye_command(meta, reads, cpus) {
    def mode = meta.read_type_args.flye ?: '--nano-hq'
    def deterministic = "${params.flye_deterministic}" == 'true' ? ' --deterministic' : ''
    "flye ${mode} ${reads} --genome-size 18k --out-dir flye_out --threads ${cpus}${deterministic}"
}

// Flye records circularity in assembly_info.txt (column 4, Y/N), not in
// the FASTA: circular contigs get circular=true in their header, as
// Autocycler's Flye helper writes it, so the mito-contig selection (ASM-02)
// sees it (ASM-06). Shared by script: and stub:.
def flye_mark_circular(meta) {
    "awk 'NR == FNR { if (\$4 == \"Y\") c[\$1] = 1 ; next } /^>/ { n = substr(\$1, 2) ; if (n in c) \$0 = \$0 \" circular=true\" } 1' flye_out/assembly_info.txt flye_out/assembly.fasta > ${meta.id}.${meta.subset}.flye.fasta"
}

process FLYE_ASSEMBLE {
    tag "${meta.id}:${meta.subset}"
    label 'assembler'

    conda "${moduleDir}/envs/flye_assemble.yml"
    container 'quay.io/biocontainers/flye:2.9.7--py311h93bbee8_0'

    input:
    tuple val(meta), path(reads)

    output:
    tuple val(meta), path("${meta.id}.${meta.subset}.flye.fasta"), emit: assembly
    path 'versions.tsv', emit: versions

    script:
    def command = flye_command(meta, reads, task.cpus)
    """
    ${command}
    ${flye_mark_circular(meta)}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'flye' "\$(flye --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = flye_command(meta, reads, task.cpus)
    """
    # stub of: ${command}
    mkdir -p flye_out
    printf '>contig_1\\nACGT\\n' > flye_out/assembly.fasta
    printf '#seq_name\\tlength\\tcov.\\tcirc.\\n' > flye_out/assembly_info.txt
    printf 'contig_1\\t4\\t30\\tY\\tN\\t1\\t*\\t1\\n' >> flye_out/assembly_info.txt
    ${flye_mark_circular(meta)}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'flye' 'n/a' > versions.tsv
    """
}
