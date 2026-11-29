// DIAMOND: index the bait proteins once per run (RCR-01, FIN-01).
//
// The bait set is --bait_proteins (default: the shipped Hymenoptera set,
// assets/baits/, decision D06). The command line is built by
// diamond_makedb_command(), shared by script: and stub:.

def diamond_makedb_command(faa, cpus) {
    "diamond makedb --in ${faa} -d baits --threads ${cpus}"
}

process DIAMOND_MAKEDB {
    tag "${faa.name}"
    label 'process_low'

    conda "${moduleDir}/envs/diamond_makedb.yml"
    container 'quay.io/biocontainers/diamond:2.2.9--he361c42_0'

    input:
    path faa

    output:
    path 'baits.dmnd', emit: db
    path 'versions.tsv', emit: versions

    script:
    def command = diamond_makedb_command(faa, task.cpus)
    """
    ${command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'diamond' "\$(diamond version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    def command = diamond_makedb_command(faa, task.cpus)
    """
    # stub of: ${command}
    touch baits.dmnd
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'diamond' 'n/a' > versions.tsv
    """
}
