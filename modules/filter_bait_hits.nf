// Keep the nucleotide-bait hits that recruit a whole read (RCR-08): the
// read aligns over --bait_nucleotides_min_aligned_fraction of its length at
// --bait_nucleotides_min_identity. Reads carrying a short NUMT segment stay
// out (D18). Standard-library Python (bin/filter_bait_hits.py). The output
// keeps the minimap2 table's name, so MERGE_READ_IDS sees the same file.
def filter_bait_hits_command(meta, paf) {
    "filter_bait_hits.py --paf ${paf} --out ${meta.id}.baits.paf --min-aligned-fraction ${params.bait_nucleotides_min_aligned_fraction} --min-identity ${params.bait_nucleotides_min_identity}"
}

process FILTER_BAIT_HITS {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/filter_bait_hits.yml"
    container 'quay.io/biocontainers/python:3.12.12'
    ext command: { filter_bait_hits_command(meta, paf) }

    input:
    tuple val(meta), path(paf, stageAs: 'in/*')

    output:
    tuple val(meta), path("${meta.id}.baits.paf"), emit: paf
    path 'versions.tsv', emit: versions

    script:
    """
    ${task.ext.command}
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """

    stub:
    """
    # stub of: ${task.ext.command}
    touch ${meta.id}.baits.paf
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' 'n/a' > versions.tsv
    """
}
