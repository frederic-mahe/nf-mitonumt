// Rotate the polished mitogenome so that cox1 starts at position 1 on the
// forward strand (FIN-01), from the DIAMOND hits of the sequence on the
// bait proteins. With no cox1 hit, the sequence is left as it is and its
// header says rotated=no (FIN-03; the workflow logs a warning).
//
// Standard-library Python (bin/rotate_mitogenome.py) and no external
// tool: exempt from the stub requirement (STB-01).

process ROTATE_MITOGENOME {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/rotate_mitogenome.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(hits)

    output:
    tuple val(meta), path("${meta.id}.rotated.fasta"), emit: rotated
    path 'versions.tsv', emit: versions

    script:
    """
    rotate_mitogenome.py --fasta ${fasta} --hits ${hits} --name ${meta.id} \\
        > ${meta.id}.rotated.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """
}
