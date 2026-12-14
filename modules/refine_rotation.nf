// Move the start of the rotated mitogenome onto the cox1 start of its
// MITOS2 annotation (FIN-04), when it is at most --rotation_max_shift bp
// away. A sequence left unrotated (FIN-03) is copied unchanged.
//
// Standard-library Python (bin/refine_rotation.py) and no external tool:
// exempt from the stub requirement (STB-01).

process REFINE_ROTATION {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/envs/refine_rotation.yml"
    container 'quay.io/biocontainers/python:3.12.12'

    input:
    tuple val(meta), path(fasta, stageAs: 'input/*'), path(annotation)

    output:
    tuple val(meta), path("${meta.id}.refined.fasta"), emit: refined
    path 'versions.tsv', emit: versions

    script:
    """
    refine_rotation.py --fasta ${fasta} --bed ${annotation}/result.bed --max-shift ${params.rotation_max_shift} --code ${meta.genetic_code} > ${meta.id}.refined.fasta
    printf '%s\\t%s\\t%s\\n' '${task.process}' 'python' "\$(python3 --version 2>&1 | head -n 1 || true)" > versions.tsv
    """
}
