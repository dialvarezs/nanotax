process EXTRACT_LINEAGES {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/7a/7a2480337656c85d7e226ee6809fffd83cbc6eada75b298d5fc87b2406fa5282/data'
        : 'community.wave.seqera.io/library/python:3.15.3--375e9a1b95d21a1b'}"

    input:
    tuple val(meta), path(taxdump), path(mapping)

    output:
    tuple val(meta), path('lineages.tsv'), emit: lineages
    tuple val("${task.process}"), val('python'), eval("python --version | sed 's/Python //'"), topic: versions, emit: versions_python

    script:
    """
    extract_lineages.py \\
        --taxdump ${taxdump} \\
        --mapping ${mapping} \\
        --output lineages.tsv
    """

    stub:
    """
    printf 'taxon_id\\tparent_id\\trank\\ttaxon\\n' > lineages.tsv
    """
}
