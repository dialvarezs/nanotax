process PROJECT_RANKS {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2f/2f040a9589a35b294bf7b6dc3d68d9f7f3a0f4cfb726493f3518486fee96e3a8/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_polars:528fc80eff80d263'}"

    input:
    tuple val(meta), path(assignment)

    output:
    tuple val(meta), path('[0-9]*.tsv', arity: '1..*'), emit: ranks
    tuple val(meta), path('residual.tsv'), emit: residual
    tuple val("${task.process}"), val('polars'), eval("python -c 'import polars; print(polars.__version__)'"), topic: versions, emit: versions_polars

    script:
    """
    project_ranks.py ${assignment}
    """

    stub:
    """
    printf 'taxon_id\\ttaxon\\n' > 1_domain.tsv
    printf 'rank\\tresolved_rank\\n' > residual.tsv
    """
}
