process PROJECT_RANKS {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/77/778e597085ed9b9517c85722d70baa2e0ea4dea2d66075a8b2d69023fe771237/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_pandas_scipy:3dfa9839228921bd'}"

    input:
    tuple val(meta), path(assignment)

    output:
    tuple val(meta), path('projections'), emit: projections
    tuple val("${task.process}"), val('pandas'), eval("python -c 'import pandas; print(pandas.__version__)'"), topic: versions, emit: versions_pandas

    script:
    """
    project_ranks.py ${assignment} --outdir projections
    """

    stub:
    """
    mkdir projections
    printf 'rank\\tresolved_rank\\n' > projections/residual.tsv
    """
}
