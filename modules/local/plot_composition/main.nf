process PLOT_COMPOSITION {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/77/778e597085ed9b9517c85722d70baa2e0ea4dea2d66075a8b2d69023fe771237/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_pandas_scipy:3dfa9839228921bd'}"

    input:
    tuple val(meta), path(assignment), path(projections)
    val factors

    output:
    tuple val(meta), path('figures'), emit: figures
    tuple val("${task.process}"), val('matplotlib'), eval("python -c 'import matplotlib; print(matplotlib.__version__)'"), topic: versions, emit: versions_matplotlib

    script:
    def factors_arg = factors ? "--factors '${factors.join(',')}'" : ''
    """
    plot_composition.py ${assignment} ${projections} ${factors_arg} --outdir figures
    """

    stub:
    """
    mkdir figures
    """
}
