process PLOT_COMPOSITION {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8d/8dcfd6e53ecdeb6e02b792a711ec2b45367cea82cbaa016d89758116ff02e5ee/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_polars_scipy:f4d705871a40f72b'}"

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
