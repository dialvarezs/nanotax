process DIVERSITY {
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
    tuple val(meta), path('diversity'), emit: diversity
    tuple val("${task.process}"), val('polars'), eval("python -c 'import polars; print(polars.__version__)'"), topic: versions, emit: versions_polars
    tuple val("${task.process}"), val('scipy'), eval("python -c 'import scipy; print(scipy.__version__)'"), topic: versions, emit: versions_scipy

    script:
    def factors_arg = factors ? "--factors '${factors.join(',')}'" : ''
    """
    diversity.py ${assignment} ${projections} ${factors_arg} --outdir diversity
    """

    stub:
    """
    mkdir -p diversity/beta diversity/rarefaction
    printf 'rank\\tsample\\tcoverage\\treads\\tobserved\\trarefied\\tshannon\\tsimpson\\tpielou\\n' > diversity/alpha.tsv
    """
}
