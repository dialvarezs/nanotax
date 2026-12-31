process DIVERSITY_INDICES {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8d/8dcfd6e53ecdeb6e02b792a711ec2b45367cea82cbaa016d89758116ff02e5ee/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_polars_scipy:f4d705871a40f72b'}"

    input:
    tuple val(meta), path(assignment), path(ranks, stageAs: 'projections/*')

    output:
    tuple val(meta), path('alpha.tsv'), emit: alpha
    tuple val(meta), path('[0-9]*.tsv', arity: '1..*'), emit: beta
    tuple val("${task.process}"), val('polars'), eval("python -c 'import polars; print(polars.__version__)'"), topic: versions, emit: versions_polars
    tuple val("${task.process}"), val('scipy'), eval("python -c 'import scipy; print(scipy.__version__)'"), topic: versions, emit: versions_scipy

    script:
    """
    diversity_indices.py ${assignment} projections
    """

    stub:
    """
    printf 'rank\\tsample\\tcoverage\\treads\\tobserved\\trarefied\\tshannon\\tsimpson\\tpielou\\n' > alpha.tsv
    touch 1_domain.tsv
    """
}
