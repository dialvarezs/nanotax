process TEST_COVERAGE {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/8d/8dcfd6e53ecdeb6e02b792a711ec2b45367cea82cbaa016d89758116ff02e5ee/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_polars_scipy:f4d705871a40f72b'}"

    input:
    tuple val(meta), path(assignment)
    val factors

    output:
    tuple val(meta), path('coverage_by_factor.tsv'), emit: report
    tuple val("${task.process}"), val('scipy'), eval("python -c 'import scipy; print(scipy.__version__)'"), topic: versions, emit: versions_scipy

    script:
    """
    test_coverage.py ${assignment} --factors '${factors.join(',')}' --output coverage_by_factor.tsv
    """

    stub:
    """
    printf 'factor\\trank\\tsamples\\tmean_coverage\\tstatus\\tp_value\\tp_adjusted\\n' > coverage_by_factor.tsv
    """
}
