process TEST_COVERAGE {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/77/778e597085ed9b9517c85722d70baa2e0ea4dea2d66075a8b2d69023fe771237/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_pandas_scipy:3dfa9839228921bd'}"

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
