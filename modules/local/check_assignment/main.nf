process CHECK_ASSIGNMENT {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/55/556de274e44ba4d47ff903259494c0694133c9da844ff59ff13b1b3ea6cce267/data'
        : 'community.wave.seqera.io/library/python:3.14--b68ef4fd08d59ba1'}"

    input:
    tuple val(meta), path(assignment)
    path depths

    output:
    tuple val(meta), path(assignment), emit: assignment

    when:
    task.ext.when == null || task.ext.when

    script:
    // Run on every assignment of every run, not only in the test suite: four assigners will
    // eventually write this shape, and a divergence should stop the run that produced it
    // rather than be found later by whoever reads the tables.
    """
    check_assignment.py ${assignment} --depths ${depths}
    """

    stub:
    """
    echo "not checked in a stub run"
    """
}
