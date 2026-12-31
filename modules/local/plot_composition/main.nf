process PLOT_COMPOSITION {
    tag "${meta.assignment}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
        ? 'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/2f/2f040a9589a35b294bf7b6dc3d68d9f7f3a0f4cfb726493f3518486fee96e3a8/data'
        : 'community.wave.seqera.io/library/python_matplotlib-base_polars:528fc80eff80d263'}"

    input:
    tuple val(meta), path(assignment), path(ranks, stageAs: 'projections/*'), path(residual)
    val factors

    output:
    tuple val(meta), path('*.pdf', arity: '1..*'), emit: figures
    tuple val("${task.process}"), val('matplotlib'), eval("python -c 'import matplotlib; print(matplotlib.__version__)'"), topic: versions, emit: versions_matplotlib

    script:
    def factors_arg = factors ? "--factors '${factors.join(',')}'" : ''
    """
    plot_composition.py ${assignment} projections ${residual} ${factors_arg}
    """

    stub:
    """
    touch ${meta.assignment}_1_domain.pdf
    """
}
