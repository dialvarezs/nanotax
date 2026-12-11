process DORADO_BASECALLER {
    label 'process_long'
    label 'process_gpu'

    container 'docker.io/nanoporetech/dorado:sha9809639e07a927bcc0f584dadd5e59674cf59f3f'
    // A closure: a plain string is read before typed params have their defaults
    clusterOptions { "--gres=gpu:${params.dorado_basecalling_gpus}" }

    input:
    tuple val(meta), path(pod5_dir)

    output:
    tuple val(meta), path("${prefix}_basecalled.ubam"), emit: reads
    tuple val(meta), path("${prefix}_sequencing_summary.txt"), emit: sequencing_summary
    tuple val("${task.process}"), val('dorado'), eval('dorado --version 2>&1'), topic: versions, emit: versions_dorado

    script:
    def args = task.ext.args ?: ''
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    dorado basecaller \\
        --recursive \\
        --device 'cuda:all' \\
        --trim adapters \\
        ${args} \\
        ${params.dorado_basecalling_model} \\
        ${pod5_dir} \\
    > ${prefix}_basecalled.ubam

    dorado summary ${prefix}_basecalled.ubam > ${prefix}_sequencing_summary.txt
    """

    stub:
    prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}_basecalled.ubam ${prefix}_sequencing_summary.txt
    """
}
