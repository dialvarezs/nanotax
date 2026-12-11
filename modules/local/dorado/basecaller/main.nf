process DORADO_BASECALLER {
    label 'process_long'
    label 'process_gpu'

    container 'ghcr.io/dialvarezs/containers/dorado:1.2.0'
    // A closure, so it is resolved when the task is submitted. A directive given a plain
    // string is evaluated as the process is defined, which is before the typed params block
    // has supplied its defaults — the parameter reads as undefined and a run that never
    // passed --dorado_basecalling_gpus asks SLURM for `--gres=gpu:null`.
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
