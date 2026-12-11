process DORADO_BASECALLER {
    label 'process_long'
    label 'process_gpu'

    container 'docker.io/nanoporetech/dorado:sha9809639e07a927bcc0f584dadd5e59674cf59f3f' // v2.1.1
    clusterOptions { "--gres=gpu:${params.dorado_basecalling_gpus}" }

    input:
    tuple val(meta), path(pod5_dir)
    val kit_name
    val min_qscore

    output:
    tuple val(meta), path('barcode*.fastq.gz', arity: '1..*'), emit: reads, optional: true
    tuple val("${task.process}"), val('dorado'), eval('dorado --version 2>&1'), topic: versions, emit: versions_dorado

    script:
    def args = task.ext.args ?: ''
    """
    dorado basecaller \\
        --recursive \\
        --device 'cuda:all' \\
        --kit-name ${kit_name} \\
        --min-qscore ${min_qscore} \\
        --emit-fastq \\
        --output-dir basecalled \\
        ${args} \\
        ${params.dorado_basecalling_model} \\
        ${pod5_dir}

    # dorado may split a barcode across several files
    find basecalled -type d -path '*/fastq_pass/barcode*' | while read dir; do
        cat \$dir/*.fastq | gzip -n >> \$(basename \$dir).fastq.gz
    done
    """

    stub:
    """
    echo "@r" | gzip -n > barcode01.fastq.gz
    echo "@r" | gzip -n > barcode06.fastq.gz
    """
}
