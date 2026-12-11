process DORADO_DEMUX {
    label 'process_medium'

    container 'ghcr.io/dialvarezs/containers/dorado:1.2.0'

    input:
    tuple val(meta), path(basecalled_reads)
    path sample_sheet
    val kit_name

    output:
    // Unclassified reads come out too; the caller drops them by their directory name.
    // Optional, so a run where no barcode carried reads reaches the caller's warning.
    tuple val(meta), path('demultiplexed/**/*.fastq'), emit: classified, optional: true
    tuple val("${task.process}"), val('dorado'), eval('dorado --version 2>&1'), topic: versions, emit: versions_dorado

    script:
    def args = task.ext.args ?: ''
    def sample_sheet_arg = sample_sheet ? "--sample-sheet ${sample_sheet}" : ""
    """
    dorado demux \\
        --output-dir demultiplexed \\
        --emit-fastq \\
        --threads ${task.cpus} \\
        --kit-name ${kit_name} \\
        ${sample_sheet_arg} \\
        ${basecalled_reads} \\
        ${args}
    """

    stub:
    // One file per alias in the sample sheet, plus the unclassified reads, as dorado lays them out
    """
    for alias in \$(tail -n +2 ${sample_sheet} | cut -d, -f1) unclassified; do
        mkdir -p demultiplexed/\$alias
        echo "@r\$alias" > demultiplexed/\$alias/reads_\$alias.fastq
    done
    """
}
