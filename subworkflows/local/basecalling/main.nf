include { DORADO_BASECALLER } from '../../../modules/local/dorado/basecaller/main'

workflow BASECALLING {
    take:
    ch_pod5_dir   // channel: [ val(meta), path(pod5_dir) ]
    ch_barcodes   // channel: [ val(meta), val(barcode) ]
    barcoding_kit // string: dorado barcoding kit name
    qscore_filter // integer: quality floor, 0 to leave it to the marker

    main:
    // Barcodes are matched to samples here, not by dorado, so editing the samplesheet does not rerun basecalling
    DORADO_BASECALLER(ch_pod5_dir, barcoding_kit, qscore_filter)

    def ch_matched = ch_barcodes
        .map { meta, barcode -> [barcode, meta] }
        .join(DORADO_BASECALLER.out.reads.flatMap { _meta, fastqs -> fastqs.collect { fastq -> [fastq.simpleName, fastq] } }, remainder: true)
        .branch { _barcode, meta, fastq ->
            found: meta && fastq
            empty: meta
        }

    ch_matched.empty.subscribe { barcode, meta, _fastq ->
        log.warn("${barcode} carried no reads for ${meta.sample} / ${meta.marker}; the sample leaves the run here.")
    }

    emit:
    reads = ch_matched.found.map { _barcode, meta, fastq -> [meta, fastq] }
}
