include { SAMTOOLS_VIEW as BASECALL_FILTER     } from '../../../modules/nf-core/samtools/view/main'
include { PIGZ_COMPRESS as COMPRESS_CLASSIFIED } from '../../../modules/nf-core/pigz/compress/main'

include { DORADO_BASECALLER                    } from '../../../modules/local/dorado/basecaller/main'
include { DORADO_DEMUX                         } from '../../../modules/local/dorado/demux/main'


workflow BASECALLING {
    take:
    ch_pod5_dir   // channel: [ val(meta), path(pod5_dir) ]
    ch_barcodes   // channel: [ val(meta), val(barcode) ]
    barcoding_kit // string: dorado barcoding kit name
    qscore_filter // integer: quality floor before demultiplexing, 0 to leave it to the marker

    main:
    DORADO_BASECALLER(ch_pod5_dir)

    // Off by default: the marker's own window filters later, once the marker is known
    def ch_to_demux = DORADO_BASECALLER.out.reads
    if (qscore_filter > 0) {
        BASECALL_FILTER(
            DORADO_BASECALLER.out.reads.map { meta, reads -> [meta, reads, []] },
            [[:], [], []],
            [[:], []],
            [[:], []],
            [],
        )
        ch_to_demux = BASECALL_FILTER.out.bam
    }

    def ch_sample_sheet = ch_barcodes
        .collectFile(name: 'sample_sheet.csv', keepHeader: true, sort: true) { meta, barcode ->
            "alias,barcode,kit,experiment_id,position_id\n${meta.id},${barcode},${barcoding_kit},,\n"
        }
        .first()

    DORADO_DEMUX(ch_to_demux, ch_sample_sheet, barcoding_kit)

    // Dorado names each directory after its alias (meta.id); remainder keeps empty barcodes to report them
    def ch_matched = DORADO_DEMUX.out.classified
        .flatMap { _meta, fastqs -> fastqs.collect { fastq -> [fastq.parent.name, fastq] } }
        .join(ch_barcodes.map { meta, barcode -> [meta.id, meta, barcode] }, remainder: true, failOnDuplicate: true)
        // A file under no barcode comes out as [alias, fastq, null], one element short
        .filter { row -> row[2] != null }
        .branch { _id, fastq, _meta, _barcode ->
            demultiplexed: fastq != null
            empty: true
        }

    ch_matched.empty.subscribe { _id, _fastq, meta, barcode ->
        log.warn("${barcode} carried no reads for ${meta.sample} / ${meta.marker}; the sample leaves the run here.")
    }

    COMPRESS_CLASSIFIED(ch_matched.demultiplexed.map { _id, fastq, meta, _barcode -> [meta, fastq] })

    emit:
    reads = COMPRESS_CLASSIFIED.out.archive
}
