include { SAMTOOLS_VIEW as BASECALL_FILTER     } from '../../../modules/nf-core/samtools/view/main'
include { PIGZ_COMPRESS as COMPRESS_CLASSIFIED } from '../../../modules/nf-core/pigz/compress/main'

include { DORADO_BASECALLER                    } from '../../../modules/local/dorado/basecaller/main'
include { DORADO_DEMUX                         } from '../../../modules/local/dorado/demux/main'


workflow BASECALLING {
    take:
    ch_pod5_dir // channel: [ val(meta), path(pod5_dir) ]
    ch_barcodes // channel: [ val(meta), val(barcode) ]
    barcoding_kit // string: dorado barcoding kit name
    qscore_filter // integer: quality floor before demultiplexing, 0 to leave it to the marker

    main:
    DORADO_BASECALLER(ch_pod5_dir)

    // A quality floor here applies before anyone knows which marker a read belongs to, so
    // it is off by default and the marker's own window does the filtering. When it is
    // asked for, the reads are rewritten; when it is not, they go to demultiplexing as
    // they came out. No index is requested: these reads are not aligned to anything.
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

    // Sorted so that the sheet, and therefore the demultiplexing task, hashes the same way
    // twice regardless of the order the samplesheet rows arrived in.
    def ch_sample_sheet = ch_barcodes
        .collectFile(name: 'sample_sheet.csv', keepHeader: true, sort: true) { meta, barcode ->
            "alias,barcode,kit,experiment_id,position_id\n${meta.id},${barcode},${barcoding_kit},,\n"
        }
        .first()

    // Demultiplexing reads the quality-filtered reads, not the raw basecaller output: the
    // filter used to be computed and then dropped on the floor.
    DORADO_DEMUX(ch_to_demux, ch_sample_sheet, barcoding_kit)

    // Dorado names each output directory after the alias it was given, which is meta.id.
    // Kept with remainder so a barcode that demultiplexed to nothing is said out loud
    // rather than quietly leaving the run. Reads under no alias (unclassified) match no
    // barcode and are dropped; two files under one alias fail rather than lose one.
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
