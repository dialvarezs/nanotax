include { CAT_FASTQ             } from '../../../modules/nf-core/cat/fastq/main'
include { FASTQC                } from '../../../modules/nf-core/fastqc/main'
include { NANOQ as NANOQ_FILTER } from '../../../modules/nf-core/nanoq/main'
include { SEQKIT_STATS          } from '../../../modules/nf-core/seqkit/stats/main'
include { SEQTK_SAMPLE          } from '../../../modules/nf-core/seqtk/sample/main'

workflow QUALITY_CONTROL {
    take:
    ch_reads // channel: [ val(meta), path(fastq) ]
    ch_markers // channel: val(map of marker to amplicon geometry)
    subsample_reads // integer: reads to draw at random, 0 to keep all of them
    min_reads // integer: depth below which a sample is excluded

    main:

    // Filter thresholds come from the marker rather than from global parameters, and they
    // travel in meta because changing a marker's window has to invalidate the filtering.
    def ch_to_filter = ch_reads
        .combine(ch_markers)
        .map { meta, fastq, markers ->
            [meta + markers[meta.marker].subMap('min_length', 'max_length', 'min_qscore'), fastq]
        }

    FASTQC(ch_reads)
    NANOQ_FILTER(ch_to_filter, 'fastq.gz')

    // Runs of one library are filtered apart, so that a bad flowcell stays visible in the
    // reports, and only then merged: a Sample is a specimen and appears once downstream.
    // The group is sorted so that its hash does not depend on the order files arrived in.
    def ch_by_library = NANOQ_FILTER.out.reads
        .map { meta, fastq -> [libraryMeta(meta), fastq] }
        .groupTuple(sort: { fastq -> fastq.name })
        .branch { _meta, fastqs ->
            several: fastqs.size() > 1
            one: true
        }

    // CAT_FASTQ reads meta.single_end to decide whether it is merging pairs; the flag is
    // set for that call alone and does not travel on.
    CAT_FASTQ(ch_by_library.several.map { meta, fastqs -> [meta + [single_end: true], fastqs] })

    def ch_merged = CAT_FASTQ.out.reads
        .map { meta, fastq -> [meta.subMap('id', 'sample', 'marker'), fastq] }
        .mix(ch_by_library.one.map { meta, fastqs -> [meta, fastqs.first()] })

    // Counted with seqkit rather than a second nanoq pass, which would have written a copy
    // of every merged file just to report on it.
    SEQKIT_STATS(ch_merged)

    // Depth is counted on everything that survived filtering, before any subsampling:
    // subsampling bounds compute and must not be mistaken for the sample being shallow.
    // Joined on the identity rather than the whole meta map, per ADR 0007: the two sides
    // agree today, and a join on the map is what silently yields nothing when they stop.
    def ch_depth = ch_merged
        .map { meta, fastq -> [meta.id, meta, fastq] }
        .join(SEQKIT_STATS.out.stats.map { meta, stats -> [meta.id, stats] })
        .map { _id, meta, fastq, stats ->
            // A library the window emptied gets no data row at all, not a row reading zero
            def rows = stats.splitCsv(sep: '\t', header: true)
            [meta, fastq, rows ? rows.first().num_seqs as Integer : 0]
        }
        .branch { _meta, _fastq, depth ->
            deep_enough: depth >= min_reads
            too_shallow: true
        }

    def ch_kept = ch_depth.deep_enough
        .map { meta, fastq, _depth -> [meta, fastq] }
        .ifEmpty { error("No sample reached ${min_reads} reads after quality control. Check the length window in ${params.markers} against the amplicon you sequenced.") }

    // Subsampling bounds compute and nothing else. It draws at random, unlike the Filtlong
    // pass this replaces, which weighted purely on quality and so biased composition
    // toward whichever taxa happened to sequence cleanly.
    def ch_qc_reads = ch_kept
    if (subsample_reads > 0) {
        SEQTK_SAMPLE(ch_kept.map { meta, fastq -> [meta, fastq, subsample_reads] })
        ch_qc_reads = SEQTK_SAMPLE.out.reads
    }

    ch_depth.too_shallow.subscribe { meta, _fastq, depth ->
        log.warn("${meta.sample} / ${meta.marker} kept ${depth} reads through quality control, under the ${min_reads} required, and is excluded.")
    }

    // Every sample's depth, not only the excluded ones: the reader needs to see how close
    // to the floor the ones that survived were.
    def ch_depth_report = ch_depth.deep_enough
        .map { meta, _fastq, depth -> "${meta.sample}\t${meta.marker}\t${depth}\tyes\n" }
        .mix(ch_depth.too_shallow.map { meta, _fastq, depth -> "${meta.sample}\t${meta.marker}\t${depth}\tno\n" })

    def ch_reports = FASTQC.out.zip
        .mix(FASTQC.out.html, NANOQ_FILTER.out.stats, SEQKIT_STATS.out.stats)
        .map { _meta, report -> report }

    emit:
    reads   = ch_qc_reads
    depth   = ch_depth_report
    reports = ch_reports
}

//
// A library is a specimen and a marker; the run it was sequenced in is spent by now.
//
def libraryMeta(meta) {
    return [
        id: "${meta.sample}_${meta.marker}".toString(),
        sample: meta.sample,
        marker: meta.marker,
    ]
}
