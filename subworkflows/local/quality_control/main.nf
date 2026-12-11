include { CAT_FASTQ                             } from '../../../modules/nf-core/cat/fastq/main'
include { NANOQ as NANOQ_RAW                    } from '../../../modules/nf-core/nanoq/main'
include { NANOQ as NANOQ_FILTER                 } from '../../../modules/nf-core/nanoq/main'
include { SEQKIT_STATS                          } from '../../../modules/nf-core/seqkit/stats/main'
include { SEQKIT_STATS as SEQKIT_STATS_ANALYSED } from '../../../modules/nf-core/seqkit/stats/main'
include { SEQTK_SAMPLE                          } from '../../../modules/nf-core/seqtk/sample/main'

workflow QUALITY_CONTROL {
    take:
    ch_reads        // channel: [ val(meta), path(fastq) ]
    ch_markers      // channel: val(map of marker to amplicon geometry)
    subsample_reads // integer: reads to draw at random, 0 to keep all of them
    min_reads       // integer: depth below which a sample is excluded

    main:

    // Thresholds come from the marker and travel in meta, so changing a window reruns the filter
    def ch_to_filter = ch_reads
        .combine(ch_markers)
        .map { meta, fastq, markers ->
            [meta + markers[meta.marker].subMap('min_length', 'max_length', 'min_qscore'), fastq]
        }

    NANOQ_RAW(ch_reads, 'fastq.gz')
    NANOQ_FILTER(ch_to_filter, 'fastq.gz')

    // Filter each run apart, so a bad flowcell shows in the reports, then merge per library
    def ch_by_library = NANOQ_FILTER.out.reads
        .map { meta, fastq -> [libraryMeta(meta), fastq] }
        .groupTuple(sort: { fastq -> fastq.name })
        .branch { _meta, fastqs ->
            several: fastqs.size() > 1
            one: true
        }

    // CAT_FASTQ needs meta.single_end; it is set for this call only
    CAT_FASTQ(ch_by_library.several.map { meta, fastqs -> [meta + [single_end: true], fastqs] })

    def ch_merged = CAT_FASTQ.out.reads
        .map { meta, fastq -> [meta.subMap('id', 'sample', 'marker'), fastq] }
        .mix(ch_by_library.one.map { meta, fastqs -> [meta, fastqs.first()] })

    SEQKIT_STATS(ch_merged)

    // The depth floor judges reads before subsampling
    def ch_depth = ch_merged
        .map { meta, fastq -> [meta.id, meta, fastq] }
        .join(SEQKIT_STATS.out.stats.map { meta, stats -> [meta.id, stats] })
        .map { _id, meta, fastq, stats -> [meta, fastq, readsIn(stats)] }
        .branch { _meta, _fastq, depth ->
            deep_enough: depth >= min_reads
            too_shallow: true
        }

    def ch_kept = ch_depth.deep_enough
        .map { meta, fastq, _depth -> [meta, fastq] }
        .ifEmpty { error("No sample reached ${min_reads} reads after quality control. Check the length window in ${params.markers} against the amplicon you sequenced.") }

    // Abundance columns sum to the reads analysed, so the drawn reads are counted again
    def ch_qc_reads = ch_kept
    def ch_analysed = ch_depth.deep_enough.map { meta, _fastq, depth -> [meta.id, depth] }
    if (subsample_reads > 0) {
        SEQTK_SAMPLE(ch_kept.map { meta, fastq -> [meta, fastq, subsample_reads] })
        ch_qc_reads = SEQTK_SAMPLE.out.reads
        SEQKIT_STATS_ANALYSED(
            SEQTK_SAMPLE.out.reads.map { meta, fastq -> [meta + [id: "${meta.id}_subsampled"], fastq] }
        )
        ch_analysed = SEQKIT_STATS_ANALYSED.out.stats.map { meta, stats ->
            [meta.id.replaceAll(/_subsampled$/, ''), readsIn(stats)]
        }
    }

    ch_depth.too_shallow.subscribe { meta, _fastq, depth ->
        log.warn("${meta.sample} / ${meta.marker} kept ${depth} reads through quality control, under the ${min_reads} required, and is excluded.")
    }

    def ch_depth_report = ch_depth.deep_enough
        .map { meta, _fastq, depth -> [meta.id, meta, depth] }
        .join(ch_analysed)
        .map { _id, meta, depth, analysed -> "${meta.sample}\t${meta.marker}\t${depth}\t${analysed}\tyes\n" }
        .mix(ch_depth.too_shallow.map { meta, _fastq, depth -> "${meta.sample}\t${meta.marker}\t${depth}\t\tno\n" })

    def ch_reports = NANOQ_RAW.out.stats
        .mix(NANOQ_FILTER.out.stats, SEQKIT_STATS.out.stats)
        .mix(subsample_reads > 0 ? SEQKIT_STATS_ANALYSED.out.stats : channel.empty())
        .map { _meta, report -> report }

    emit:
    reads   = ch_qc_reads
    depth   = ch_depth_report
    reports = ch_reports
}

// seqkit writes no header for an empty file; that is a depth of zero
def readsIn(stats) {
    def rows = stats.text.trim() ? stats.splitCsv(sep: '\t', header: true) : []
    return rows ? rows.first().num_seqs as Integer : 0
}

def libraryMeta(meta) {
    return [
        id: "${meta.sample}_${meta.marker}".toString(),
        sample: meta.sample,
        marker: meta.marker,
    ]
}
