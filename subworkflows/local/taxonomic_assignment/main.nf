include { EMU_ABUNDANCE        } from '../../../modules/nf-core/emu/abundance/main'
include { MMSEQS_EASYSEARCH    } from '../../../modules/nf-core/mmseqs/easysearch/main'

include { CHECK_ASSIGNMENT     } from '../../../modules/local/check_assignment/main'
include { STANDARDISE_EMU      } from '../../../modules/local/standardise_emu/main'
include { STANDARDISE_MMSEQS2  } from '../../../modules/local/standardise_mmseqs2/main'

workflow TAXONOMIC_ASSIGNMENT {
    take:
    ch_reads // channel: [ val(meta), path(fastq) ]
    ch_references // channel: [ val(row), path(db), path(manifest), path(lineages) ]
    ch_depths // channel: path(depth.tsv)
    ch_metadata // channel: path(metadata) or an empty list
    min_identity // float:   identity floor for an alignment to be considered
    bitscore_margin // float: how far below the best bitscore a hit still counts

    main:

    def ch_mmseqs = ch_references.filter { row, _db, _manifest, _lineages -> row.assigner == 'mmseqs2' }

    // Standardisation writes a lineage with an identifier at every rank, and no MMseqs2
    // output carries one, so the reference has to. Said here rather than letting the task
    // fail on a missing argument.
    ch_mmseqs.filter { _row, _db, _manifest, lineages -> !lineages }.subscribe { row, _db, _m, _l ->
        error(
            "The reference behind '${row.assignment}' carries no lineages.tsv, so there is nothing to build a taxonomy from. " +
            "A reference built by this pipeline has one; a cached or hand-supplied one from before it did needs rebuilding."
        )
    }

    // The cross product of a marker's samples with the plan rows serving it, joined on the
    // marker rather than paired by position — which is what made the previous call run
    // exactly once however many samples there were. See ADR 0007.
    def ch_searches = ch_reads
        .map { meta, fastq -> [meta.marker, meta, fastq] }
        .combine(
            ch_mmseqs.map { row, db, manifest, lineages -> [row.marker, row, db, manifest, lineages] },
            by: 0,
        )
        .multiMap { _marker, meta, fastq, row, db, _manifest, _lineages ->
            def assigned = meta + [
                id: "${meta.id}__${row.assignment}".toString(),
                assignment: row.assignment,
                assigner: row.assigner,
            ]
            reads: [assigned, fastq]
            db: [assigned, db]
        }

    MMSEQS_EASYSEARCH(ch_searches.reads, ch_searches.db)

    // Back to one task per assignment, holding every sample of it. Sorted so that the group
    // hashes the same way twice and -resume survives.
    // Keyed by marker as well as assignment: one plan row expands to every marker serving
    // its gene under the same name, and those are separate assignments that publish to
    // separate directories. Grouping on the name alone would pool two markers' reads.
    def ch_by_assignment = MMSEQS_EASYSEARCH.out.tsv
        .map { meta, tsv -> [[meta.marker, meta.assignment], tsv] }
        .groupTuple(sort: true)
        .join(
            ch_mmseqs.map { row, _db, manifest, lineages -> [[row.marker, row.assignment], row, manifest, lineages] }
        )
        .map { _key, hits, row, manifest, lineages ->
            [assignmentMeta(row), hits, lineages, manifest]
        }

    STANDARDISE_MMSEQS2(ch_by_assignment, ch_depths, ch_metadata, min_identity, bitscore_margin)

    //
    // EMU, which ships its databases prebuilt and reads them directly
    //
    def ch_emu = ch_references.filter { row, _db, _manifest, _lineages -> row.assigner == 'emu' }

    def ch_emu_searches = ch_reads
        .map { meta, fastq -> [meta.marker, meta, fastq] }
        .combine(ch_emu.map { row, db, manifest, _lineages -> [row.marker, row, db, manifest] }, by: 0)
        .multiMap { _marker, meta, fastq, row, db, _manifest ->
            def assigned = meta + [
                id: "${meta.id}__${row.assignment}".toString(),
                assignment: row.assignment,
                assigner: row.assigner,
            ]
            reads: [assigned, fastq]
            db: db
        }

    EMU_ABUNDANCE(ch_emu_searches.reads, ch_emu_searches.db)

    def ch_emu_by_assignment = EMU_ABUNDANCE.out.report
        .map { meta, report -> [[meta.marker, meta.assignment], report] }
        .groupTuple(sort: true)
        .join(ch_emu.map { row, _db, manifest, _lineages -> [[row.marker, row.assignment], row, manifest] })
        .map { _key, reports, row, manifest -> [assignmentMeta(row), reports, manifest] }

    STANDARDISE_EMU(ch_emu_by_assignment, ch_depths, ch_metadata)

    // One check, whichever assigner wrote it: that is the point of there being a contract
    CHECK_ASSIGNMENT(
        STANDARDISE_MMSEQS2.out.assignment.mix(STANDARDISE_EMU.out.assignment),
        ch_depths,
    )

    emit:
    assignments = CHECK_ASSIGNMENT.out.assignment
}

//
// What standardisation needs to know about the assignment it is writing. The rank ladder
// and the scheme come from the reference, because they are properties of the taxonomy the
// identifiers belong to rather than of the tool that searched it.
//
def assignmentMeta(row) {
    return [
        id: row.assignment,
        assignment: row.assignment,
        assigner: row.assigner,
        marker: row.marker,
        gene: row.gene,
        scheme: row.reference.scheme,
        ladder: row.ladder,
    ]
}
