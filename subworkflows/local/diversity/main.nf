include { DIVERSITY_INDICES } from '../../../modules/local/diversity_indices/main'
include { RAREFACTION       } from '../../../modules/local/rarefaction/main'

workflow DIVERSITY {
    take:
    ch_assignments // channel: [ val(meta), path(assignment) ]
    ch_ranks       // channel: [ val(meta), [ path(tsv) ] ], one table per rank
    factors        // list: metadata columns to colour the curves by, possibly empty

    main:
    def ch_counts = ch_assignments.join(ch_ranks)
    DIVERSITY_INDICES(ch_counts)
    RAREFACTION(ch_counts, factors)

    emit:
    alpha       = DIVERSITY_INDICES.out.alpha // channel: [ val(meta), path(tsv) ]
    beta        = DIVERSITY_INDICES.out.beta  // channel: [ val(meta), [ path(tsv) ] ]
    rarefaction = RAREFACTION.out.curves      // channel: [ val(meta), [ path(pdf) ] ]
}
