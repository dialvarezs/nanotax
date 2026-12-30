include { PLOT_COMPOSITION } from '../../../modules/local/plot_composition/main'
include { PROJECT_RANKS    } from '../../../modules/local/project_ranks/main'
include { TEST_COVERAGE    } from '../../../modules/local/test_coverage/main'

workflow PROJECTION {
    take:
    ch_assignments // channel: [ val(meta), path(assignment) ]
    factors        // list: metadata columns to compare samples by, possibly empty

    main:

    PROJECT_RANKS(ch_assignments)

    PLOT_COMPOSITION(ch_assignments.join(PROJECT_RANKS.out.projections), factors)

    TEST_COVERAGE(factors ? ch_assignments : channel.empty(), factors)

    emit:
    projections = PROJECT_RANKS.out.projections // channel: [ val(meta), path(projections) ]
    figures     = PLOT_COMPOSITION.out.figures  // channel: [ val(meta), path(figures) ]
    coverage    = TEST_COVERAGE.out.report      // channel: [ val(meta), path(tsv) ]
}
