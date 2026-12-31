include { PLOT_COMPOSITION } from '../../../modules/local/plot_composition/main'
include { PROJECT_RANKS    } from '../../../modules/local/project_ranks/main'

workflow PROJECTION {
    take:
    ch_assignments // channel: [ val(meta), path(assignment) ]
    factors        // list: metadata columns to order the figures by, possibly empty

    main:

    PROJECT_RANKS(ch_assignments)

    PLOT_COMPOSITION(ch_assignments.join(PROJECT_RANKS.out.projections), factors)

    emit:
    projections = PROJECT_RANKS.out.projections // channel: [ val(meta), path(projections) ]
    figures     = PLOT_COMPOSITION.out.figures  // channel: [ val(meta), path(figures) ]
}
