#!/usr/bin/env nextflow
/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    catg-umag/nanotax
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    Github : https://github.com/catg-umag/nanotax
----------------------------------------------------------------------------------------
*/

include { NANOTAX                 } from './workflows/nanotax'
include { PIPELINE_INITIALISATION } from './subworkflows/local/utils_nfcore_nanotax_pipeline'
include { PIPELINE_COMPLETION     } from './subworkflows/local/utils_nfcore_nanotax_pipeline'

params {
    // Samplesheet: sample, marker, an optional run, and either a fastq or a barcode
    input: Path?

    // Sample metadata: a sample column plus any number of free-form columns
    metadata: Path?

    // Assignment plan: assigner, name, preset and an optional path to a built reference.
    // Without it, EMU runs against its default database
    references: Path?

    // POD5 directory to basecall. Required when the samplesheet gives barcodes rather than
    // fastq, and a single directory because basecalling reads one run
    dorado_pod5_dir: Path?

    // Amplicon geometry: marker, gene, min_length, max_length, min_qscore
    markers: Path = "${projectDir}/assets/markers.csv"

    // Taxa a marker cannot separate, merged into a reference when it is built
    taxon_groups: Path = "${projectDir}/assets/taxon_groups.csv"

    // Metadata columns to compare samples by, comma-separated
    comparison_factors: String?

    // Model formula for differential abundance; required with two or more comparison factors
    da_formula: String?

    // MultiQC options
    multiqc_config: Path?
    multiqc_title: String?
    multiqc_logo: Path?
    multiqc_methods_description: Path?
    max_multiqc_email_size: String = '25.MB'

    // Boilerplate options
    email: String?
    email_on_fail: String?
    plaintext_email: Boolean = false
    monochrome_logs: Boolean = false
    help: Boolean = false
    help_full: Boolean = false
    show_hidden: Boolean = false
    version: Boolean = false
    // Types and defaults are enforced by the params block above; this only re-checks them
    // against nextflow_schema.json, which exists for --help
    validate_params: Boolean = false
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RUN MAIN WORKFLOW
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

workflow {

    main:
    PIPELINE_INITIALISATION(
        params.version,
        params.validate_params,
        params.monochrome_logs,
        args,
        params.outdir,
        params.input,
        params.help,
        params.help_full,
        params.show_hidden,
    )

    NANOTAX(
        PIPELINE_INITIALISATION.out.reads,
        PIPELINE_INITIALISATION.out.barcodes,
        PIPELINE_INITIALISATION.out.plan,
        PIPELINE_INITIALISATION.out.metadata,
        PIPELINE_INITIALISATION.out.markers,
        params.multiqc_config,
        params.multiqc_logo,
        params.multiqc_methods_description,
        params.outdir,
    )

    PIPELINE_COMPLETION(
        params.email,
        params.email_on_fail,
        params.plaintext_email,
        params.outdir,
        params.monochrome_logs,
        NANOTAX.out.multiqc,
    )

    publish:
    multiqc  = NANOTAX.out.multiqc
    versions = NANOTAX.out.versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    OUTPUT LAYOUT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The whole published tree, in one place. Paths that depend on channel values are
    closures over the value being published.
*/

output {
    multiqc {
        path 'multiqc'
    }

    versions {
        path 'pipeline_info'
    }
}
