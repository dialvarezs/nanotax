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

    // Basecalling
    dorado_basecalling_gpus: Integer = 1
    dorado_basecalling_model: String = 'hac'
    // A quality floor applied before demultiplexing, when a read's marker is not yet known.
    // 0 leaves quality entirely to the marker's own window
    dorado_qscore_filter: Integer = 0
    dorado_barcoding_kit: String = 'SQK-16S114-24'

    // Reads to draw at random once filtering is done, to bound compute. 0 keeps all of them
    subsample_reads: Integer = 0

    // Depth, counted after quality control, below which a sample is excluded and reported
    min_reads: Integer = 5000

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
        params.dorado_pod5_dir,
        params.dorado_barcoding_kit,
        params.dorado_qscore_filter,
        params.subsample_reads,
        params.min_reads,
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
    qc_reads   = NANOTAX.out.qc_reads
    qc_reports = NANOTAX.out.qc_reports
    qc_depth   = NANOTAX.out.qc_depth
    multiqc    = NANOTAX.out.multiqc
    versions   = NANOTAX.out.versions
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    OUTPUT LAYOUT
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    The whole published tree, in one place. Paths that depend on channel values are
    closures over the value being published.
*/

output {
    // The reads every assignment will read, one file per sample and marker
    qc_reads {
        path { meta, _fastq -> "qc/reads/${meta.marker}" }
    }

    qc_reports {
        path 'qc/reports'
    }

    qc_depth {
        path 'qc'
    }

    multiqc {
        path 'multiqc'
    }

    versions {
        path 'pipeline_info'
    }
}
