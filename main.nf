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

    // Assignment plan; without it, EMU runs against its default database
    references: Path?

    // POD5 directory, required when the samplesheet gives barcodes
    dorado_pod5_dir: Path?

    // Basecalling
    dorado_basecalling_gpus: Integer = 1
    dorado_basecalling_model: String = 'hac'
    // Quality floor before demultiplexing; 0 leaves it to the marker's window
    dorado_qscore_filter: Integer = 0
    dorado_barcoding_kit: String = 'SQK-16S114-24'

    // Reads to draw at random after filtering; 0 keeps all
    subsample_reads: Integer = 0

    // Reads after quality control below which a sample is excluded
    min_reads: Integer = 5000

    // Identity an alignment must reach to be considered at all. Measured on this dataset:
    // 0.85 resolves more reads to species than 0.80 *and* leaves fewer stuck at class, so
    // it is not merely the finer choice
    mmseqs2_min_identity: Float = 0.85

    // Share of a read an alignment must span to be considered. Filtering reads by length says
    // nothing about how much of one an alignment covers, and the two were being conflated: a
    // 1400 bp read can align 200 bp at high identity to something unrelated, and that hit was
    // entering the common ancestor with full weight.
    //
    // Measured on this dataset, where the coverage of a passing alignment is sharply bimodal:
    // of 70 alignments at 85% identity or better, 51 covered under 30% of their read and 16
    // covered over 70%, with 3 in between. Any floor from 0.3 to 0.9 gives the same answer
    // here, so this is a plateau rather than a knife-edge. A share and not a base count,
    // because the previous implementation's --min-aln-len 1000 is a constant of one marker
    // and this pipeline is multi-marker by design
    mmseqs2_min_coverage: Float = 0.7

    // How far below a read's best bitscore a hit still enters its common ancestor. Tighter
    // is finer, with no inflection in the data: a confidence dial, not a measured optimum.
    // 1% is roughly "indistinguishable given nanopore error rates"
    mmseqs2_bitscore_margin: Float = 0.01

    // Amplicon geometry: marker, gene, min_length, max_length, min_qscore
    markers: Path = "${projectDir}/assets/markers.csv"

    // Taxa a marker cannot separate, merged into a reference when it is built
    taxon_groups: Path = "${projectDir}/assets/taxon_groups.csv"

    // References built by an earlier run, to reuse instead of building again. Whatever this
    // run builds is published to <outdir>/databases in the same layout, so populating it is
    // a copy
    reference_cache: Path?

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
    // Off: the schema check flags reference_catalog, which is internal config. Ranges are checked in validateInput.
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
        params.reference_cache,
        params.taxon_groups,
        params.mmseqs2_min_identity,
        params.mmseqs2_bitscore_margin,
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
    assignments = NANOTAX.out.assignments
    databases  = NANOTAX.out.databases
    provenance = NANOTAX.out.provenance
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
    // Anything built this run, laid out exactly as --reference_cache is searched, so that
    // populating a cache for the next run is a plain copy
    databases {
        path { meta, _files -> "databases/${meta.assigner}/${meta.preset}" }
        mode 'copy'
    }

    // One directory per assignment, the shape every downstream analysis reads
    assignments {
        path { meta, _dir -> "assignments/${meta.marker}" }
    }

    // Which reference each assignment rests on, and where it came from
    provenance {
        path 'pipeline_info'
    }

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
