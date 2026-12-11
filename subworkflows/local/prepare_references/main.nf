include { ARIA2 as BLASTDB_METADATA                         } from '../../../modules/nf-core/aria2/main'
include { ARIA2 as TAXDUMP_DOWNLOAD                         } from '../../../modules/nf-core/aria2/main'
include { BLAST_BLASTDBCMD as BLASTDBCMD_EXTRACT_FASTA      } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { BLAST_BLASTDBCMD as BLASTDBCMD_EXTRACT_TAXMAPPING } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { BLAST_UPDATEBLASTDB                               } from '../../../modules/nf-core/blast/updateblastdb/main'
include { MMSEQS_CREATEDB                                   } from '../../../modules/nf-core/mmseqs/createdb/main'
include { MMSEQS_CREATEINDEX                                } from '../../../modules/nf-core/mmseqs/createindex/main'
include { MMSEQS_CREATETAXDB                                } from '../../../modules/nf-core/mmseqs/createtaxdb/main'
include { OSFCLIENT_FETCH                                   } from '../../../modules/nf-core/osfclient/fetch/main'
include { UNTAR as EMU_UNTAR                                } from '../../../modules/nf-core/untar/main'
include { UNTAR as TAXDUMP_UNTAR                            } from '../../../modules/nf-core/untar/main'

include { EXTRACT_LINEAGES                                  } from '../../../modules/local/extract_lineages/main'
include { INJECT_TAXON_GROUPS                               } from '../../../modules/local/inject_taxon_groups/main'
include { REFERENCE_MANIFEST                                } from '../../../modules/local/reference_manifest/main'

workflow PREPARE_REFERENCES {
    take:
    ch_plan // channel: val(assignment)
    reference_cache // path: directory of previously built references, or null
    taxon_groups // path: the taxon group table
    groups_are_bundled // boolean: false when the user replaced the table

    main:

    // Several assignments can share a reference; it is built once
    def ch_wanted = ch_plan
        .map { row -> [referenceKey(row), row] }
        .groupTuple()
        .map { key, rows -> referenceMeta(key, rows.first()) }

    def ch_resolved = ch_wanted
        .map { meta -> resolveReference(meta, reference_cache, groups_are_bundled) }
        .branch { _meta, _path, origin ->
            at_hand: origin != 'build'
            to_build: true
        }

    def ch_to_build = ch_resolved.to_build
        .map { meta, _path, _origin -> meta }
        .branch { meta ->
            emu: meta.assigner == 'emu'
            mmseqs_ncbi: meta.assigner == 'mmseqs2' && meta.scheme == 'ncbi'
            unsupported: true
        }

    ch_to_build.unsupported.subscribe { meta ->
        error("The catalog offers no way to build ${meta.assigner}/${meta.preset}. Supply it with a path in the references sheet.")
    }

    //
    // EMU: prebuilt databases
    //
    OSFCLIENT_FETCH(
        ch_to_build.emu.map { meta ->
            def (project, path) = osfSource(meta.source.first())
            [meta, project, path]
        }
    )
    EMU_UNTAR(OSFCLIENT_FETCH.out.download_files)

    //
    // MMseqs2: NCBI's 16S BLAST database plus the NCBI taxonomy
    //
    TAXDUMP_DOWNLOAD(ch_to_build.mmseqs_ncbi.map { meta -> [meta, sourceEnding(meta.source, 'taxdump.tar.gz')] })
    BLASTDB_METADATA(ch_to_build.mmseqs_ncbi.map { meta -> [meta, sourceEnding(meta.source, '-metadata.json')] })
    TAXDUMP_UNTAR(TAXDUMP_DOWNLOAD.out.downloaded_file)

    BLAST_UPDATEBLASTDB(ch_to_build.mmseqs_ncbi.map { meta -> [meta, meta.source.find { it.startsWith('blastdb://') } - 'blastdb://'] })

    // Joined on meta.id before splitting, so two references never pair each other's parts (ADR 0007)
    def ch_blastdbcmd = ch_to_build.mmseqs_ncbi
        .map { meta -> [meta.id, meta] }
        .join(BLAST_UPDATEBLASTDB.out.db.map { meta, db -> [meta.id, db] })
        .multiMap { _id, meta, db ->
            entry: [meta, 'all', []]
            db: [meta, db]
        }

    BLASTDBCMD_EXTRACT_FASTA(ch_blastdbcmd.entry, ch_blastdbcmd.db)
    BLASTDBCMD_EXTRACT_TAXMAPPING(ch_blastdbcmd.entry, ch_blastdbcmd.db)

    // NCBI's only version is the last-updated date (ADR 0004). A non-JSON file (stub, error page) means unknown.
    def ch_blastdb_version = BLASTDB_METADATA.out.downloaded_file.map { meta, metadata ->
        def text = metadata.text.trim()
        def recorded = text.startsWith('{')
            ? new groovy.json.JsonSlurper().parseText(text)['last-updated']
            : null
        [meta.id, recorded ? "last-updated ${recorded}" : 'no version published by NCBI']
    }

    // Groups are merged into the taxonomy before any tool reads it (ADR 0001)
    def ch_taxdump = TAXDUMP_UNTAR.out.untar.branch { meta, _dump ->
        grouped: meta.groups
        plain: true
    }
    INJECT_TAXON_GROUPS(ch_taxdump.grouped, taxon_groups)

    def ch_taxonomy = INJECT_TAXON_GROUPS.out.taxdump.mix(ch_taxdump.plain)

    def ch_group_ids = INJECT_TAXON_GROUPS.out.group_ids
        .map { meta, json -> [meta.id, new groovy.json.JsonSlurper().parse(json)] }
        .mix(ch_taxdump.plain.map { meta, _dump -> [meta.id, [:]] })

    MMSEQS_CREATEDB(BLASTDBCMD_EXTRACT_FASTA.out.fasta)
    MMSEQS_CREATEINDEX(MMSEQS_CREATEDB.out.db)

    def ch_taxdb = MMSEQS_CREATEINDEX.out.db_indexed
        .map { meta, db -> [meta.id, meta, db] }
        .join(ch_taxonomy.map { meta, dump -> [meta.id, dump] })
        .join(BLASTDBCMD_EXTRACT_TAXMAPPING.out.text.map { meta, text -> [meta.id, text] })
        .multiMap { _id, meta, db, dump, mapping ->
            db: [meta, db]
            taxdump: [meta, dump]
            mapping: [meta, mapping]
        }

    MMSEQS_CREATETAXDB(ch_taxdb.db, ch_taxdb.taxdump, ch_taxdb.mapping)

    // Lineages of the taxa the reference can assign, which standardisation needs
    EXTRACT_LINEAGES(
        ch_taxonomy
            .map { meta, dump -> [meta.id, meta, dump] }
            .join(BLASTDBCMD_EXTRACT_TAXMAPPING.out.text.map { meta, text -> [meta.id, text] })
            .map { _id, meta, dump, mapping -> [meta, dump, mapping] }
    )

    //
    // Manifest for everything built
    //
    def ch_built_ncbi = MMSEQS_CREATETAXDB.out.db_with_taxonomy
        .map { meta, db -> [meta.id, meta, db] }
        .join(ch_blastdb_version)
        .join(ch_group_ids)
        .map { _id, meta, db, version, group_ids ->
            [meta + [group_ids: group_ids, scheme: schemeOf(meta)], db, version]
        }

    // Prebuilt databases carry no groups of ours (ADR 0001)
    def ch_built = ch_built_ncbi
        .mix(
            EMU_UNTAR.out.untar.map { meta, db -> [meta + [group_ids: [:]], db, 'unversioned upstream release'] },
        )

    // groups_are_bundled is added only here, so toggling --taxon_groups does not rerun the downloads
    REFERENCE_MANIFEST(ch_built.map { meta, db, version -> [meta + [version: version, groups_are_bundled: groups_are_bundled], db, version] })

    def ch_lineages = EXTRACT_LINEAGES.out.lineages
        .map { meta, tsv -> [meta.key, tsv] }
        .mix(
            EMU_UNTAR.out.untar.map { meta, _db -> [meta.key, []] },
        )

    // Keyed on meta.key: two rows with one preset but different paths share an id
    def ch_references = REFERENCE_MANIFEST.out.reference
        .map { meta, db, manifest -> [meta.key, meta + [origin: 'built'], db, manifest] }
        .join(ch_lineages)
        .mix(ch_resolved.at_hand.map { meta, path, origin -> describeExisting(meta, path, origin) })

    // Back to one entry per assignment
    def ch_per_assignment = ch_plan
        .map { row -> [referenceKey(row), row] }
        .combine(ch_references, by: 0)
        .map { _key, row, meta, db, manifest, lineages -> [row + [reference: meta], db, manifest, lineages] }

    emit:
    references = ch_per_assignment

    // Per reference: built, cached or given by path, and at which version (ADR 0004)
    provenance = ch_per_assignment.map { row, _db, _manifest, _lineages ->
        [
            row.assignment,
            row.reference.assigner,
            row.reference.preset,
            row.reference.scheme,
            row.reference.origin,
            row.reference.version ?: 'unknown',
        ].join('\t') + '\n'
    }
    // Only what this run built; cached and given references already live where the user chose
    published  = REFERENCE_MANIFEST.out.reference
        .map { meta, db, manifest -> [meta.key, meta, db, manifest] }
        .join(ch_lineages)
        .map { _key, meta, db, manifest, lineages -> [meta, [db, manifest, lineages]] }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RESOLUTION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// A path given in the sheet makes that row's reference its own, even if the preset matches another
def referenceKey(row) {
    return [row.assigner, row.preset, row.path ?: 'resolved'].join('|')
}

def referenceMeta(key, row) {
    return [
        id: "${row.assigner}_${row.preset}".toString(),
        key: key,
        assigner: row.assigner,
        preset: row.preset,
        gene: row.gene,
        scheme: row.scheme,
        ladder: row.ladder,
        source: row.source,
        groups: row.groups,
        path: row.path,
    ]
}

// A path in the sheet wins, then the cache, then a build. A cache hit is never refreshed (ADR 0004).
def resolveReference(meta, reference_cache, groups_are_bundled) {
    if (meta.path) {
        return [meta, meta.path, 'path']
    }
    if (reference_cache && meta.groups && !groups_are_bundled) {
        log.warn("--taxon_groups replaces the bundled table, which nothing in the cache key covers, so ${meta.id} is rebuilt rather than reused.")
        return [meta, null, 'build']
    }
    if (reference_cache) {
        def entry = file("${reference_cache}/${cacheLayout(meta)}")
        if (entry.exists()) {
            // describeExisting fails on a broken or mismatched entry
            def built_by = describeExisting(meta, entry, 'cache')[1].pipeline_version
            if (built_by == workflow.manifest.version) {
                return [meta, entry, 'cache']
            }
            log.warn("The cached ${meta.id} was built by nanotax ${built_by}, not ${workflow.manifest.version}; it is rebuilt rather than reused.")
        }
    }
    return [meta, null, 'build']
}

// Layout under --reference_cache and in the output. The pipeline version is checked from the manifest,
// not the path, so a mismatch is reported instead of silently missed.
def cacheLayout(meta) {
    return "${meta.assigner}/${meta.preset}"
}

// A cache entry without a manifest is an error; a path without one is a database of unknown version
def describeExisting(meta, path, origin) {
    def manifest = file("${path}/manifest.json")
    if (!manifest.exists()) {
        if (origin == 'cache') {
            error("The cached reference at ${path} has no manifest.json. Nothing can say what it is, so it is not safe to use; delete the entry and let it rebuild.")
        }
        return [meta.key, meta + [origin: origin, version: 'unknown'], path, [], lineagesBeside(path)]
    }
    def recorded = new groovy.json.JsonSlurper().parse(manifest)
    if (origin == 'cache') {
        checkCacheEntry(meta, path, recorded)
    }
    def db = recorded.db_dir ? file("${path}/${recorded.db_dir}") : path
    def described = [
        origin: origin,
        version: recorded.version ?: 'unknown',
        pipeline_version: recorded.pipeline_version,
        scheme: recorded.scheme ?: schemeOf(meta),
    ]
    return [meta.key, meta + described, db, manifest, lineagesBeside(path)]
}

def lineagesBeside(path) {
    def lineages = file("${path}/lineages.tsv")
    return lineages.exists() ? lineages : []
}

// Refuses a cache entry that holds something other than its slot says (ADR 0004)
def checkCacheEntry(meta, path, recorded) {
    ['assigner', 'preset', 'gene', 'ladder'].each { field ->
        if (recorded[field] && recorded[field] != meta[field]) {
            error("The cached reference at ${path} says its ${field} is '${recorded[field]}', but it sits where ${meta[field]} belongs. The cache is not laid out the way it is read.")
        }
    }
    if (recorded.scheme && recorded.scheme != schemeOf(meta)) {
        error("The cached reference at ${path} was built against the '${recorded.scheme}' taxonomy, and ${meta.preset} needs '${schemeOf(meta)}'. Identifiers from the two do not denote the same taxa; delete the entry and let it rebuild.")
    }
    if (recorded.db_dir && !file("${path}/${recorded.db_dir}").exists()) {
        error("The cached reference at ${path} names '${recorded.db_dir}' as its database, and there is nothing there.")
    }
    // An entry built from a user-supplied group table is not covered by the pipeline version
    if (meta.groups && recorded.taxon_groups_bundled == false) {
        error("The cached reference at ${path} was built from a taxon group table supplied with --taxon_groups, which no version covers. Pass the same table, or delete the entry and let it rebuild.")
    }
}

// Merged groups make a different taxonomy, so a different scheme
def schemeOf(meta) {
    return meta.groups ? "${meta.scheme}+groups" : meta.scheme
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SOURCES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

// osf://<project>/<path within the project>
def osfSource(source) {
    def rest = source - 'osf://'
    return [rest.tokenize('/').first(), rest.substring(rest.indexOf('/') + 1)]
}

def sourceEnding(sources, suffix) {
    return sources.find { it.endsWith(suffix) }
}
