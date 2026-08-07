include { ARIA2 as TAXDUMP_DOWNLOAD                         } from '../../../modules/nf-core/aria2/main'
include { BLAST_BLASTDBCMD as BLASTDBCMD_EXTRACT_FASTA      } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { BLAST_BLASTDBCMD as BLASTDBCMD_EXTRACT_TAXMAPPING } from '../../../modules/nf-core/blast/blastdbcmd/main'
include { BLAST_UPDATEBLASTDB                               } from '../../../modules/nf-core/blast/updateblastdb/main'
include { MMSEQS_CREATEDB                                   } from '../../../modules/nf-core/mmseqs/createdb/main'
include { MMSEQS_CREATEINDEX                                } from '../../../modules/nf-core/mmseqs/createindex/main'
include { MMSEQS_CREATETAXDB                                } from '../../../modules/nf-core/mmseqs/createtaxdb/main'
include { MMSEQS_DATABASES                                  } from '../../../modules/nf-core/mmseqs/databases/main'
include { OSFCLIENT_FETCH                                   } from '../../../modules/nf-core/osfclient/fetch/main'
include { UNTAR as EMU_UNTAR                                } from '../../../modules/nf-core/untar/main'
include { UNTAR as TAXDUMP_UNTAR                            } from '../../../modules/nf-core/untar/main'

include { INJECT_TAXON_GROUPS                               } from '../../../modules/local/inject_taxon_groups/main'
include { REFERENCE_MANIFEST                                } from '../../../modules/local/reference_manifest/main'

workflow PREPARE_REFERENCES {
    take:
    ch_plan // channel: val(assignment)
    reference_cache // path: directory of previously built references, or null
    taxon_groups // path: the taxon group table
    groups_are_bundled // boolean: false when the user replaced the table

    main:

    // Several assignments can rest on one reference — two markers of a gene, or one marker
    // assigned twice — so it is resolved and built once and handed to all of them.
    def ch_wanted = ch_plan
        .map { row -> [referenceKey(row), row] }
        .groupTuple()
        .map { key, rows -> referenceMeta(key, rows.first()) + [groups_are_bundled: groups_are_bundled] }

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
            mmseqs_silva: meta.assigner == 'mmseqs2' && meta.scheme == 'silva'
            unsupported: true
        }

    ch_to_build.unsupported.subscribe { meta ->
        error("The catalog offers no way to build ${meta.assigner}/${meta.preset}. Supply it with a path in the references sheet.")
    }

    //
    // EMU ships its databases prebuilt, so there is nothing to assemble
    //
    OSFCLIENT_FETCH(
        ch_to_build.emu.map { meta ->
            def (project, path) = osfSource(meta.source.first())
            [meta, project, path]
        }
    )
    EMU_UNTAR(OSFCLIENT_FETCH.out.download_files)

    //
    // MMseqs2 against NCBI's 16S BLAST database, with the taxonomy assembled alongside it
    //
    TAXDUMP_DOWNLOAD(ch_to_build.mmseqs_ncbi.map { meta -> [meta, ncbiSource(meta.source, 'https')] })
    TAXDUMP_UNTAR(TAXDUMP_DOWNLOAD.out.downloaded_file)

    BLAST_UPDATEBLASTDB(ch_to_build.mmseqs_ncbi.map { meta -> [meta, ncbiSource(meta.source, 'blastdb')] })

    // Each of these takes two or three separate channels, which Nextflow pairs by position.
    // They are joined on the identity first, so that two NCBI references cannot be
    // assembled out of each other's parts. See ADR 0007.
    def ch_blastdbcmd = ch_to_build.mmseqs_ncbi
        .map { meta -> [meta.id, meta] }
        .join(BLAST_UPDATEBLASTDB.out.db.map { meta, db -> [meta.id, db] })
        .multiMap { _id, meta, db ->
            entry: [meta, 'all', []]
            db: [meta, db]
        }

    BLASTDBCMD_EXTRACT_FASTA(ch_blastdbcmd.entry, ch_blastdbcmd.db)
    BLASTDBCMD_EXTRACT_TAXMAPPING(ch_blastdbcmd.entry, ch_blastdbcmd.db)

    // NCBI publishes no version for a BLAST database beyond the day it last touched it,
    // which advances daily and is the thing ADR 0004 exists to record.
    def ch_blastdb_version = BLAST_UPDATEBLASTDB.out.db.map { meta, db ->
        def metadata = db.list().find { name -> name.endsWith('-nucl-metadata.json') }
        def recorded = metadata
            ? new groovy.json.JsonSlurper().parse(file("${db}/${metadata}"))['last-updated']
            : null
        [meta.id, recorded ? "last-updated ${recorded}" : 'no version published by NCBI']
    }

    // Taxa a marker cannot separate are merged into the taxonomy here, before any tool
    // reads it, which is what makes every assigner's own common-ancestor logic land on the
    // group without being asked to. See ADR 0001.
    def ch_taxdump = TAXDUMP_UNTAR.out.untar.branch { meta, _dump ->
        grouped: meta.groups
        plain: true
    }
    INJECT_TAXON_GROUPS(ch_taxdump.grouped, taxon_groups)

    def ch_taxonomy = INJECT_TAXON_GROUPS.out.taxdump.mix(ch_taxdump.plain)

    // Every NCBI reference goes through exactly one of the two branches, so this covers all
    // of them and the join below needs no remainder — which would hand the closure tuples
    // of two different shapes.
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

    //
    // MMseqs2 against SILVA, which mmseqs fetches and builds itself
    //
    MMSEQS_DATABASES(ch_to_build.mmseqs_silva.map { meta -> meta.preset.toUpperCase() })

    // mmseqs writes the release it fetched next to the database, which is more than most
    // of these sources tell us; ADR 0004 wants it recorded when it exists.
    def ch_silva = ch_to_build.mmseqs_silva
        .combine(MMSEQS_DATABASES.out.database)
        .map { meta, db ->
            def stamp = db.list().find { name -> name.endsWith('.version') }
            [meta, db, stamp ? file("${db}/${stamp}").text.trim() : 'unversioned upstream release']
        }

    //
    // Whatever was built gets a manifest, so the next run knows what it is holding
    //
    def ch_built_ncbi = MMSEQS_CREATETAXDB.out.db_with_taxonomy
        .map { meta, db -> [meta.id, meta, db] }
        .join(ch_blastdb_version)
        .join(ch_group_ids)
        .map { _id, meta, db, version, group_ids ->
            [meta + [group_ids: group_ids, scheme: schemeOf(meta)], db, version]
        }

    // Only a reference we assemble ourselves can carry groups: a prebuilt database was
    // merged by whoever built it, or not at all. See ADR 0001.
    def ch_built = ch_built_ncbi
        .mix(
            EMU_UNTAR.out.untar.map { meta, db -> [meta + [group_ids: [:]], db, 'unversioned upstream release'] },
            ch_silva.map { meta, db, version -> [meta + [group_ids: [:]], db, version] },
        )

    REFERENCE_MANIFEST(ch_built.map { meta, db, version -> [meta + [version: version], db, version] })

    // Everything now looks the same whether it was built, cached or handed over. Keyed on
    // meta.key, not meta.id: two plan rows can name one preset and differ only in the path
    // they supply, which makes them two references sharing an id.
    def ch_references = REFERENCE_MANIFEST.out.reference
        .map { meta, db, manifest -> [meta.key, meta + [origin: 'built'], db, manifest] }
        .mix(ch_resolved.at_hand.map { meta, path, origin -> describeExisting(meta, path, origin) })

    // Back to one entry per assignment
    def ch_per_assignment = ch_plan
        .map { row -> [referenceKey(row), row] }
        .combine(ch_references, by: 0)
        .map { _key, row, meta, db, manifest -> [row + [reference: meta], db, manifest] }

    emit:
    references = ch_per_assignment

    // ADR 0004: every run says, per reference, whether it was built, taken from the cache
    // or handed over, and at which version. Two assignments resting on the same scheme may
    // still rest on different releases of it, and only the reader can judge that.
    provenance = ch_per_assignment.map { row, _db, _manifest ->
        [
            row.assignment,
            row.reference.assigner,
            row.reference.preset,
            row.reference.scheme,
            row.reference.origin,
            row.reference.version ?: 'unknown',
        ].join('\t') + '\n'
    }
    // Only what this run built. A cached or user-supplied reference is already somewhere
    // the user chose, and copying tens of gigabytes back out would say nothing new.
    published  = REFERENCE_MANIFEST.out.reference.map { meta, db, manifest -> [meta, [db, manifest]] }
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    RESOLUTION
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// What makes two assignments share a reference. A path given in the sheet is that row's
// own reference even when its preset matches another's.
//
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

//
// A path in the sheet wins, then a matching cache entry, and only then is it built. A cache
// hit is used as it is and never refreshed: see ADR 0004.
//
def resolveReference(meta, reference_cache, groups_are_bundled) {
    if (meta.path) {
        return [meta, meta.path, 'path']
    }
    // Only a reference that actually merges groups is affected by replacing the table, and
    // nothing in the cache key covers a table the user supplied.
    if (reference_cache && meta.groups && !groups_are_bundled) {
        log.warn("--taxon_groups replaces the bundled table, which nothing in the cache key covers, so ${meta.id} is rebuilt rather than reused.")
        return [meta, null, 'build']
    }
    if (reference_cache) {
        def entry = file("${reference_cache}/${cacheLayout(meta)}")
        if (entry.exists()) {
            // describeExisting refuses an entry that has no manifest or holds something
            // other than what this slot is read as
            def built_by = describeExisting(meta, entry, 'cache')[1].pipeline_version
            if (built_by == workflow.manifest.version) {
                return [meta, entry, 'cache']
            }
            log.warn("The cached ${meta.id} was built by nanotax ${built_by}, not ${workflow.manifest.version}; it is rebuilt rather than reused.")
        }
    }
    return [meta, null, 'build']
}

//
// Where a reference sits, both under --reference_cache and in the published output. What
// makes an entry reusable is the pipeline version, but that is recorded in the manifest
// rather than in the path, so that a mismatch can be said out loud instead of silently
// missing. Nothing about the downloaded content enters the key: NCBI's 16S database
// changes daily, so a content-derived key would never once hit.
//
def cacheLayout(meta) {
    return "${meta.assigner}/${meta.preset}"
}

//
// A cache entry without a manifest means the cache is broken, and the user needs to hear it
// now rather than discover an hour later that provenance says one thing and means another.
// A reference supplied by path was not built here, so it is merely of unknown version, and
// the directory itself is taken to be the database.
//
def describeExisting(meta, path, origin) {
    def manifest = file("${path}/manifest.json")
    if (!manifest.exists()) {
        if (origin == 'cache') {
            error("The cached reference at ${path} has no manifest.json. Nothing can say what it is, so it is not safe to use; delete the entry and let it rebuild.")
        }
        return [meta.key, meta + [origin: origin, version: 'unknown'], path, []]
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
    return [meta.key, meta + described, db, manifest]
}

//
// The cache is keyed by a path, so nothing stops an entry from holding something else
// entirely. A mismatched scheme is the incompatibility ADR 0004 says must be refused: it
// changes what a feature identifier means.
//
def checkCacheEntry(meta, path, recorded) {
    ['assigner', 'preset', 'gene'].each { field ->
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
    // The pipeline version stands in for the group table only while the table is the one
    // that ships with the pipeline. An entry built from a replaced table has to say so, or
    // a later run without --taxon_groups reuses it without ever knowing.
    if (meta.groups && recorded.taxon_groups_bundled == false) {
        error("The cached reference at ${path} was built from a taxon group table supplied with --taxon_groups, which no version covers. Pass the same table, or delete the entry and let it rebuild.")
    }
}

//
// Merging taxa produces a taxonomy that is no longer the one it started from, so it is a
// different scheme and says so. Two assignments are comparable only when these match.
//
def schemeOf(meta) {
    return meta.groups ? "${meta.scheme}+groups" : meta.scheme
}

/*
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
    SOURCES
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
*/

//
// osf://<project>/<path within the project>
//
def osfSource(source) {
    def rest = source - 'osf://'
    return [rest.tokenize('/').first(), rest.substring(rest.indexOf('/') + 1)]
}

def ncbiSource(sources, scheme) {
    def source = sources.find { it.startsWith("${scheme}://") }
    return scheme == 'blastdb' ? source - 'blastdb://' : source
}
