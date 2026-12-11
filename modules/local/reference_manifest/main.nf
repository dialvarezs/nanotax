// Native process: cached with the reference it describes, so the fetch date survives -resume
process REFERENCE_MANIFEST {
    tag "${meta.id}"

    input:
    tuple val(meta), val(db), val(version)

    output:
    tuple val(meta), val(db), path('manifest.json'), emit: reference

    exec:
    def manifest = [
        preset: meta.preset,
        assigner: meta.assigner,
        gene: meta.gene,
        scheme: meta.scheme,
        ladder: meta.ladder,
        source: meta.source,
        db_dir: db.name,
        fetched: new Date().format('yyyy-MM-dd', TimeZone.getTimeZone('UTC')),
        version: version,
        origin: 'built',
        pipeline_version: workflow.manifest.version,
        taxon_groups_md5: meta.groups_md5,
        taxon_groups: meta.group_ids ?: [:],
    ]
    task.workDir.resolve('manifest.json').text = groovy.json.JsonOutput.prettyPrint(groovy.json.JsonOutput.toJson(manifest))
}
