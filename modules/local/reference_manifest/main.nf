process REFERENCE_MANIFEST {
    tag "${meta.id}"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container
?         'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/d8/d809369ef0dfb6f580ebb812d33e442db2866d73757acc6a490ad9aa1a55ef10/data'
:         'community.wave.seqera.io/library/coreutils:9.5--9fc37c4da18af1fd' }"

    input:
    tuple val(meta), path(db), val(version)

    output:
    tuple val(meta), path(db), path('manifest.json'), emit: reference

    when:
    task.ext.when == null || task.ext.when

    script:
    // Written here rather than in Groovy so that the manifest is a task output like any
    // other: it is cached, republished and hashed with the reference it describes.
    def groups = groovy.json.JsonOutput.toJson(meta.group_ids ?: [:])
    def sources = groovy.json.JsonOutput.toJson(meta.source)
    def ladder = groovy.json.JsonOutput.toJson(meta.ladder)
    // The heredoc is quoted, so the shell expands nothing: a taxon group named
    // `\$(rm -rf /)` reaches this text after Groovy interpolation, and it has to stay text.
    // The date is therefore substituted afterwards rather than expanded inline — and taken
    // when the task runs, because baking it in from Groovy would change the script every
    // midnight and rebuild the reference.
    """
    cat <<-'MANIFEST' > manifest.template
    {
      "preset": "${meta.preset}",
      "assigner": "${meta.assigner}",
      "gene": "${meta.gene}",
      "scheme": "${meta.scheme}",
      "ladder": ${ladder},
      "source": ${sources},
      "db_dir": "${db}",
      "fetched": "__FETCHED__",
      "version": "${version}",
      "origin": "built",
      "pipeline_version": "${workflow.manifest.version}",
      "taxon_groups_bundled": ${meta.groups_are_bundled != false},
      "taxon_groups": ${groups}
    }
    MANIFEST

    sed "s/__FETCHED__/\$(date -u +%Y-%m-%d)/" manifest.template > manifest.json
    rm manifest.template
    """

    stub:
    """
    echo '{}' > manifest.json
    """
}
