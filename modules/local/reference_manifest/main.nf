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
    def groups = groovy.json.JsonOutput.toJson(meta.group_ids ?: [:])
    def sources = groovy.json.JsonOutput.toJson(meta.source)
    def ladder = groovy.json.JsonOutput.toJson(meta.ladder)
    // Quoted heredoc, so group names stay text; the date is filled in at run time so the task hash is stable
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
      "taxon_groups_md5": ${meta.groups_md5 ? "\"${meta.groups_md5}\"" : 'null'},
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
