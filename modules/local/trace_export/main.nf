process TRACE_CONTEXT {
    tag "$meta.id"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"
    container 'quay.io/biocontainers/truvari:5.4.0--pyhdfd78af_0'

    input:
    tuple val(meta),
        path(query, stageAs: 'q/*'),
        path(qidx, stageAs: 'q/*'),
        path(truth, stageAs: 't/*'),
        path(tidx, stageAs: 't/*')
    val structural

    output:
    tuple val(meta),
        path('query.vcf.gz'),
        path('query.vcf.gz.tbi'),
        path('truth.vcf.gz'),
        path('truth.vcf.gz.tbi'),
        path('regions.bed'), emit: inputs

    script:
    """
    trace_context.py \\
        '$query' \\
        '$truth' \\
        ${structural ? 'structural' : 'small'}
    """
    // Stub mode validates real outputs rather than manufacturing evidence.
    stub:
    """
    trace_context.py \\
        '$query' \\
        '$truth' \\
        ${structural ? 'structural' : 'small'}
    """
}

process TRACE_EXPORT_VCF {
    tag "$tool"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"
    container 'quay.io/biocontainers/truvari:5.4.0--pyhdfd78af_0'

    input:
    tuple val(tool),
        val(metadata),
        path(files, stageAs: 'native????/*'),
        path(norms, stageAs: 'normalized????/*'),
        path(evaluated, stageAs: 'evaluated????/*'),
        val(laboratory),
        path(originals, stageAs: 'original????/*')
    tuple val(fmeta), path(fasta)
    tuple val(imeta), path(fai)
    val run_uuid

    output:
    tuple val(tool), path("${run_uuid}.${tool}*.vcf.gz"), path("${run_uuid}.${tool}*.tbi"), emit: vcfs
    path "${run_uuid}.${tool}.audit.json",                                             emit: audit
    path "${run_uuid}/native/*",                                                       emit: native_evidence, optional: true

    script:
    assert run_uuid.toString() == UUID.fromString(run_uuid.toString()).toString() : "Invalid trace run UUID: ${run_uuid}"
    def native_files     = files instanceof List ? files : [files]
    def normalized_files = norms instanceof List ? norms : [norms]
    def evaluated_files  = evaluated instanceof List ? evaluated : [evaluated]
    def original_files   = originals instanceof List ? originals : [originals]
    def n = 0
    def j = 0
    def k = 0
    def labs = laboratory.withIndex().collect { row, i ->
        row + [path: original_files[i].toString()]
    }
    def manifest = metadata.collect { group ->
        [
            inputs: group.inputs.collect { row ->
                k += 1
                row + [path: evaluated_files[k - 1].toString()]
            } + labs.findAll { lab ->
                group.inputs.any { it.callset.toString() == lab.callset.toString() }
            },
            records: group.records.collect { row ->
                n += 1
                row + [path: native_files[n - 1].toString()]
            },
            normalized: group.normalized.collect { row ->
                j += 1
                row + [path: normalized_files[j - 1].toString()]
            }
        ]
    }
    def encoded = groovy.json.JsonOutput.toJson(manifest).bytes.encodeBase64().toString()
    """
    echo '$encoded' | base64 -d > manifest.json
    export SQLITE_TMPDIR="\$PWD" TMPDIR="\$PWD"
    trace_export.py \\
        manifest.json \\
        '$fasta' \\
        '${run_uuid}.${tool}' \\
        ${task.cpus} \\
        '${workflow.launchDir}/.nextflow/trace-indexes'
    """
    // Stub mode validates real outputs rather than manufacturing evidence.
    stub:
    assert run_uuid.toString() == UUID.fromString(run_uuid.toString()).toString() : "Invalid trace run UUID: ${run_uuid}"
    def nativeFiles     = files instanceof List ? files : [files]
    def normalizedFiles = norms instanceof List ? norms : [norms]
    def evaluatedFiles  = evaluated instanceof List ? evaluated : [evaluated]
    def originalFiles   = originals instanceof List ? originals : [originals]
    def n = 0
    def j = 0
    def k = 0
    def labs = laboratory.withIndex().collect { row, i ->
        row + [path: originalFiles[i].toString()]
    }
    def manifest = metadata.collect { group ->
        [
            inputs: group.inputs.collect { row ->
                k += 1
                row + [path: evaluatedFiles[k - 1].toString()]
            } + labs.findAll { lab ->
                group.inputs.any { it.callset.toString() == lab.callset.toString() }
            },
            records: group.records.collect { row ->
                n += 1
                row + [path: nativeFiles[n - 1].toString()]
            },
            normalized: group.normalized.collect { row ->
                j += 1
                row + [path: normalizedFiles[j - 1].toString()]
            }
        ]
    }
    def encoded = groovy.json.JsonOutput.toJson(manifest).bytes.encodeBase64().toString()
    """
    echo '$encoded' | base64 -d > manifest.json
    export SQLITE_TMPDIR="\$PWD" TMPDIR="\$PWD"
    trace_export.py \\
        manifest.json \\
        '$fasta' \\
        '${run_uuid}.${tool}' \\
        ${task.cpus} \\
        '${workflow.launchDir}/.nextflow/trace-indexes'
    """
}
