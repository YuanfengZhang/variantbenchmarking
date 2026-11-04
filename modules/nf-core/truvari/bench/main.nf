process TRUVARI_BENCH {
    tag "$meta.id"
    label 'process_single'

    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/truvari:5.4.0--pyhdfd78af_0':
        'biocontainers/truvari:5.4.0--pyhdfd78af_0' }"

    input:
    tuple val(meta), path(vcf), path(tbi), path(truth_vcf), path(truth_tbi), path(bed)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fai)

    output:
    tuple val(meta), path("*.fn.vcf.gz")         , emit: fn_vcf
    tuple val(meta), path("*.fn.vcf.gz.tbi")     , emit: fn_tbi
    tuple val(meta), path("*.fp.vcf.gz")         , emit: fp_vcf
    tuple val(meta), path("*.fp.vcf.gz.tbi")     , emit: fp_tbi
    tuple val(meta), path("*.tp-base.vcf.gz")    , emit: tp_base_vcf
    tuple val(meta), path("*.tp-base.vcf.gz.tbi"), emit: tp_base_tbi
    tuple val(meta), path("*.tp-comp.vcf.gz")    , emit: tp_comp_vcf
    tuple val(meta), path("*.tp-comp.vcf.gz.tbi"), emit: tp_comp_tbi
    tuple val(meta), path("*.summary.json")     , emit: summary
    tuple val(meta), path("*.log.txt")          , emit: log
    tuple val(meta), path("*.benchdir")         , emit: benchdir
    tuple val(meta), path("*.refine.variant_summary.json"), emit: refine_summary, optional: true
    tuple val(meta), path("*.refine.region_summary.json"), emit: refine_regions, optional: true
    tuple val("${task.process}"), val('truvari'), eval("truvari version | sed 's/Truvari v//'"), topic: versions, emit: versions_truvari

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def regions = bed ? "--includebed $bed" : ""
    def refine_args = task.ext.args2 ?: '--use-original-vcfs'
    def refine = params.truvari_refine ? """
    truvari refine --threads ${task.cpus} ${refine_args} ${prefix}.benchdir
    cp ${prefix}.benchdir/refine.variant_summary.json ${prefix}.refine.variant_summary.json
    cp ${prefix}.benchdir/refine.region_summary.json ${prefix}.refine.region_summary.json
    """ : ''

    """
    truvari bench \\
        --base ${truth_vcf} \\
        --comp ${vcf} \\
        --reference ${fasta} \\
        --output ${prefix}.benchdir \\
        ${regions} \\
        ${args}

    ${refine}

    for name in fn.vcf.gz fn.vcf.gz.tbi fp.vcf.gz fp.vcf.gz.tbi tp-base.vcf.gz tp-base.vcf.gz.tbi tp-comp.vcf.gz tp-comp.vcf.gz.tbi summary.json log.txt; do
        cp ${prefix}.benchdir/\$name ${prefix}.\$name
    done
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def refine = params.truvari_refine ? "touch ${prefix}.refine.variant_summary.json ${prefix}.refine.region_summary.json" : ''
    """
    mkdir ${prefix}.benchdir
    echo | gzip > ${prefix}.fn.vcf.gz
    touch ${prefix}.fn.vcf.gz.tbi
    echo | gzip > ${prefix}.fp.vcf.gz
    touch ${prefix}.fp.vcf.gz.tbi
    echo | gzip > ${prefix}.tp-base.vcf.gz
    touch ${prefix}.tp-base.vcf.gz.tbi
    echo | gzip > ${prefix}.tp-comp.vcf.gz
    touch ${prefix}.tp-comp.vcf.gz.tbi
    touch ${prefix}.summary.json
    touch ${prefix}.log.txt
    ${refine}
    """
}
