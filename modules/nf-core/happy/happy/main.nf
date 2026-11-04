process HAPPY_HAPPY {
    tag "$meta.id"
    label 'process_medium'

    // WARN: Version information not provided by tool on CLI. Please update version string below when bumping container versions.
    conda "${moduleDir}/environment.yml"
    container "${ workflow.containerEngine in ['singularity', 'apptainer'] && !task.ext.singularity_pull_docker_container ?
        'https://community-cr-prod.seqera.io/docker/registry/v2/blobs/sha256/41/411c9388ad3bf1f1f0af4f59507c3e4367f25473e572bd862a18b40a2bb0735d/data':
        'community.wave.seqera.io/library/hap.py_gzip_rtg-tools:6ff83cc387a8526f' }"

    input:
    tuple val(meta), path(query_vcf), path(truth_vcf), path(regions_bed), path(targets_bed)
    tuple val(meta2), path(fasta)
    tuple val(meta3), path(fasta_fai)
    tuple val(meta4), path(false_positives_bed)
    tuple val(meta5), path(stratification_tsv)
    tuple val(meta6), path(stratification_beds)

    output:
    tuple val(meta), path('*.summary.csv')                      , emit: summary_csv
    tuple val(meta), path('*.roc.all.csv.gz')                   , emit: roc_all_csv
    tuple val(meta), path('*.roc.Locations.INDEL.csv.gz')       , emit: roc_indel_locations_csv
    tuple val(meta), path('*.roc.Locations.INDEL.PASS.csv.gz')  , emit: roc_indel_locations_pass_csv
    tuple val(meta), path('*.roc.Locations.SNP.csv.gz')         , emit: roc_snp_locations_csv
    tuple val(meta), path('*.roc.Locations.SNP.PASS.csv.gz')    , emit: roc_snp_locations_pass_csv
    tuple val(meta), path('*.extended.csv')                     , emit: extended_csv
    tuple val(meta), path('*.runinfo.json')                     , emit: runinfo
    tuple val(meta), path('*.metrics.json.gz')                  , emit: metrics_json
    tuple val(meta), path('*.vcf.gz')                           , emit: vcf, optional:true
    tuple val(meta), path('*.tbi')                              , emit: tbi, optional:true
    tuple val("${task.process}"), val('happy'), val(task.ext.happy_version ?: '0.3.15'), topic: versions, emit: versions_happy

    when:
    task.ext.when == null || task.ext.when

    script:
    def args = task.ext.args ?: ''
    def prefix = task.ext.prefix ?: "${meta.id}"
    def rtg_memory = Math.max(1L, (task.memory.toMega() * 0.75) as long)
    def regions = regions_bed ? "-R ${regions_bed}" : ""
    def targets = targets_bed ? "-T ${targets_bed}" : ""
    def false_positives = false_positives_bed ? "--false-positives ${false_positives_bed}" : ""
    def stratification = stratification_tsv && stratification_beds ? '--stratification stratification.local.tsv' : ''
    def prepare_stratification = stratification ? """
    python - '${stratification_tsv}' ${stratification_beds} <<'PY_STRATIFICATION'
import os
import sys

roots = [path if os.path.isdir(path) else os.path.dirname(path) for path in sys.argv[2:]]
with open(sys.argv[1]) as source, open('stratification.local.tsv', 'w') as output:
    for line in source:
        label, separator, path = line.rstrip('\\r\\n').partition('\\t')
        if not label and not separator:
            continue
        if not label or not path:
            raise ValueError('Invalid stratification row: %r' % line)
        candidates = [path]
        if not os.path.isabs(path):
            candidates.extend(os.path.join(root, path) for root in roots)
        resolved = next((candidate for candidate in candidates if os.path.isfile(candidate)), None)
        if resolved is None:
            raise IOError('Stratification BED not found: %s' % path)
        output.write('%s\\t%s\\n' % (label, os.path.abspath(resolved)))
PY_STRATIFICATION
    """ : ''
    """
    ${prepare_stratification}
    export RTG_MEM=${rtg_memory}M
    hap.py \\
        ${truth_vcf} \\
        ${query_vcf} \\
        ${args} \\
        --reference ${fasta} \\
        --threads ${task.cpus} \\
        ${regions} \\
        ${targets} \\
        ${false_positives} \\
        ${stratification} \\
        -o ${prefix}
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "" | gzip > ${prefix}.roc.all.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.INDEL.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.INDEL.PASS.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.SNP.csv.gz
    echo "" | gzip > ${prefix}.roc.Locations.SNP.PASS.csv.gz
    echo "" | gzip > ${prefix}.metrics.json.gz
    echo "" | gzip > ${prefix}.vcf.gz
    touch ${prefix}.vcf.gz.tbi
    touch ${prefix}.summary.csv
    touch ${prefix}.extended.csv
    touch ${prefix}.runinfo.json

    """
}
