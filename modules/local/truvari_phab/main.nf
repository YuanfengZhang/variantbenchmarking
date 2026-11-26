process TRUVARI_PHAB {
    tag "$meta.id"
    label 'process_medium'
    conda "${moduleDir}/environment.yml"
    container 'quay.io/biocontainers/truvari:5.4.0--pyhdfd78af_0'

    input:
    tuple val(meta), path(q), path(qi), path(t), path(ti), path(bed)
    tuple val(fmeta), path(fasta)
    tuple val(imeta), path(fai)

    output:
    tuple val(meta), path('harmonized.vcf.gz'), emit: normalized
    tuple val("${task.process}"), val('truvari'), eval('truvari version'),   topic: versions, emit: versions_truvari
    tuple val("${task.process}"), val("trace_phab"), val("reference-anchor-v1"),topic: versions, emit: versions_trace_phab

    script:
    def args = task.ext.args ?: '--align mafft'
    """
    if [ -s '$bed' ]; then
        cat > phab-extra-args.txt <<'PHAB_ARGS'
$args
PHAB_ARGS
        trace_phab_split.py \\
            '$bed' \\
            --args-file phab-extra-args.txt
        for part in phab-part.*.bed; do
            echo "PHAB chunk \$part"
            trace_phab.py \\
                --threads ${task.cpus} \\
                $args \\
                -r "\$part" \\
                -f '$fasta' \\
                -o "out-\$part.vcf.gz" \\
                '$t' \\
                '$q'
        done
        trace_phab_merge.py \\
            'out-phab-part.*.vcf.gz' \\
            harmonized.vcf.gz
    else
        cp '$q' harmonized.vcf.gz
    fi
    """

    // Stub mode validates real outputs rather than manufacturing evidence.
    stub:
    def args = task.ext.args ?: '--align mafft'
    """
    if [ -s '$bed' ]; then
        cat > phab-extra-args.txt <<'PHAB_ARGS'
$args
PHAB_ARGS
        trace_phab_split.py \\
            '$bed' \\
            --args-file phab-extra-args.txt
        for part in phab-part.*.bed; do
            echo "PHAB chunk \$part"
            trace_phab.py \\
                --threads ${task.cpus} \\
                $args \\
                -r "\$part" \\
                -f '$fasta' \\
                -o "out-\$part.vcf.gz" \\
                '$t' \\
                '$q'
        done
        trace_phab_merge.py \\
            'out-phab-part.*.vcf.gz' \\
            harmonized.vcf.gz
    else
        cp '$q' harmonized.vcf.gz
    fi
    """
}
