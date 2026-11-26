include {
    TRACE_CONTEXT
    TRACE_EXPORT_VCF
} from '../../../modules/local/trace_export'
include { TRUVARI_PHAB               } from '../../../modules/local/truvari_phab'
include { HAPPY_PREPY as TRACE_PREPY } from '../../../modules/nf-core/happy/prepy'

workflow TRACE_EXPORT {
    take:
    evidence
    contexts
    originals
    fasta
    fai
    run_uuid
    trace_root
    trace_registry

    main:
    // Normalize once per comparison, not once per tool or per classification.
    selected = evidence.map { m, tool, kind, f -> m }.unique()
    matched  = selected.combine(contexts, by: 0)
        .filter { m, q, qi, t, ti -> q != null }
    TRACE_CONTEXT(
        matched,
        params.variant_type in ['structural', 'copynumber']
    )
    if (params.variant_type in ['structural', 'copynumber']) {
        TRUVARI_PHAB(
            TRACE_CONTEXT.out.inputs,
            fasta,
            fai
        )
        norms = TRUVARI_PHAB.out.normalized.map { m, f -> tuple(m, 'both', f) }
    } else {
        TRACE_PREPY(
            TRACE_CONTEXT.out.inputs.flatMap { m, q, qi, t, ti, bed ->
                [
                    tuple(m + [trace_side: 'query'], q, []),
                    tuple(m + [trace_side: 'truth'], t, [])
                ]
            },
            fasta,
            fai
        )
        norms = TRACE_PREPY.out.preprocessed_vcf.map { m, f ->
            def key = m.clone()
            key.remove('trace_side')
            tuple(key, m.trace_side, f)
        }
    }
    // Join one grouped normalization tuple per comparison; never pair by arrival order.
    provenance = contexts.map { m, q, qi, t, ti -> tuple(m, q, t) }
    with_indexes = evidence.flatMap { m, tool, kind, f ->
        def idx = file("${f}.tbi")
        kind != 'index' && kind != 'runinfo' && idx.exists()
            ? [tuple(m, tool, kind, f), tuple(m, tool, 'index', idx)]
            : [tuple(m, tool, kind, f)]
    }.unique()
    groups = with_indexes.groupTuple(by: [0, 1]).combine(norms.groupTuple(), by: 0)
        .combine(provenance, by: 0)
        .map { m, tool, kinds, files, sides, normalized, query, truth ->
            def rows = (0..<files.size()).collect { i ->
                [
                    kind:       kinds[i],
                    name:       files[i].name,
                    uri:        files[i].toString(),
                    query:      m.query_id ?: m.id,
                    truth:      m.truth_id ?: params.truth_id ?: 'truth',
                    caller:     m.caller ?: '',
                    sample:     m.sample ?: '',
                    comparison: m.id
                ]
            }
            def refs = (0..<normalized.size()).collect { i ->
                [side: sides[i], name: normalized[i].name]
            }
            def inputs = [
                [
                    role:       'evaluated',
                    comparison: m.id,
                    side:       'query',
                    callset:    m.query_id ?: m.id,
                    name:       query.name,
                    uri:        query.toString()
                ],
                [
                    role:       'evaluated',
                    comparison: m.id,
                    side:       'truth',
                    callset:    m.truth_id ?: params.truth_id ?: 'truth',
                    name:       truth.name,
                    uri:        truth.toString()
                ]
            ]
            tuple(tool, [records: rows, normalized: refs, inputs: inputs], files, normalized, [query, truth])
        }
        .groupTuple()
        .combine(originals.collect(flat: false).map { rows -> [laboratory: rows] })
        .map { tool, meta, fs, ns, evaluated, originals_meta ->
            def laboratory = originals_meta.laboratory
            def labs = laboratory.collect { id, file ->
                [
                    role:    'original',
                    callset: id,
                    name:    file.name,
                    uri:     file.toString()
                ]
            }
            tuple(tool, meta, fs.flatten(), ns.flatten(), evaluated.flatten(), labs, laboratory.collect { it[1] })
        }
    // Initialize only when evidence exists (cnveval-only must not create trace output).
    dated_groups = groups.map { tool, meta, fs, ns, evaluated, labs, originals_files ->
        def run = TraceRunMetadata.resolve(trace_root, run_uuid.toString(), trace_registry)
        def records = meta.collect { group ->
            group + [records: group.records.collect { row ->
                row + [
                    tool:         tool,
                    date:         run.date,
                    run_uuid:     run_uuid.toString(),
                    publish_root: trace_root.toString()
                ]
            }]
        }
        tuple(tool, records, fs, ns, evaluated, labs, originals_files)
    }
    TRACE_EXPORT_VCF(
        dated_groups,
        fasta,
        fai,
        run_uuid
    )
    emit:
    vcfs = TRACE_EXPORT_VCF.out.vcfs
}
