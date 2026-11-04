#!/usr/bin/env python
"""校验指定本地参考与输入，生成可追溯的 HG002 评估派生文件。"""

from __future__ import annotations

import argparse
import bisect
import csv
import hashlib
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path
from typing import Any

import pysam

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
OUT: Path = BASE / 'derived'
CANONICAL: set[str] = {f'chr{i}' for i in range(1, 23)} | {'chrX', 'chrY'}


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def load_bed(path: Path, lengths: dict[str, int]) -> dict[str, list[tuple[int, int]]]:
    intervals: dict[str, list[tuple[int, int]]] = {}
    for line in path.read_text().splitlines():
        if not line or line.startswith(('#', 'track', 'browser')):
            continue
        contig, start_text, end_text, *_ = line.split()
        start, end = int(start_text), int(end_text)
        if contig not in lengths or not 0 <= start < end <= lengths[contig]:
            raise ValueError(f'非法 BED 坐标：{path}: {line}')
        values = intervals.setdefault(contig, [])
        if values and start < values[-1][1]:
            raise ValueError(f'BED 未排序或存在重叠：{path}: {line}')
        values.append((start, end))
    return intervals


def bed_membership(record: pysam.VariantRecord, intervals: dict[str, list[tuple[int, int]]]) -> tuple[bool, bool]:
    values = intervals.get(record.contig, [])
    index = bisect.bisect_right(values, (record.start, 10**12)) - 1
    if index < 0:
        return False, False
    left, right = values[index]
    return left <= record.start < right, left <= record.start and record.stop <= right


def is_pass(record: pysam.VariantRecord) -> bool:
    return not record.filter.keys() or set(record.filter.keys()) == {'PASS'}


def variant_size(record: pysam.VariantRecord) -> int | None:
    if len(record.alts or ()) != 1:
        return None
    alt: str = record.alts[0]
    if '[' in alt or ']' in alt or alt == '*':
        return None
    value: Any = record.info.get('SVLEN')
    if isinstance(value, tuple):
        value = value[0] if len(value) == 1 else None
    if value is not None:
        return abs(int(value))
    if alt.startswith('<'):
        svtype: str = str(record.info.get('SVTYPE', ''))
        if svtype in ('DEL', 'DUP', 'INV') and record.stop > record.pos:
            return record.stop - record.pos
        return None
    return abs(len(alt) - len(record.ref))


def resolve(record: pysam.VariantRecord, reference: pysam.FastaFile) -> tuple[pysam.VariantRecord | None, str]:
    alt: str = record.alts[0]
    if '[' in alt or ']' in alt:
        return None, 'breakend'
    if not alt.startswith('<'):
        return record.copy(), 'original_sequence'
    converted = record.copy()
    if (variant_size(record) or 0) > 1_000_000:
        return None, 'sequence_resolution_limit_1Mb'
    if alt == '<DEL>':
        sequence: str = reference.fetch(record.contig, record.start, record.stop).upper()
        if len(sequence) - 1 != variant_size(record):
            return None, 'inconsistent_deletion_length'
        converted.alleles = (sequence, sequence[0])
        converted.stop = record.stop
        return converted, 'reference_resolved_deletion'
    if alt == '<DUP:TANDEM>':
        anchor: str = reference.fetch(record.contig, record.start, record.start + 1).upper()
        sequence = reference.fetch(record.contig, record.start + 1, record.stop).upper()
        if len(sequence) != variant_size(record):
            return None, 'inconsistent_tandem_duplication_length'
        converted.alleles = (anchor, anchor + sequence)
        converted.stop = record.start + 1
        converted.info['SVTYPE'] = 'INS'
        converted.info['SVLEN'] = (len(sequence),) if isinstance(record.info.get('SVLEN'), tuple) else len(sequence)
        return converted, 'reference_resolved_tandem_duplication'
    if alt == '<INS>' and record.info.get('SVINSSEQ'):
        sequence = str(record.info['SVINSSEQ']).upper()
        if len(sequence) == variant_size(record) and set(sequence) <= set('ACGTN'):
            converted.alleles = (record.ref.upper(), record.ref.upper() + sequence)
            converted.stop = record.start + len(record.ref)
            return converted, 'full_insertion_sequence'
    return None, 'unresolved_symbolic_allele'


def finish(path: Path) -> None:
    pysam.tabix_index(str(path), preset='vcf', force=True)
    with pysam.VariantFile(str(path)) as handle:
        next(iter(handle), None)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', type=Path, required=True)
    parser.add_argument('--truth-dir', type=Path, required=True)
    parser.add_argument('--small-query', type=Path, required=True)
    parser.add_argument('--sv-query', type=Path, required=True)
    parser.add_argument('--output-dir', type=Path, default=OUT)
    args = parser.parse_args()
    fasta: Path = args.fasta.resolve(strict=True)
    truth_dir: Path = args.truth_dir.resolve(strict=True)
    output: Path = args.output_dir.resolve()
    sources: dict[str, Path] = {
        'small_truth': truth_dir / 'HG002_GRCh38_v5.0q_smvar.vcf.gz',
        'sv_truth': truth_dir / 'HG002_GRCh38_v5.0q_stvar.vcf.gz',
        'small_query': args.small_query.resolve(strict=True),
        'sv_query': args.sv_query.resolve(strict=True),
    }
    output.mkdir(parents=True, exist_ok=True)
    signature: dict[str, Any] = {'script_sha256': digest(Path(__file__)), 'inputs': {}}
    for name, path in sources.items():
        signature['inputs'][name] = {'path': str(path), 'sha256': digest(path)}
    signature['reference'] = {'path': str(fasta), 'sha256': digest(fasta), 'fai_sha256': digest(Path(f'{fasta}.fai'))}
    for kind in ('smvar', 'stvar'):
        path = truth_dir / f'HG002_GRCh38_v5.0q_{kind}.benchmark.bed'
        signature[f'{kind}_bed'] = {'path': str(path), 'sha256': digest(path)}
    manifest_path: Path = output / 'manifest.json'
    if manifest_path.exists():
        previous: dict[str, Any] = json.loads(manifest_path.read_text())
        if previous.get('signature') == signature and all((output / name).is_file() and (output / f'{name}.tbi').is_file() for name in previous.get('outputs', [])):
            print('已完成的输入校验及派生文件签名一致，复用。', flush=True)
            return
        raise RuntimeError('已有派生产物与当前签名不一致；保留旧目录并使用新的派生目录，不能覆盖。')

    results: dict[str, Any] = {'signature': signature, 'validation': {}, 'outputs': []}
    with pysam.FastaFile(str(fasta)) as reference:
        lengths: dict[str, int] = dict(zip(reference.references, reference.lengths))
        beds = {kind: load_bed(truth_dir / f'HG002_GRCh38_v5.0q_{kind}.benchmark.bed', lengths) for kind in ('smvar', 'stvar')}

        @lru_cache(maxsize=32)
        def sequence_block(contig: str, block: int) -> str:
            return reference.fetch(contig, block * 1_048_576, min((block + 1) * 1_048_576, lengths[contig])).upper()

        def validate_ref(record: pysam.VariantRecord) -> bool:
            if record.contig not in lengths:
                return False
            start: int = record.start
            end: int = start + len(record.ref)
            if end > lengths[record.contig]:
                return False
            block: int = start // 1_048_576
            if (end - 1) // 1_048_576 == block:
                actual = sequence_block(record.contig, block)[start % 1_048_576:(start % 1_048_576) + len(record.ref)]
            else:
                actual = reference.fetch(record.contig, start, end).upper()
            return actual == record.ref.upper()

        for key, source in sources.items():
            print(f'校验 {key}: {source}', flush=True)
            counters: Counter[str] = Counter()
            with pysam.VariantFile(str(source)) as vcf:
                previous_contig: str | None = None
                previous_pos: int = -1
                completed_contigs: set[str] = set()
                writers: dict[str, pysam.VariantFile] = {}
                if key == 'small_truth':
                    writers['truth.small.compatible.vcf.gz'] = pysam.VariantFile(str(output / 'truth.small.compatible.vcf.gz'), 'wz', header=vcf.header)
                if key == 'small_query':
                    writers['deepvariant.all.compatible.vcf.gz'] = pysam.VariantFile(str(output / 'deepvariant.all.compatible.vcf.gz'), 'wz', header=vcf.header)
                    writers['deepvariant.pass.vcf.gz'] = pysam.VariantFile(str(output / 'deepvariant.pass.vcf.gz'), 'wz', header=vcf.header)
                elif key == 'sv_truth':
                    for name in ('truth.context.nostar.vcf.gz', 'truth.sv50.pass.vcf.gz'):
                        writers[name] = pysam.VariantFile(str(output / name), 'wz', header=vcf.header)
                elif key == 'sv_query':
                    for name in ('manta.known.pass.vcf.gz', 'manta.resolved.pass.vcf.gz', 'manta.resolved.sv50.pass.vcf.gz', 'manta.bnd_input.pass.vcf.gz'):
                        writers[name] = pysam.VariantFile(str(output / name), 'wz', header=vcf.header)
                audit_handle = (output / 'manta.coverage.tsv').open('w', newline='') if key == 'sv_query' else None
                audit = csv.writer(audit_handle, delimiter='\t') if audit_handle else None
                if audit:
                    audit.writerow(['id', 'chrom', 'pos', 'end', 'type', 'filter', 'size', 'bed_start', 'bed_span', 'resolution', 'bench', 'refine', 'wittyer', 'svanalyzer', 'bndeval', 'exclusion'])
                mismatch_handle = (output / f'{key}.reference_exclusions.tsv').open('w', newline='')
                mismatch_writer = csv.writer(mismatch_handle, delimiter='\t')
                mismatch_writer.writerow(['chrom', 'pos', 'end', 'ref_length', 'ref_prefix', 'reason'])
                try:
                    for record in vcf:
                        counters['records'] += 1
                        if record.contig != previous_contig:
                            if record.contig in completed_contigs:
                                raise ValueError(f'VCF contig 不连续：{source}: {record.contig}')
                            if previous_contig:
                                completed_contigs.add(previous_contig)
                            previous_contig, previous_pos = record.contig, -1
                        if record.pos < previous_pos:
                            raise ValueError(f'VCF 未排序：{source}: {record.contig}:{record.pos}')
                        previous_pos = record.pos
                        if not validate_ref(record):
                            bed = beds['smvar' if key.startswith('small') else 'stvar']
                            overlap: bool = any(record.start < end + 5000 and record.stop > start - 5000 for start, end in bed.get(record.contig, []))
                            if overlap:
                                raise ValueError(f'评价区或 5kb 上下文内 REF 不兼容：{key}: {record.contig}:{record.pos}-{record.stop}')
                            mismatch_writer.writerow([record.contig, record.pos, record.stop, len(record.ref), record.ref[:60], 'outside_benchmark_context_reference_incompatible'])
                            counters['outside_benchmark_reference_excluded'] += 1
                            continue
                        counters['ref_verified'] += 1
                        if is_pass(record):
                            counters['pass_or_unfiltered'] += 1
                        if key == 'small_truth':
                            writers['truth.small.compatible.vcf.gz'].write(record)
                        elif key == 'small_query':
                            writers['deepvariant.all.compatible.vcf.gz'].write(record)
                            if is_pass(record):
                                writers['deepvariant.pass.vcf.gz'].write(record)
                        elif key == 'sv_truth':
                            if '*' not in (record.alts or ()):
                                writers['truth.context.nostar.vcf.gz'].write(record)
                                size = variant_size(record)
                                if size is not None and size >= 50 and is_pass(record):
                                    writers['truth.sv50.pass.vcf.gz'].write(record)
                                    counters['pass_sv50'] += 1
                        elif key == 'sv_query':
                            size = variant_size(record)
                            alt = (record.alts or ('',))[0]
                            bnd: bool = '[' in alt or ']' in alt
                            start_in, span_in = bed_membership(record, beds['stvar'])
                            resolved, reason = resolve(record, reference)
                            eligible: bool = is_pass(record) and record.contig in CANONICAL
                            known: bool = eligible and not bnd and size is not None
                            complete: bool = known and resolved is not None
                            sv50: bool = size is not None and size >= 50
                            bnd_input: bool = eligible and (bnd or (complete and sv50))
                            if known:
                                writers['manta.known.pass.vcf.gz'].write(record)
                            if complete:
                                writers['manta.resolved.pass.vcf.gz'].write(resolved)
                                if sv50:
                                    writers['manta.resolved.sv50.pass.vcf.gz'].write(resolved)
                            if bnd_input:
                                writers['manta.bnd_input.pass.vcf.gz'].write(record if bnd else resolved)
                            counters[f'resolution:{reason}'] += 1
                            exclusions: list[str] = []
                            if not eligible:
                                exclusions.append('filter_or_noncanonical')
                            if not bnd and size is None:
                                exclusions.append('unknown_exact_size')
                            if not bnd and not sv50:
                                exclusions.append('not_proven_sv50')
                            if not start_in:
                                exclusions.append('start_outside_bed')
                            assert audit is not None
                            audit.writerow([record.id, record.contig, record.pos, record.stop, record.info.get('SVTYPE', ''), ';'.join(record.filter.keys()) or '.', size, int(start_in), int(span_in), reason, int(known and sv50), int(complete and sv50), int(known and sv50), int(complete and sv50), int(bnd_input), ';'.join(exclusions)])
                finally:
                    mismatch_handle.close()
                    for writer in writers.values():
                        writer.close()
                    if audit_handle:
                        audit_handle.close()
                for name in writers:
                    finish(output / name)
                    results['outputs'].append(name)
                results['validation'][key] = dict(counters)
                print(f'完成 {key}: {dict(counters)}', flush=True)
        results['beds'] = {kind: {'intervals': sum(len(v) for v in bed.values()), 'bases': sum(end - start for v in bed.values() for start, end in v)} for kind, bed in beds.items()}
    manifest_path.write_text(json.dumps(results, indent=2, ensure_ascii=False) + '\n')
    print(f'完成：{manifest_path}', flush=True)


if __name__ == '__main__':
    main()
