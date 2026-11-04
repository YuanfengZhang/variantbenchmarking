#!/usr/bin/env python
"""审计小变异输入 FILTER、ALT 基因型和 BED 覆盖；不计算准确率。"""

import argparse
from collections import Counter
import importlib.util
import json
from pathlib import Path
from typing import Any

import pysam

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', type=Path, required=True)
    parser.add_argument('--truth-dir', type=Path, required=True)
    args = parser.parse_args()
    spec = importlib.util.spec_from_file_location('prepare_inputs', Path(__file__).with_name('prepare_inputs.py'))
    prepare = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(prepare)
    with pysam.FastaFile(str(args.fasta)) as reference:
        lengths: dict[str, int] = dict(zip(reference.references, reference.lengths))
    intervals: dict[str, list[tuple[int, int]]] = prepare.load_bed(
        args.truth_dir / 'HG002_GRCh38_v5.0q_smvar.benchmark.bed', lengths)
    result: dict[str, Any] = {}
    for label, name in (('truth', 'truth.small.compatible.vcf.gz'), ('query_all', 'deepvariant.all.compatible.vcf.gz')):
        counts: Counter[str] = Counter()
        filters: Counter[str] = Counter()
        source: Path = BASE / 'derived' / name
        with pysam.VariantFile(str(source)) as handle:
            for record in handle:
                passed: bool = prepare.is_pass(record)
                genotype: tuple[int | None, ...] = record.samples[0].get('GT', ())
                alt_gt: bool = any(allele is not None and allele > 0 for allele in genotype)
                start_in, span_in = prepare.bed_membership(record, intervals)
                status: str = 'pass_or_unfiltered' if passed else 'filtered'
                counts['records'] += 1
                counts[status] += 1
                filters[';'.join(record.filter.keys()) or '.'] += 1
                if alt_gt:
                    counts[f'{status}_alt_gt'] += 1
                    if start_in:
                        counts[f'{status}_alt_gt_bed_start'] += 1
                    if span_in:
                        counts[f'{status}_alt_gt_bed_span'] += 1
        result[label] = {'source': str(source), 'counts': dict(counts), 'filter_labels': dict(filters)}
        print(label, json.dumps(result[label], ensure_ascii=False), flush=True)
    (BASE / 'derived/small_filter_audit.json').write_text(json.dumps(result, indent=2, ensure_ascii=False) + '\n')


if __name__ == '__main__':
    main()
