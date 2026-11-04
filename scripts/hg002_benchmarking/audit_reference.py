#!/usr/bin/env python
"""逐碱基核对 Sarek 调用参考与指定评价参考的 canonical 序列，不修改任何参考。"""

import argparse
import hashlib
import json
from pathlib import Path
from typing import Any

import pysam

ROOT: Path = Path(__file__).resolve().parents[2]
OUT: Path = ROOT / 'resources/hg002_benchmarking/derived/reference_compatibility.json'
CONTIGS: list[str] = [f'chr{i}' for i in range(1, 23)] + ['chrX', 'chrY']


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--calling-fasta', type=Path, required=True)
    parser.add_argument('--benchmark-fasta', type=Path, required=True)
    parser.add_argument('--output', type=Path, default=OUT)
    args = parser.parse_args()
    calling_fasta: Path = args.calling_fasta.resolve(strict=True)
    benchmark_fasta: Path = args.benchmark_fasta.resolve(strict=True)
    result: dict[str, Any] = {'calling_fasta': str(calling_fasta), 'benchmark_fasta': str(benchmark_fasta), 'contigs': {}}
    with pysam.FastaFile(str(calling_fasta)) as calling, pysam.FastaFile(str(benchmark_fasta)) as benchmark:
        for contig in CONTIGS:
            length_a: int = calling.get_reference_length(contig)
            length_b: int = benchmark.get_reference_length(contig)
            hash_a = hashlib.sha256()
            hash_b = hashlib.sha256()
            differences: int = abs(length_a - length_b)
            examples: list[int] = []
            for start in range(0, max(length_a, length_b), 1_048_576):
                sequence_a: str = calling.fetch(contig, start, min(start + 1_048_576, length_a)).upper() if start < length_a else ''
                sequence_b: str = benchmark.fetch(contig, start, min(start + 1_048_576, length_b)).upper() if start < length_b else ''
                hash_a.update(sequence_a.encode('ascii'))
                hash_b.update(sequence_b.encode('ascii'))
                if sequence_a != sequence_b:
                    for offset, (left, right) in enumerate(zip(sequence_a, sequence_b)):
                        if left != right:
                            differences += 1
                            if len(examples) < 10:
                                examples.append(start + offset + 1)
            result['contigs'][contig] = {
                'calling_length': length_a, 'benchmark_length': length_b,
                'calling_uppercase_sha256': hash_a.hexdigest(),
                'benchmark_uppercase_sha256': hash_b.hexdigest(),
                'different_bases_including_length_difference': differences,
                'example_mismatch_positions_1based': examples,
            }
            print(f'{contig}\t{length_a}\t{length_b}\tdifferent_bases={differences}', flush=True)
    result['canonical_sequences_identical_ignoring_case'] = all(
        item['calling_uppercase_sha256'] == item['benchmark_uppercase_sha256'] for item in result['contigs'].values()
    )
    result['note'] = '评价始终使用用户指定的 benchmark_fasta；此审计不替代参与评价 VCF 的完整 REF 校验。'
    args.output.parent.mkdir(parents=True, exist_ok=True)
    args.output.write_text(json.dumps(result, indent=2, ensure_ascii=False) + '\n')


if __name__ == '__main__':
    main()
