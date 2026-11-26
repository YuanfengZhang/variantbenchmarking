#!/usr/bin/env python3
"""Prepare independent biological haplotypes, not a pooled error callset."""

import heapq
import re
import sys
from pathlib import Path
from typing import Iterator

import pysam


def prepare(path: str, side: str, structural: bool) -> None:
    with pysam.VariantFile(path) as src:
        if len(src.header.samples) != 1:
            raise ValueError(f'{path}: expected one benchmark sample, got {list(src.header.samples)}')
        header = pysam.VariantHeader()
        for rec in src.header.records:
            if rec.key not in ('fileformat', 'FILTER') or rec.get('ID') != 'PASS':
                header.add_record(rec)
        header.add_sample(side)
        with pysam.VariantFile(f'{side}.vcf.gz', 'wz', header=header) as out, open(f'{side}.bed', 'w') as bed:
            for rec in src:
                if structural:
                    gt = rec.samples[0].get('GT') or ()
                    if not gt or any(a is None for a in gt) or (len(set(gt)) > 1 and not rec.samples[0].phased):
                        continue
                    if (
                        any(not re.fullmatch('[ACGTNacgtn]+', a) for a in rec.alleles)
                        or max(map(len, rec.alleles)) > 50000
                    ):
                        continue
                    print(rec.chrom, rec.start, rec.stop, sep='\t', file=bed)
                out.write(rec)
    pysam.tabix_index(f'{side}.vcf.gz', preset='vcf', force=True)


def intervals(path: str, ranks: dict[str, int]) -> Iterator[tuple[int, str, int, int]]:
    with open(path) as src:
        for line in src:
            chrom, start, end = line.split()
            yield ranks[chrom], chrom, int(start), int(end)


def main() -> None:
    query, truth, mode = sys.argv[1:]
    for path, side in [(query, 'query'), (truth, 'truth')]:
        prepare(path, side, mode == 'structural')
    # Sort only sparse SV intervals; contig header order may differ between inputs.
    with pysam.VariantFile(query) as q, pysam.VariantFile(truth) as t:
        ranks = {c: i for i, c in enumerate(dict.fromkeys([*q.header.contigs, *t.header.contigs]))}
    regions = sorted((*intervals('truth.bed', ranks), *intervals('query.bed', ranks)))
    with open('regions.bed', 'w') as out:
        previous = None
        for _, chrom, start, end in regions:
            if previous and previous[0] == chrom and start <= previous[2] + 200:
                previous = chrom, previous[1], max(previous[2], end)
            else:
                if previous:
                    print(*previous, sep='\t', file=out)
                previous = chrom, start, end
        if previous:
            print(*previous, sep='\t', file=out)


if __name__ == '__main__':
    main()
