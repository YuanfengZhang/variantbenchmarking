#!/usr/bin/env python
"""准备 chr20 小区域真实数据，检验本地参考与完整报告接线。"""

import argparse
from pathlib import Path
import csv
import pysam
from local_config import read_params, write_params

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
SMALL_REGION: Path = BASE / 'small_region'
REFERENCE: Path = SMALL_REGION / 'reference.fa'


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fasta', type=Path, required=True)
    parser.add_argument('--truth-dir', type=Path, required=True)
    parser.add_argument('--small-query', type=Path, required=True)
    parser.add_argument('--sv-query', type=Path, required=True)
    args = parser.parse_args()
    SMALL_REGION.mkdir(parents=True, exist_ok=True)
    if not REFERENCE.exists():
        with pysam.FastaFile(str(args.fasta)) as handle:
            seq: str = handle.fetch('chr20')
        with REFERENCE.open('w') as out:
            out.write('>chr20\n')
            for pos in range(0, len(seq), 60):
                out.write(seq[pos:pos + 60] + '\n')
        pysam.faidx(str(REFERENCE))
    for mode, kind, query in [('small_region_small', 'smvar', args.small_query),
                               ('small_region_sv_refine', 'stvar', args.sv_query)]:
        small: bool = kind == 'smvar'
        left, right = (10_000_000, 10_200_000) if small else (10_000_000, 20_000_000)
        truth: Path = args.truth_dir / f'HG002_GRCh38_v5.0q_{kind}.vcf.gz'
        for label, path in [('truth', truth), ('query', query)]:
            target: Path = SMALL_REGION / f'{mode}.{label}.vcf.gz'
            with pysam.VariantFile(str(path)) as inp, pysam.VariantFile(str(target), 'wz', header=inp.header) as out:
                for rec in inp.fetch('chr20', left, right):
                    if '*' in (rec.alts or ()):
                        continue
                    if rec.filter.keys() and set(rec.filter.keys()) != {'PASS'}:
                        continue
                    if not small and any(alt.startswith('<') or '[' in alt or ']' in alt for alt in rec.alts):
                        continue
                    out.write(rec)
            pysam.tabix_index(str(target), preset='vcf', force=True)
        bed: Path = SMALL_REGION / ('small_region_small.bed' if small else 'small_region_sv.bed')
        with bed.open('w') as out:
            for line in (args.truth_dir / f'HG002_GRCh38_v5.0q_{kind}.benchmark.bed').read_text().splitlines():
                chrom, start, end, *_ = line.split()
                a, b = max(left, int(start)), min(right, int(end))
                if chrom == 'chr20' and a < b:
                    out.write(f'{chrom}\t{a}\t{b}\n')
        sheet: Path = SMALL_REGION / f'{mode}.csv'
        with sheet.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['id', 'test_vcf', 'caller', 'subsample'])
            writer.writerow(['HG002', str(SMALL_REGION / f'{mode}.query.vcf.gz'), 'deepvariant' if small else 'manta', 'HG002' if small else 'HG002_HG002'])
        params: dict = read_params('small_pass' if small else 'sv_refine')
        params.update(input=str(sheet), truth_vcf=str(SMALL_REGION / f'{mode}.truth.vcf.gz'), regions_bed=str(bed),
                      fasta=str(REFERENCE), fai=f'{REFERENCE}.fai', genome=None, preprocess='split_multiallelic,deduplicate,normalize,prepy' if small else '',
                      outdir=str(ROOT / 'output/HG002_GIABv5q_20261022' / mode))
        params.pop('stratification_bed', None)
        params.pop('stratification_tsv', None)
        write_params(mode, params)


if __name__ == '__main__':
    main()
