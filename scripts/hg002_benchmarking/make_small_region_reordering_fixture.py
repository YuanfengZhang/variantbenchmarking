#!/usr/bin/env python
"""生成故意引起左对齐坐标回退的合成回归 fixture，不作为真实准确率结果。"""

import csv
from pathlib import Path
from typing import Any

import pysam
from local_config import read_params, write_params

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'


def main() -> None:
    directory: Path = BASE / 'small_region/reordering_fixture'
    directory.mkdir(parents=True, exist_ok=True)
    reference: Path = directory / 'reference.fa'
    reference.write_text('>chr1\n' + 'A' * 10_000 + '\n')
    pysam.faidx(str(reference))
    variant: Path = directory / 'variants.vcf.gz'
    header = pysam.VariantHeader()
    header.contigs.add('chr1', length=10_000)
    header.formats.add('GT', 1, 'String', 'Genotype')
    header.add_sample('HG002')
    with pysam.VariantFile(str(variant), 'wz', header=header) as handle:
        for start, alleles in ((1999, ('A', 'C')), (7999, ('A', 'G')), (8999, ('AA', 'A'))):
            record = header.new_record(contig='chr1', start=start, alleles=alleles, qual=60)
            record.filter.add('PASS')
            record.samples['HG002']['GT'] = (0, 1)
            handle.write(record)
    pysam.tabix_index(str(variant), preset='vcf', force=True)
    bed: Path = directory / 'regions.bed'
    bed.write_text('chr1\t0\t10000\n')
    sheet: Path = directory / 'samples.csv'
    with sheet.open('w', newline='') as handle:
        writer = csv.writer(handle)
        writer.writerow(['id', 'test_vcf', 'caller', 'subsample'])
        writer.writerow(['HG002', str(variant), 'deepvariant', 'HG002'])
    params: dict[str, Any] = read_params('small_region_small')
    params.update(input=str(sheet), truth_vcf=str(variant), regions_bed=str(bed),
                  fasta=str(reference), fai=f'{reference}.fai', genome=None,
                  outdir=str(ROOT / 'output/HG002_GIABv5q_20261022/small_region_small_reordering_fixture'))
    write_params('small_region_small_reordering_fixture', params)


if __name__ == '__main__':
    main()
