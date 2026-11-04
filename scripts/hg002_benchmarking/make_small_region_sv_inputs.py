#!/usr/bin/env python
"""从已审计的派生输入准备各 SV 方法的真实小区域测试。"""

from pathlib import Path
import csv

import pysam
from local_config import read_params, write_params

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
SMALL_REGION: Path = BASE / 'small_region'


def main() -> None:
    SMALL_REGION.mkdir(parents=True, exist_ok=True)
    for analysis in ('sv_bench', 'sv_wittyer', 'sv_svanalyzer', 'sv_bnd'):
        mode: str = f'small_region_{analysis}'
        params: dict = read_params(analysis)
        with Path(params['input']).open() as handle:
            query: Path = Path(next(csv.DictReader(handle))['test_vcf'])
        for label, source in (('truth', Path(params['truth_vcf'])), ('query', query)):
            target: Path = SMALL_REGION / f'{mode}.{label}.vcf.gz'
            with pysam.VariantFile(str(source)) as inp, pysam.VariantFile(str(target), 'wz', header=inp.header) as out:
                for record in inp.fetch('chr20', 10_000_000, 20_000_000):
                    out.write(record)
            pysam.tabix_index(str(target), preset='vcf', force=True)
        sheet: Path = SMALL_REGION / f'{mode}.csv'
        with sheet.open('w', newline='') as handle:
            writer = csv.writer(handle)
            writer.writerow(['id', 'test_vcf', 'caller', 'subsample'])
            writer.writerow(['HG002', str(SMALL_REGION / f'{mode}.query.vcf.gz'), 'manta', 'HG002_HG002'])
        params.update(input=str(sheet), truth_vcf=str(SMALL_REGION / f'{mode}.truth.vcf.gz'),
                      regions_bed=str(SMALL_REGION / 'small_region_sv.bed'),
                      fasta=str(SMALL_REGION / 'reference.fa'), fai=str(SMALL_REGION / 'reference.fa.fai'),
                      genome=None, outdir=str(ROOT / 'output/HG002_GIABv5q_20261022' / mode))
        write_params(mode, params)


if __name__ == '__main__':
    main()
