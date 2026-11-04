#!/usr/bin/env python
"""生成可复现的嵌套 fixture 与官方全分层小区域参数。"""

from pathlib import Path
from typing import Any

from local_config import read_params, validate_stratifications, write_params

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'


def main() -> None:
    official: Path = ROOT / 'resources/giab_stratifications/extract_v3.6/GRCh38@all'
    validate_stratifications({
        'stratification_bed': str(official),
        'stratification_tsv': str(official / 'GRCh38-all-stratifications.tsv'),
    }, required=True)
    fixture: Path = BASE / 'small_region/stratification_fixture'
    (fixture / 'nested').mkdir(parents=True, exist_ok=True)
    (fixture / 'nested/region.bed').write_text('chr20\t10000000\t10200000\n')
    (fixture / 'fixture.tsv').write_text('nested_region\tnested/region.bed\n')
    for mode, directory, filename in (
        ('small_region_small_nested', fixture, 'fixture.tsv'),
        ('small_region_small_stratified', official, 'GRCh38-all-stratifications.tsv'),
    ):
        params: dict[str, Any] = read_params('small_region_small')
        params.update(stratification_bed=str(directory), stratification_tsv=str(directory / filename),
                      outdir=str(ROOT / 'output/HG002_GIABv5q_20261022' / mode))
        write_params(mode, params)


if __name__ == '__main__':
    main()
