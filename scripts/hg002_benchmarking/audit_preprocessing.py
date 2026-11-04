#!/usr/bin/env python
"""核对排序前后记录守恒、输出顺序、索引和 small PASS/ALL 的 GT 过滤后等价性。"""

import argparse
import csv
import gzip
import hashlib
import importlib.util
import json
from pathlib import Path
import re
from typing import Any

import pysam

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
OUTPUT: Path = ROOT / 'output/HG002_GIABv5q_20261022'
MODES: tuple[str, ...] = ('small_pass', 'small_all', 'small_region_small_reordering_fixture', 'small_region_small_stratified')
SPEC = importlib.util.spec_from_file_location('hg002_execution_audit', Path(__file__).with_name('audit_results.py'))
AUDIT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)


def signature(path: Path, require_sorted: bool) -> dict[str, Any]:
    count: int = 0
    multiset: int = 0
    ordered = hashlib.sha256()
    contigs: dict[bytes, int] = {}
    previous: tuple[int, int] = (-1, -1)
    first: tuple[str, int] | None = None
    sample_header: str | None = None
    with gzip.open(path, 'rb') as handle:
        for line in handle:
            if line.startswith(b'#'):
                match = re.match(rb'##contig=<ID=([^,>]+)', line)
                if match:
                    contigs[match.group(1)] = len(contigs)
                if line.startswith(b'#CHROM\t'):
                    sample_header = line.decode().rstrip('\r\n')
                continue
            fields: list[bytes] = line.split(b'\t', 3)
            chrom: bytes = fields[0]
            position: int = int(fields[1])
            if require_sorted:
                if chrom not in contigs:
                    raise ValueError(f'记录 contig 不在 header：{path}/{chrom!r}')
                current: tuple[int, int] = (contigs[chrom], position)
                if current < previous:
                    raise ValueError(f'输出无序：{path}/{chrom!r}:{position}')
                previous = current
            if first is None:
                first = (chrom.decode(), position)
            count += 1
            multiset += int.from_bytes(hashlib.sha256(line).digest(), 'big')
            ordered.update(line)
    if sample_header is None:
        raise ValueError(f'缺少 VCF sample header：{path}')
    result: dict[str, Any] = {
        'records': count, 'record_multiset_sha256_sum_mod_2_256': f'{multiset % (1 << 256):064x}',
        'ordered_record_sha256': ordered.hexdigest(), 'sample_header': sample_header,
    }
    if require_sorted:
        index: Path = Path(f'{path}.tbi')
        if not index.is_file():
            raise FileNotFoundError(index)
        with pysam.VariantFile(str(path), index_filename=str(index)) as vcf:
            if first:
                chrom_text, pos = first
                fetched = list(vcf.fetch(chrom_text, pos - 1, pos))
                if not any(record.pos == pos for record in fetched):
                    raise AssertionError(f'TBI 无法读取首记录：{path}/{first}')
            else:
                tuple(vcf.index)
        result['sorted_and_tbi_readable'] = True
    return result


def work_directory(mode: str, row: dict[str, str]) -> Path:
    return AUDIT.task_work_directory(mode, row)


def sole_vcf(directory: Path, staged: bool) -> Path:
    paths: list[Path] = [path for path in directory.glob('*.vcf.gz') if path.is_symlink() == staged]
    if len(paths) != 1:
        raise ValueError(f'无法唯一定位 {"输入" if staged else "输出"} VCF：{directory}: {paths}')
    return paths[0]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modes', nargs='+', choices=MODES, default=['small_pass', 'small_all'])
    args = parser.parse_args()
    result: dict[str, Any] = {'modes': {}, 'method': '逐记录 SHA256 求和模 2^256 + 记录数核对，输出另核对有序流 SHA256；忽略工具新增的 header 命令行。'}
    query: dict[str, dict[str, Any]] = {}
    for mode in args.modes:
        execution: dict[str, Any] = AUDIT.execution_check(mode)
        trace: Path = Path(execution['trace'])
        with trace.open() as handle:
            rows: list[dict[str, str]] = [row for row in csv.DictReader(handle, delimiter='\t')
                                          if row['status'] in ('COMPLETED', 'CACHED')]
        checks: list[dict[str, Any]] = []
        for branch in ('TRUTH', 'TEST'):
            for stage in ('SPLIT', 'NORM'):
                selected: list[dict[str, str]] = [row for row in rows if f'PREPARE_VCFS_{branch}:BCFTOOLS_SORT_{stage} ' in row['name']]
                if len(selected) != 1:
                    raise ValueError(f'无法定位排序 task：{mode}/{branch}/{stage}')
                directory: Path = work_directory(mode, selected[0])
                source: Path = sole_vcf(directory, staged=True)
                target: Path = sole_vcf(directory, staged=False)
                before: dict[str, Any] = signature(source, require_sorted=False)
                after: dict[str, Any] = signature(target, require_sorted=True)
                for key in ('records', 'record_multiset_sha256_sum_mod_2_256', 'sample_header'):
                    if before[key] != after[key]:
                        raise AssertionError(f'排序改变记录内容：{mode}/{branch}/{stage}/{key}')
                checks.append({'branch': branch, 'stage': stage, 'input': str(source), 'output': str(target),
                               'before': before, 'after': after, 'records_preserved': True})
                print(f'{mode}/{branch}/{stage}: {after["records"]:,} 条守恒，有序，TBI 可读', flush=True)
        selected = [row for row in rows if 'PREPARE_VCFS_TEST:BCFTOOLS_VIEW_FILTERMISSING ' in row['name']]
        if len(selected) != 1:
            raise ValueError(f'无法定位 query GT 过滤 task：{mode}')
        target = sole_vcf(work_directory(mode, selected[0]), staged=False)
        query[mode] = {'path': str(target), **signature(target, require_sorted=True)}
        result['modes'][mode] = {'trace': str(trace), 'execution': execution,
                                 'sort_checks': checks, 'query_after_gt_filter': query[mode]}
    if all(mode in query for mode in ('small_pass', 'small_all')):
        keys: tuple[str, ...] = ('records', 'ordered_record_sha256', 'sample_header')
        result['small_pass_all_query_records_identical'] = all(query['small_pass'][key] == query['small_all'][key] for key in keys)
        if not result['small_pass_all_query_records_identical']:
            raise AssertionError('PASS/ALL query GT 过滤后的记录不一致；不能宣称输入等价')
    label: str = 'all' if args.modes == ['small_pass', 'small_all'] else '+'.join(args.modes)
    target = BASE / f'derived/preprocessing_audit.{label}.json'
    target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(f'预处理审计通过：{target}', flush=True)


if __name__ == '__main__':
    main()
