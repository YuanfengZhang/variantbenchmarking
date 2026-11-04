#!/usr/bin/env python
"""独立核对工具原始结果、流程汇总、评分分母和真实执行接线。"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
from typing import Any

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
OUTPUT: Path = ROOT / 'output/HG002_GIABv5q_20261022'
COUNTS: tuple[str, ...] = ('TP_base', 'TP_comp', 'FP', 'FN')
METRICS: tuple[str, ...] = ('Precision', 'Recall', 'F1')
SMALL_MODES: frozenset[str] = frozenset({
    'small_pass', 'small_all', 'small_region_small', 'small_region_small_nested',
    'small_region_small_stratified', 'small_region_small_reordering_fixture',
})


def read_csv(path: Path, delimiter: str = ',') -> list[dict[str, str]]:
    with path.open() as handle:
        return list(csv.DictReader(handle, delimiter=delimiter))


def close(left: Any, right: Any, tolerance: float = 1e-9) -> bool:
    return math.isclose(float(left), float(right), rel_tol=0, abs_tol=tolerance)


def check_row(raw: dict[str, Any], merged: dict[str, str], tolerance: float) -> dict[str, Any]:
    for key in COUNTS:
        if int(raw[key]) != int(merged[key]):
            raise AssertionError(f'{key} 原始/汇总不符：{raw[key]} != {merged[key]}')
    for key in METRICS:
        if not close(raw[key], merged[key], 1e-9):
            raise AssertionError(f'{key} 原始/汇总不符：{raw[key]} != {merged[key]}')
    truth_total: int = int(raw['TP_base']) + int(raw['FN'])
    query_total: int = int(raw['TP_comp']) + int(raw['FP'])
    precision: float = int(raw['TP_comp']) / query_total if query_total else 0.0
    recall: float = int(raw['TP_base']) / truth_total if truth_total else 0.0
    f1: float = 2 * precision * recall / (precision + recall) if precision + recall else 0.0
    for key, expected in zip(METRICS, (precision, recall, f1)):
        if not close(raw[key], expected, tolerance):
            raise AssertionError(f'{key} 与计数不符：{raw[key]} != {expected}')
    return {**raw, 'truth_scored': truth_total, 'query_scored': query_total,
            'raw_equals_merged': True, 'count_identities_valid': True}


def summary_row(directory: Path, tool: str, **selection: str) -> dict[str, str]:
    rows: list[dict[str, str]] = read_csv(directory / f'summary/tables/{tool}/{tool}.summary.csv')
    matches: list[dict[str, str]] = [row for row in rows if all(row[key] == value for key, value in selection.items())]
    if len(matches) != 1:
        raise ValueError(f'汇总行不唯一：{directory}, {tool}, {selection}, {len(matches)}')
    return matches[0]


def stratification_check(directory: Path) -> dict[str, Any]:
    manifest: dict[str, Any] = json.loads((ROOT / 'resources/giab_stratifications/extract_v3.6.manifest.json').read_text())
    expected: set[str] = set(manifest['strata'])
    path: Path = directory / 'HG002/benchmarks/happy/HG002.GIABv5q.deepvariant.extended.csv'
    actual: set[str] = {row['Subset'] for row in read_csv(path)}
    missing: list[str] = sorted(expected - actual)
    if missing:
        raise AssertionError(f'extended.csv 缺少分层：{missing}')
    return {'expected_strata': len(expected), 'observed_expected_strata': len(expected & actual),
            'extra_subsets': sorted(actual - expected), 'missing': missing}


def rtg_complex_regions(diagnostics: str) -> list[str]:
    return sorted(set(re.findall(
        r'Evaluation too complex \([^)]*\) at reference region ([^\s.]+)\.', diagnostics)))


def happy_heap_check(command: str, launcher: str, mode: str) -> dict[str, int]:
    heap = re.search(r'^[ \t]*export RTG_MEM=(\d+)M[ \t]*$', command, re.MULTILINE)
    memory = re.search(r'--memory (\d+)m\b', launcher)
    if heap is None or memory is None or not 0 < int(heap.group(1)) <= int(memory.group(1)) * 0.75:
        raise AssertionError(f'hap.py RTG heap 未受 task 内存约束：{mode}')
    return {'happy_rtg_heap_mib': int(heap.group(1)),
            'happy_container_memory_mib': int(memory.group(1))}


def task_work_directory(mode: str, row: dict[str, str]) -> Path:
    bucket, prefix = row['hash'].split('/')
    work: Path = ROOT / 'work/hg002_benchmarking'
    candidates: list[Path] = list((work / mode / bucket).glob(prefix + '*'))
    if not candidates and row['status'] == 'CACHED':
        candidates = list(work.glob(f'*/{bucket}/{prefix}*'))
    if len(candidates) != 1:
        raise ValueError(f'无法唯一定位 task work：{mode}/{row["hash"]}')
    return candidates[0]


def task_signature(directory: Path) -> tuple[str, tuple[tuple[str, str], ...]]:
    command_sha256: str = hashlib.sha256((directory / '.command.sh').read_bytes()).hexdigest()
    inputs: tuple[tuple[str, str], ...] = tuple(sorted(
        (path.name, str(path.resolve(strict=True))) for path in directory.iterdir() if path.is_symlink()))
    return command_sha256, inputs


def successful_attempts(mode: str, rows: list[dict[str, str]]) -> tuple[list[dict[str, str]], list[dict[str, Any]]]:
    successful: list[dict[str, str]] = [row for row in rows if row['status'] in ('COMPLETED', 'CACHED')]
    recovered: list[dict[str, Any]] = []
    for failed in rows:
        if failed['status'] in ('COMPLETED', 'CACHED'):
            continue
        if failed['status'] != 'FAILED':
            raise AssertionError(f'未恢复的 task：{mode}/{failed["hash"]}/{failed["status"]}')
        log: str = (BASE / f'logs/{mode}.nextflow.log').read_text()
        retry: str = (f'[{failed["hash"]}] NOTE: Process `{failed["name"]}` terminated with an error exit status '
                      f'({failed["exit"]}) -- Execution is retried (')
        if retry not in log:
            raise AssertionError(f'失败 task 缺少明确 retry 证据：{mode}/{failed["hash"]}')
        directory: Path = task_work_directory(mode, failed)
        signature = task_signature(directory)
        matches: list[dict[str, str]] = [row for row in successful
            if row['name'] == failed['name'] and int(row['task_id']) > int(failed['task_id'])
            and task_signature(task_work_directory(mode, row)) == signature]
        if len(matches) != 1:
            raise AssertionError(f'失败 task 无唯一同命令同输入的成功重试：{mode}/{failed["hash"]}')
        final: dict[str, str] = matches[0]
        final_directory: Path = task_work_directory(mode, final)
        if (final_directory / '.exitcode').read_text().strip() != '0':
            raise AssertionError(f'重试 work 的实际退出码非零：{final_directory}')
        recovered.append({'process': failed['name'], 'failed_task_id': failed['task_id'],
                          'failed_hash': failed['hash'], 'failed_exit': failed['exit'],
                          'failed_work_directory': str(directory), 'successful_task_id': final['task_id'],
                          'successful_hash': final['hash'], 'successful_work_directory': str(final_directory),
                          'command_sha256': signature[0], 'staged_inputs': dict(signature[1]),
                          'recovery_verified': True})
    return successful, recovered


def execution_check(mode: str) -> dict[str, Any]:
    traces: list[Path] = sorted((OUTPUT / mode / 'pipeline_info').glob('execution_trace_*.txt'))
    if not traces:
        raise FileNotFoundError(f'缺少 trace：{mode}')
    rows: list[dict[str, str]] = read_csv(traces[-1], delimiter='\t')
    attempt_count: int = len(rows)
    run_name: str = (BASE / f'logs/{mode}.run_name').read_text().strip()
    runs: list[list[str]] = [line.split('\t') for line in (ROOT / '.nextflow/history').read_text().splitlines()
                             if len(line.split('\t')) >= 7 and line.split('\t')[2] == run_name]
    if not rows or not runs or runs[-1][3] != 'OK':
        raise AssertionError(f'当前 run 尚未明确成功：{mode}/{run_name}')
    rows, recovered = successful_attempts(mode, rows)
    result: dict[str, Any] = {'run_name': run_name, 'session_uuid': runs[-1][5], 'history_status': runs[-1][3],
                              'trace': str(traces[-1]), 'tasks': len(rows), 'trace_attempts': attempt_count,
                              'failed': [], 'recovered_failed_attempts': recovered}
    if mode in SMALL_MODES:
        selected: list[dict[str, str]] = [row for row in rows if 'PREPARE_VCFS_TRUTH:BCFTOOLS_VIEW_FILTERMISSING ' in row['name']]
        if len(selected) != 1:
            raise AssertionError(f'无法定位 small truth FILTER task：{mode}')
        bucket, prefix = selected[0]['hash'].split('/')
        directories: list[Path] = list((ROOT / 'work/hg002_benchmarking' / mode / bucket).glob(prefix + '*'))
        if len(directories) != 1:
            raise AssertionError(f'无法定位 FILTER task work：{mode}/{selected[0]["hash"]}')
        command: str = (directories[0] / '.command.sh').read_text()
        if 'GT="alt" && (FILTER="PASS" || FILTER=".")' not in command:
            raise AssertionError(f'small truth FILTER 选择器未命中：{mode}')
        result['truth_alt_gt_pass_or_unfiltered_confirmed'] = True
        happy: list[dict[str, str]] = [row for row in rows if ':HAPPY_HAPPY ' in row['name']]
        if len(happy) != 1:
            raise AssertionError(f'无法定位 hap.py task：{mode}')
        bucket, prefix = happy[0]['hash'].split('/')
        directories = list((ROOT / 'work/hg002_benchmarking' / mode / bucket).glob(prefix + '*'))
        if len(directories) != 1:
            raise AssertionError(f'无法定位 hap.py work：{mode}')
        command = (directories[0] / '.command.sh').read_text()
        launcher: str = (directories[0] / '.command.run').read_text()
        result.update(happy_heap_check(command, launcher, mode))
        diagnostics: str = '\n'.join((directories[0] / name).read_text(errors='replace')
                                      for name in ('.command.out', '.command.err'))
        complex_regions: list[str] = rtg_complex_regions(diagnostics)
        result['happy_rtg_complex_regions_not_fully_evaluated'] = complex_regions
        result['happy_rtg_complex_region_count'] = len(complex_regions)
        names: list[str] = [row['name'] for row in rows]
        for branch in ('TRUTH', 'TEST'):
            for stage in ('SPLIT', 'NORM'):
                count: int = sum(f'PREPARE_VCFS_{branch}:BCFTOOLS_SORT_{stage} ' in name for name in names)
                if count != 1:
                    raise AssertionError(f'缺少规范化后独立排序 task：{mode}/{branch}/{stage}')
        result['normalization_sort_tasks_confirmed'] = 4
        rtg: list[dict[str, str]] = [row for row in rows if ':RTGTOOLS_VCFEVAL ' in row['name']]
        if len(rtg) != 1:
            raise AssertionError(f'无法定位独立 RTG vcfeval task：{mode}')
        rtg_directory: Path = task_work_directory(mode, rtg[0])
        diagnostics = '\n'.join((rtg_directory / name).read_text(errors='replace')
                                for name in ('.command.out', '.command.err'))
        regions: list[str] = rtg_complex_regions(diagnostics)
        result['rtg_complex_regions_not_evaluated'] = regions
        result['rtg_complex_region_count'] = len(regions)
    if mode == 'sv_bnd':
        names: list[str] = [row['name'] for row in rows]
        for branch in ('TRUTH', 'TEST'):
            count: int = sum(f'PREPARE_VCFS_{branch}:RTGTOOLS_SVDECOMPOSE ' in name for name in names)
            if count != 1:
                raise AssertionError(f'{branch} svdecompose 次数不为 1：{count}')
            result[f'{branch.lower()}_svdecompose_tasks'] = count
        formats: int = sum(':RTGTOOLS_FORMAT ' in name for name in names)
        if formats:
            raise AssertionError('BND-only 不应构建 SDF')
        result['sdf_format_tasks'] = formats
    return result


def audit_sv() -> list[dict[str, Any]]:
    results: list[dict[str, Any]] = []
    for mode, tool, suffix in (
        ('sv_bench', 'truvari', 'summary.json'),
        ('sv_refine', 'truvari', 'summary.json'),
        ('sv_refine', 'truvari_refine', 'refine.variant_summary.json'),
    ):
        directory: Path = OUTPUT / mode / 'structural'
        source: Path = directory / f'HG002/benchmarks/truvari/HG002.GIABv5q.manta.{suffix}'
        data: dict[str, Any] = json.loads(source.read_text())
        raw: dict[str, Any] = {key: data[field] for key, field in zip(COUNTS, ('TP-base', 'TP-comp', 'FP', 'FN'))}
        raw.update({key: data[field] for key, field in zip(METRICS, ('precision', 'recall', 'f1'))})
        audited: dict[str, Any] = check_row(raw, summary_row(directory, tool), 1e-9)
        if audited['truth_scored'] != data['base cnt'] or audited['query_scored'] != data['comp cnt']:
            raise AssertionError(f'Truvari 分母不符：{mode}/{tool}')
        if 'gt_concordance' in data:
            audited['gt_concordance'] = data['gt_concordance']
        results.append({'mode': mode, 'tool': tool, 'unit': 'variant', 'source': str(source), **audited})
    directory = OUTPUT / 'sv_wittyer/structural'
    source = directory / 'HG002/benchmarks/wittyer/HG002.GIABv5q.manta.json'
    data = json.loads(source.read_text())
    for sample in data['PerSampleStats']:
        for stats in sample['OverallStats']:
            raw = {key: stats[field] for key, field in zip(COUNTS, ('TruthTpCount', 'QueryTpCount', 'QueryFpCount', 'TruthFnCount'))}
            raw.update({key: stats[field] for key, field in zip(METRICS, ('Precision', 'Recall', 'Fscore'))})
            results.append({'mode': 'sv_wittyer', 'tool': 'wittyer', 'unit': stats['StatsType'],
                            'source': str(source), **check_row(raw, summary_row(directory, 'wittyer', StatsType=stats['StatsType']), 1e-9)})
    directory = OUTPUT / 'sv_svanalyzer/structural'
    source = directory / 'HG002/benchmarks/svanalyzer/HG002.GIABv5q.manta.report'
    text: str = source.read_text()
    raw = {}
    for key, tag in zip(COUNTS, ('DTP', 'PTP', 'FP', 'FN')):
        match = re.search(r'\(' + tag + r'\): (\d+)', text)
        if match is None:
            raise ValueError(f'SVanalyzer 缺少 {tag}')
        raw[key] = int(match.group(1))
    for key in ('Precision', 'Recall'):
        raw[key] = float(re.search(key + r' .*: ([\d.]+)%', text).group(1)) / 100
    raw['F1'] = float(re.search(r'F1 .*: ([\d.eE+-]+)', text).group(1))
    results.append({'mode': 'sv_svanalyzer', 'tool': 'svanalyzer', 'unit': 'variant', 'source': str(source),
                    **check_row(raw, summary_row(directory, 'svbenchmark'), 5.1e-5)})
    results.extend(audit_rtg('sv_bnd', 'structural', 'manta', 'breakend'))
    return results


def audit_rtg(mode: str, kind: str, caller: str, unit: str) -> list[dict[str, Any]]:
    directory: Path = OUTPUT / mode / kind
    source: Path = directory / f'HG002/benchmarks/rtgtools/HG002.GIABv5q.{caller}.summary.txt'
    lines: list[str] = source.read_text().splitlines()
    fields: list[str] = lines[0].split()
    selected: list[dict[str, str]] = [dict(zip(fields, line.split())) for line in lines[2:] if line.strip().split()[0] == 'None']
    if len(selected) != 1:
        raise AssertionError(f'RTG 缺少唯一 Threshold=None 行：{source}')
    row: dict[str, str] = selected[0]
    raw: dict[str, Any] = {key: int(row[field]) for key, field in zip(COUNTS, ('True-pos-baseline', 'True-pos-call', 'False-pos', 'False-neg'))}
    raw.update({key: float(row[field]) for key, field in zip(METRICS, ('Precision', 'Sensitivity', 'F-measure'))})
    return [{'mode': mode, 'tool': 'rtgtools', 'unit': unit, 'Threshold': 'None', 'source': str(source),
             **check_row(raw, summary_row(directory, 'rtgtools', Threshold='None'), 5.1e-5)}]


def audit_small(mode: str) -> list[dict[str, Any]]:
    directory: Path = OUTPUT / mode / 'small'
    source: Path = directory / 'HG002/benchmarks/happy/HG002.GIABv5q.deepvariant.summary.csv'
    extended: list[dict[str, str]] = read_csv(source.with_name(source.name.replace('.summary.csv', '.extended.csv')))
    results: list[dict[str, Any]] = []
    for row in read_csv(source):
        raw: dict[str, Any] = {key: int(row[field]) for key, field in zip(COUNTS, ('TRUTH.TP', 'QUERY.TP', 'QUERY.FP', 'TRUTH.FN')) if field in row}
        if 'TP_comp' not in raw:
            raw['TP_comp'] = int(row['QUERY.TOTAL']) - int(row['QUERY.FP']) - int(row['QUERY.UNK'])
        raw.update({key: float(row[field]) for key, field in zip(METRICS, ('METRIC.Precision', 'METRIC.Recall', 'METRIC.F1_Score'))})
        merged: dict[str, str] = summary_row(directory, 'happy', Type=row['Type'], Filter=row['Filter'])
        audited: dict[str, Any] = check_row(raw, merged, 1.1e-6)
        for field in ('TRUTH_TOTAL', 'QUERY_TOTAL'):
            original: str = field.replace('_', '.')
            if int(merged[field]) != int(row[original]):
                raise AssertionError(f'hap.py {field} 不符')
        if audited['truth_scored'] != int(row['TRUTH.TOTAL']):
            raise AssertionError('hap.py truth TP+FN != TRUTH.TOTAL')
        if audited['query_scored'] + int(row['QUERY.UNK']) != int(row['QUERY.TOTAL']):
            raise AssertionError('hap.py query TP+FP+UNK != QUERY.TOTAL')
        selected: list[dict[str, str]] = [entry for entry in extended if all(entry[key] == value for key, value in {
            'Type': row['Type'], 'Filter': row['Filter'], 'Subtype': '*', 'Subset': '*', 'Genotype': '*', 'QQ': '*',
        }.items())]
        if len(selected) != 1 or int(selected[0]['QUERY.TP']) != raw['TP_comp']:
            raise AssertionError(f'hap.py compact/extended query TP 不符：{row["Type"]}/{row["Filter"]}')
        results.append({'mode': mode, 'tool': 'happy', 'unit': row['Type'], 'Filter': row['Filter'],
                        'source': str(source), 'UNK': int(row['QUERY.UNK']), 'QUERY_TOTAL': int(row['QUERY.TOTAL']), **audited})
    results.extend(audit_rtg(mode, 'small', 'deepvariant', 'small_variant'))
    return results


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--scope', choices=('sv', 'small_region_stratified', 'reordering_fixture', 'all'), default='all')
    args = parser.parse_args()
    result: dict[str, Any] = {'scope': args.scope, 'results': [], 'execution': {}, 'stratifications': {}}
    if args.scope in ('small_region_stratified', 'reordering_fixture'):
        mode: str = 'small_region_small_stratified' if args.scope == 'small_region_stratified' else 'small_region_small_reordering_fixture'
        result['results'] = audit_small(mode)
        if args.scope == 'small_region_stratified':
            result['stratifications'][mode] = stratification_check(OUTPUT / mode / 'small')
        else:
            for row in result['results']:
                if row['tool'] == 'happy' and any(row[key] != expected for key, expected in {
                    'TP_base': 2 if row['unit'] == 'SNP' else 1, 'TP_comp': 2 if row['unit'] == 'SNP' else 1, 'FN': 0, 'FP': 0,
                }.items()):
                    raise AssertionError(f'坐标回退 fixture 结果异常：{row}')
        result['execution'][mode] = execution_check(mode)
    else:
        result['results'] = audit_sv()
        modes: list[str] = ['sv_bench', 'sv_refine', 'sv_wittyer', 'sv_svanalyzer', 'sv_bnd']
        if args.scope == 'all':
            for mode in ('small_pass', 'small_all'):
                result['results'].extend(audit_small(mode))
                result['stratifications'][mode] = stratification_check(OUTPUT / mode / 'small')
                modes.append(mode)
            left: list[dict[str, Any]] = [{key: row[key] for key in (*COUNTS, *METRICS, 'tool', 'unit', 'Filter') if key in row}
                                          for row in result['results'] if row['mode'] == 'small_pass']
            right: list[dict[str, Any]] = [{key: row[key] for key in (*COUNTS, *METRICS, 'tool', 'unit', 'Filter') if key in row}
                                           for row in result['results'] if row['mode'] == 'small_all']
            result['small_pass_all_metrics_identical'] = left == right
        for mode in modes:
            result['execution'][mode] = execution_check(mode)
    target: Path = BASE / f'derived/results_audit.{args.scope}.json'
    target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(f'对账通过：{target}；结果行={len(result["results"])}', flush=True)


if __name__ == '__main__':
    main()
