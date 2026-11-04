#!/usr/bin/env python
"""汇总实际 task 镜像、不可变镜像 ID、软件版本和本地配置校验和。"""

import argparse
import csv
from datetime import datetime
import hashlib
import importlib.util
import json
import os
from pathlib import Path
import re
import subprocess
from typing import Any

import yaml

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
OUTPUT: Path = ROOT / 'output/HG002_GIABv5q_20261022'
MODES: tuple[str, ...] = ('small_pass', 'small_all', 'sv_bench', 'sv_refine', 'sv_wittyer', 'sv_svanalyzer', 'sv_bnd')
SPEC = importlib.util.spec_from_file_location('hg002_execution_audit', Path(__file__).with_name('audit_results.py'))
AUDIT = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(AUDIT)


def digest(path: Path) -> str:
    value = hashlib.sha256()
    with path.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            value.update(block)
    return value.hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modes', nargs='+', choices=MODES, default=list(MODES))
    args = parser.parse_args()
    result: dict[str, Any] = {'generated_at': datetime.now().astimezone().isoformat(),
                              'modes': {}, 'images': {}, 'files': {}, 'runtime_network_policy': '--network none'}
    history: list[list[str]] = [line.split('\t') for line in (ROOT / '.nextflow/history').read_text().splitlines()]
    images: set[str] = set()
    for mode in args.modes:
        directory: Path = OUTPUT / mode / 'pipeline_info'
        traces: list[Path] = sorted(directory.glob('execution_trace_*.txt'))
        if not traces:
            raise FileNotFoundError(f'缺少 trace：{mode}')
        with traces[-1].open() as handle:
            rows: list[dict[str, str]] = list(csv.DictReader(handle, delimiter='\t'))
        attempt_count: int = len(rows)
        rows, recovered = AUDIT.successful_attempts(mode, rows)
        tasks: list[dict[str, Any]] = []
        for row in rows:
            directory_work: Path = AUDIT.task_work_directory(mode, row)
            launcher: Path = directory_work / '.command.run'
            text: str = launcher.read_text()
            match = re.search(r"^### container: '([^']+)'", text, re.MULTILINE)
            image: str | None = match.group(1) if match else None
            if image:
                if '--network none' not in text:
                    raise ValueError(f'未发现容器离线限制：{launcher}')
                images.add(image)
            tasks.append({'process': row['name'], 'hash': row['hash'], 'status': row['status'],
                          'image': image, 'work_directory': str(directory_work),
                          'command_sha256': digest(directory_work / '.command.sh')})
        versions_path: Path = directory / 'nf_core_variantbenchmarking_software_mqc_versions.yml'
        run_name: str = (BASE / f'logs/{mode}.run_name').read_text().strip()
        runs: list[list[str]] = [row for row in history if len(row) >= 7 and row[2] == run_name]
        if not runs:
            raise ValueError(f'运行名称不在 history 中：{mode}/{run_name}')
        run: list[str] = runs[-1]
        if run[3] != 'OK':
            raise ValueError(f'当前 run history 状态不为 OK：{mode}/{run[3]}')
        result['modes'][mode] = {'run_name': run_name, 'session_uuid': run[5],
                                 'started_at': run[0], 'duration': run[1], 'history_status': run[3],
                                 'launch_command': run[6], 'trace': str(traces[-1]), 'tasks': tasks,
                                 'trace_attempts': attempt_count, 'recovered_failed_attempts': recovered,
                                 'software_versions': yaml.safe_load(versions_path.read_text())}
    for image in sorted(images):
        inspected: list[dict[str, Any]] = json.loads(subprocess.check_output(['docker', 'image', 'inspect', image], text=True))
        item: dict[str, Any] = inspected[0]
        result['images'][image] = {key: item.get(key) for key in ('Id', 'RepoDigests', 'RepoTags', 'Created', 'Architecture', 'Os')}
    paths: list[Path] = [ROOT / name for name in ('main.nf', 'nextflow.config', 'nextflow_schema.json', 'conf/local.config', 'conf/modules.config')]
    paths.append(ROOT / '.nextflow/history')
    for mode, item in result['modes'].items():
        paths.extend((Path(item['trace']), Path(item['trace']).parent / 'nf_core_variantbenchmarking_software_mqc_versions.yml',
                      BASE / f'logs/{mode}.run_name', BASE / f'logs/{mode}.nextflow.log'))
    paths.extend(path for path in (ROOT / 'scripts/hg002_benchmarking').iterdir() if path.suffix in ('.sh', '.py'))
    private: Path = (ROOT / Path(os.environ.get('HG002_PARAMS_DIR', ROOT / '.local/hg002'))).resolve()
    paths.extend(private / f'{mode}.params.yaml' for mode in args.modes)
    paths.extend(Path(yaml.safe_load((private / f'{mode}.params.yaml').read_text())['input']) for mode in args.modes)
    paths.extend((BASE / 'hg002.config', BASE / 'derived/manifest.json',
                  BASE / 'derived/reference_compatibility.json', ROOT / 'resources/giab_stratifications/extract_v3.6.manifest.json'))
    modified: list[str] = subprocess.check_output(['git', 'diff', '--name-only', 'HEAD'], text=True).splitlines()
    paths.extend(ROOT / name for name in modified if (ROOT / name).is_file())
    paths.extend((ROOT / 'tests/local').glob('*.py'))
    paths.extend(BASE.glob('*.md'))
    paths.extend(BASE / f'derived/{name}' for name in (
        'results_audit.all.json', 'results_audit.small_region_stratified.json', 'results_audit.reordering_fixture.json',
        'small_filter_audit.json', 'coverage_summary.json', 'report_checks.json', 'preprocessing_audit.all.json',
    ) if (BASE / f'derived/{name}').is_file())
    audit_path: Path = BASE / 'derived/results_audit.all.json'
    if audit_path.is_file():
        audit: dict[str, Any] = json.loads(audit_path.read_text())
        paths.extend(Path(row['source']) for row in audit['results'])
        for mode in args.modes:
            kind: str = 'small' if mode in ('small_pass', 'small_all') else 'structural'
            paths.extend((OUTPUT / mode / kind / 'summary/tables').rglob('*.summary.csv'))
    for path in paths:
        # Relative inputs follow the launcher's checkout-root convention.
        resolved: Path = (ROOT / path).resolve()
        key: str = str(resolved.relative_to(ROOT)) if resolved.is_relative_to(ROOT) else str(resolved)
        result['files'][key] = digest(resolved)
    patch: bytes = subprocess.check_output(['git', 'diff', '--binary', 'HEAD'])
    (BASE / 'derived/local.changes.patch').write_bytes(patch)
    result['git'] = {'branch': subprocess.check_output(['git', 'branch', '--show-current'], text=True).strip(),
                     'head': subprocess.check_output(['git', 'rev-parse', 'HEAD'], text=True).strip(),
                     'tracked_diff_sha256': hashlib.sha256(patch).hexdigest(),
                     'note': '工作树未提交；另存脚本、参数与资源校验和。Docker load 的镜像可能没有 RepoDigests，以完整 Id 记录本地不可变内容。'}
    result['actual_package_metadata'] = {}
    for name in ('happy', 'svanalyzer'):
        path: Path = BASE / f'logs/{name}_package_metadata.json'
        item = json.loads(path.read_text())
        result['actual_package_metadata'][name] = {key: item.get(key) for key in ('name', 'version', 'build', 'sha256', 'channel')}
    result['version_notes'] = [
        'hap.py --version 在该镜像只打印 Hap.py；0.3.15 来自镜像内实际 conda 安装记录，不只依赖模块硬编码。',
        'SVanalyzer 不提供 --version 子命令；0.36 来自镜像内实际 conda 安装记录。',
        '组合镜像中实际 rtg version 为 3.12.1；独立 RTG task 的版本见对应 workflow 软件清单。',
    ]
    target: Path = BASE / 'derived/software_and_run_manifest.json'
    target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(f'已记录 {len(args.modes)} 个分析、{len(images)} 个镜像：{target}', flush=True)


if __name__ == '__main__':
    main()
