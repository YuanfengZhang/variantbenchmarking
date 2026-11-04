#!/usr/bin/env python3
"""发现、隔离并行执行并审计当前 checkout 的 nf-test 测试。"""

from __future__ import annotations

import argparse
from collections import Counter
import csv
from dataclasses import asdict, dataclass, field
from datetime import datetime, timezone
import fcntl
import hashlib
import json
import os
from pathlib import Path
import re
import shlex
import shutil
import signal
import subprocess
import sys
import time
from typing import Any
from uuid import uuid4

ROOT: Path = Path(__file__).resolve().parents[1]
GIB: int = 1024**3
SOURCE_PATHS: tuple[str, ...] = (
    'main.nf',
    'nextflow.config',
    'nextflow_schema.json',
    'nf-test.config',
    'bin',
    'scripts',
    'conf',
    'modules',
    'subworkflows',
    'workflows',
    'tests',
    'lib',
    'assets',
    '.github',
)


class RunnerError(Exception):
    """配置、依赖或不能信任的预检报告。"""


class RunInterrupted(Exception):
    def __init__(self, signum: int) -> None:
        self.signum = signum
        super().__init__(f'interrupted by signal {signum}')


@dataclass(frozen=True)
class Case:
    id: str
    filename: str
    suite: str
    name: str

    @property
    def description(self) -> str:
        return f'{self.suite}: {self.name}'


@dataclass
class Job:
    name: str
    directory: Path
    command: list[str]
    environment: dict[str, str]
    expected: list[Case] = field(default_factory=list)
    process: subprocess.Popen | None = None
    returncode: int | None = None
    start: float | None = None
    end: float | None = None

    def report(self) -> dict[str, Any]:
        return dict(
            name=self.name,
            directory=str(self.directory),
            command=self.command,
            returncode=self.returncode,
            start=self.start,
            end=self.end,
            elapsed_seconds=None
            if self.end is None
            else self.end - (self.start or self.end),
            test_ids=[case.id for case in self.expected],
        )


class Processes:
    """所有调用由同一生命周期管理；中断只作用于自有 process group。"""

    def __init__(self) -> None:
        self.jobs: list[Job] = []
        self.signum: int | None = None
        self.handlers: dict[int, Any] = {}

    def __enter__(self) -> Processes:
        for signum in (signal.SIGINT, signal.SIGTERM):
            self.handlers[signum] = signal.signal(signum, self.on_signal)
        return self

    def on_signal(self, signum: int, _frame: Any) -> None:
        self.signum = signum

    def check_signal(self) -> None:
        if self.signum is not None:
            raise RunInterrupted(self.signum)

    def start(self, job: Job) -> None:
        self.check_signal()
        with (job.directory / 'stdout.log').open('w') as output:
            job.start = time.time()
            job.process = subprocess.Popen(
                job.command,
                cwd=ROOT,
                env=job.environment,
                stdout=output,
                stderr=subprocess.STDOUT,
                start_new_session=True,
            )
        self.jobs.append(job)

    def wait(self, jobs: list[Job]) -> None:
        pending: list[Job] = list(jobs)
        while pending:
            self.check_signal()
            for job in list(pending):
                assert job.process is not None
                code: int | None = job.process.poll()
                if code is not None:
                    job.returncode, job.end = code, time.time()
                    pending.remove(job)
                    # 组长已被回收，立即收尾同组遗留后代，不保留陈旧 PGID。
                    self.signal_group(job, signal.SIGTERM)
                    self.signal_group(job, signal.SIGKILL)
                    print(
                        f'[{job.name}] exit={code}; {job.end - (job.start or job.end):.1f}s',
                        flush=True,
                    )
            if pending:
                time.sleep(0.1)

    @staticmethod
    def signal_group(job: Job, signum: int) -> None:
        assert job.process is not None
        try:
            os.killpg(job.process.pid, signum)
        except ProcessLookupError:
            pass

    def __exit__(self, _type: Any, _value: Any, _traceback: Any) -> None:
        pending: list[Job] = [job for job in self.jobs if job.returncode is None]
        for job in pending:
            self.signal_group(job, signal.SIGTERM)
        deadline: float = time.monotonic() + 10
        for job in pending:
            assert job.process is not None
            try:
                job.process.wait(timeout=max(0.01, deadline - time.monotonic()))
            except subprocess.TimeoutExpired:
                pass
        for job in pending:
            assert job.process is not None
            self.signal_group(job, signal.SIGKILL)
            job.returncode = job.process.wait()
            job.end = time.time()
        for signum, handler in self.handlers.items():
            signal.signal(signum, handler)


def write_json(path: Path, value: Any) -> None:
    temporary: Path = path.with_suffix('.json.tmp')
    temporary.write_text(json.dumps(value, ensure_ascii=False, indent=2) + '\n')
    temporary.replace(path)


def git(*args: str) -> bytes:
    result = subprocess.run(
        ['git', '-C', str(ROOT), *args], capture_output=True, check=False
    )
    if result.returncode:
        raise RunnerError(f'git checkout required: {result.stderr.decode().strip()}')
    return result.stdout


def source_fingerprint() -> dict[str, str]:
    names: list[bytes] = git(
        'ls-files',
        '-z',
        '--cached',
        '--others',
        '--exclude-standard',
        '--',
        *SOURCE_PATHS,
    ).split(b'\0')
    result: dict[str, str] = {}
    for item in sorted(set(names)):
        if item:
            name: str = os.fsdecode(item)
            path: Path = ROOT / name
            if path.is_file():
                with path.open('rb') as stream:
                    result[name] = hashlib.file_digest(stream, 'sha256').hexdigest()
            else:
                result[name] = 'missing'
    return result


def available_resources() -> tuple[int, int]:
    """Linux affinity/cgroup 可见资源；不把整台宿主机当作容器可用量。"""
    cpus: int = len(os.sched_getaffinity(0))
    memory: int = 0
    for line in Path('/proc/meminfo').read_text().splitlines():
        if line.startswith('MemAvailable:'):
            memory = int(line.split()[1]) * 1024
    # cgroup v2 可见根与当前进程子路径；选最严格的祖先限制。
    cgroup: Path = Path('/sys/fs/cgroup')
    roots: set[Path] = {cgroup}
    for line in Path('/proc/self/cgroup').read_text().splitlines():
        if line.startswith('0::'):
            current: Path = cgroup / line[3:].lstrip('/')
            if current.is_relative_to(cgroup):
                roots.update(
                    [current, *[p for p in current.parents if p.is_relative_to(cgroup)]]
                )
    for directory in roots:
        try:
            quota, period = (directory / 'cpu.max').read_text().split()
            if quota != 'max':
                cpus = min(cpus, max(1, int(quota) // int(period)))
        except (OSError, ValueError):
            pass
        try:
            maximum: str = (directory / 'memory.max').read_text().strip()
            if maximum != 'max':
                remaining: int = int(maximum) - int(
                    (directory / 'memory.current').read_text()
                )
                memory = min(memory, max(0, remaining))
        except (OSError, ValueError):
            pass
    if memory < GIB:
        raise RunnerError('cannot determine at least 1 GiB available memory')
    return cpus, memory // GIB


def resource_budget(args: argparse.Namespace, workers: int) -> dict[str, int]:
    visible_cpus, visible_memory = available_resources()
    cpus: int = args.cpus if args.cpus is not None else max(1, visible_cpus * 3 // 4)
    memory: int = (
        args.memory_gb
        if args.memory_gb is not None
        else max(1, visible_memory * 3 // 4)
    )
    if cpus > visible_cpus or memory > visible_memory:
        raise RunnerError(
            f'budget exceeds visible resources: {visible_cpus} CPUs / {visible_memory} GiB'
        )
    if cpus < workers or memory < workers:
        raise RunnerError(
            'budget must provide at least 1 CPU and 1 GiB per active worker; reduce --jobs'
        )
    return dict(
        total_cpus=cpus,
        total_memory_gb=memory,
        worker_cpus=cpus // workers,
        worker_memory_gb=memory // workers,
    )


def executable(value: str, label: str) -> str:
    resolved: str | None = shutil.which(value)
    if resolved is None:
        raise RunnerError(
            f'{label} executable not found: {value}; install it or correct PATH'
        )
    return str(Path(resolved).absolute())


def make_job(
    name: str, output: Path, command: list[str], budget: dict[str, int] | None = None
) -> Job:
    directory: Path = output / name
    directory.mkdir()
    temporary: Path = directory / 'tmp'
    temporary.mkdir()
    environment: dict[str, str] = dict(os.environ)
    environment.update(
        NFT_WORKDIR=str(directory / 'work'),
        TMPDIR=str(temporary),
        TMP=str(temporary),
        TEMP=str(temporary),
        NXF_ANSI_LOG='false',
    )
    environment['JAVA_TOOL_OPTIONS'] = (
        environment.get('JAVA_TOOL_OPTIONS', '')
        + ' '
        + json.dumps(f'-Djava.io.tmpdir={temporary}', ensure_ascii=False)
    ).strip()
    # 不允许继承上一次分片的调度预算。
    environment.pop('NFT_PARALLEL_CPUS', None)
    environment.pop('NFT_PARALLEL_MEMORY', None)
    if budget:
        environment.update(
            NFT_PARALLEL_CPUS=str(budget['worker_cpus']),
            NFT_PARALLEL_MEMORY=f'{budget["worker_memory_gb"]} GB',
        )
    arguments: list[str] = [
        *command,
        f'--log={directory / "nf-test.log"}',
        f'--csv={directory / "tests.csv"}',
        f'--tap={directory / "test.tap"}',
    ]
    return Job(name, directory, arguments, environment)


def read_cases(job: Job) -> tuple[list[Case], list[str]]:
    log: str = (job.directory / 'nf-test.log').read_text()
    identifiers: list[str] = re.findall(r"\bRun test '([0-9a-f]{8,32}): ", log)
    report: Path = job.directory / 'tests.csv'
    if not report.exists() and re.search(r'\bFound 0 tests to execute\.', log):
        return [], []
    with report.open(newline='') as stream:
        reader = csv.DictReader(stream)
        required: set[str] = {'filename', 'testsuite', 'test', 'result'}
        if reader.fieldnames is None or not required.issubset(reader.fieldnames):
            raise RunnerError(f'{job.name}: unsupported CSV report columns')
        rows: list[dict] = list(reader)
    if len(identifiers) != len(rows):
        raise RunnerError(
            f'{job.name}: CSV/log test counts differ ({len(rows)}/{len(identifiers)})'
        )
    cases: list[Case] = []
    statuses: list[str] = []
    for identifier, row in zip(identifiers, rows):
        filename: Path = Path(row['filename'])
        if not filename.is_absolute():
            filename = ROOT / filename
        filename = filename.resolve()
        if not filename.is_relative_to(ROOT) or not filename.is_file():
            raise RunnerError(
                f'{job.name}: test file must exist within checkout: {filename}'
            )
        suite, name, status = row['testsuite'], row['test'], row['result']
        if (
            not suite
            or not name
            or not status
            or any(c in suite + name for c in '\r\n')
        ):
            raise RunnerError(f'{job.name}: invalid CSV test identity/status')
        cases.append(Case(identifier, str(filename.relative_to(ROOT)), suite, name))
        statuses.append(status)
    if len({case.id for case in cases}) != len(cases) or len(set(cases)) != len(cases):
        raise RunnerError(f'{job.name}: duplicate test IDs/identities')
    descriptions: list[str] = [case.description for case in cases]
    if len(set(descriptions)) != len(cases):
        raise RunnerError(f'{job.name}: ambiguous suite/test descriptions in TAP')
    return cases, statuses


def read_tap(path: Path) -> list[tuple[str, bool]]:
    """只接受 nf-test 的顶层 TAP；保留但不解释 YAML 诊断。"""
    planned: int | None = None
    records: list[tuple[str, bool]] = []
    yaml: bool = False
    for line in path.read_text().splitlines():
        if line.startswith('Bail out!'):
            raise RunnerError(f'{path}: TAP bailout')
        if line.strip() == '---' and line.startswith(' '):
            if yaml:
                raise RunnerError(f'{path}: nested TAP diagnostics')
            yaml = True
            continue
        if yaml:
            if line.strip() == '...':
                yaml = False
            elif line and not line.startswith(' '):
                raise RunnerError(f'{path}: malformed TAP diagnostics')
            continue
        if not line.strip() or line.startswith('#') or line == 'TAP version 13':
            continue
        plan = re.fullmatch(r'1\.\.(\d+)', line)
        if plan:
            if planned is not None:
                raise RunnerError(f'{path}: duplicate TAP plan')
            planned = int(plan[1])
            continue
        match = re.fullmatch(r'(ok|not ok) (\d+) (.+)', line)
        if match is None or int(match[2]) != len(records) + 1:
            raise RunnerError(f'{path}: malformed TAP result: {line[:160]}')
        description: str = match[3]
        directive = re.search(r'\s+#\s*(SKIP|TODO)\b', description, re.IGNORECASE)
        passed: bool = match[1] == 'ok' and directive is None
        if directive:
            description = description[: directive.start()]
        records.append((description, passed))
    if yaml or planned is None or planned != len(records):
        raise RunnerError(
            f'{path}: TAP plan/result count mismatch or incomplete diagnostics'
        )
    return records


def validate_report(
    job: Job, expected: list[Case] | None = None
) -> tuple[list[Case], list[bool]]:
    cases, statuses = read_cases(job)
    tap: list[tuple[str, bool]] = read_tap(job.directory / 'test.tap') if cases else []
    if len(tap) != len(cases) or [item[0] for item in tap] != [
        case.description for case in cases
    ]:
        raise RunnerError(f'{job.name}: TAP/CSV test identities differ')
    if expected is not None and Counter(cases) != Counter(expected):
        raise RunnerError(f'{job.name}: executed tests differ from manifest')
    return cases, [
        status == 'PASSED' and item[1] for status, item in zip(statuses, tap)
    ]


def plan_tests(
    processes: Processes, base: list[str], output: Path, jobs: int
) -> tuple[list[Case], list[list[Case]]]:
    discovery: Job = make_job('discovery', output, [*base, '--dryRun'])
    processes.start(discovery)
    processes.wait([discovery])
    if discovery.returncode:
        raise RunnerError(f'discovery failed; see {discovery.directory / "stdout.log"}')
    cases, passed = validate_report(discovery)
    if not cases or not all(passed):
        raise RunnerError('empty selection or unsuccessful dry-run; no tests executed')
    # 少于 worker 数的用例无需启动空分片。
    count: int = min(jobs, len(cases))
    assignments: list[list[Case]] = []
    for number in range(1, count + 1):
        job: Job = make_job(
            f'plan-{number}', output, [*base, '--dryRun', f'--shard={number}/{count}']
        )
        processes.start(job)
        processes.wait([job])
        if job.returncode:
            raise RunnerError(
                f'{job.name}: dry-run failed; see {job.directory / "stdout.log"}'
            )
        selected, successes = validate_report(job)
        if not all(successes):
            raise RunnerError(f'{job.name}: unsuccessful dry-run')
        assignments.append(selected)
    flattened: list[Case] = [case for assignment in assignments for case in assignment]
    if Counter(flattened) != Counter(cases) or len(
        {case.id for case in flattened}
    ) != len(flattened):
        raise RunnerError('shard coverage has overlapping or omitted tests')
    return cases, assignments


def collect_results(
    jobs: list[Job], expected: list[Case], output: Path
) -> tuple[int, list[str]]:
    successes: dict[str, bool] = {}
    errors: list[str] = []
    for job in jobs:
        if job.returncode != 0:
            errors.append(f'{job.name}: exit={job.returncode}')
        try:
            cases, passed = validate_report(job, job.expected)
            for case, success in zip(cases, passed):
                if case.id in successes:
                    raise RunnerError(f'{job.name}: duplicate executed ID {case.id}')
                successes[case.id] = success
                if not success:
                    errors.append(
                        f'{job.name}: failed/skipped test {case.id} ({case.description})'
                    )
        except (RunnerError, OSError, ValueError, KeyError, csv.Error) as error:
            errors.append(f'{job.name}: invalid report: {error}')
    lines: list[str] = [f'1..{len(expected)}']
    for number, case in enumerate(expected, 1):
        status: str = 'ok' if successes.get(case.id, False) else 'not ok'
        lines.append(f'{status} {number} {case.description}')
    (output / 'test.tap').write_text('\n'.join(lines) + '\n')
    return sum(successes.values()), errors


def parser() -> argparse.ArgumentParser:
    result = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.ArgumentDefaultsHelpFormatter
    )
    result.add_argument(
        'paths',
        nargs='*',
        help='checkout-relative test files/directories; otherwise pipeline tag',
    )
    result.add_argument(
        '--all', action='store_true', help='discover all tests using nf-test.config'
    )
    result.add_argument(
        '--tag', action='append', default=[], help='nf-test tag; may be repeated'
    )
    result.add_argument(
        '--jobs', type=int, default=4, help='maximum concurrent nf-test workers'
    )
    result.add_argument(
        '--profile',
        default='docker',
        help='profile(s) appended to test, e.g. docker or singularity',
    )
    result.add_argument(
        '--nf-test', default='nf-test', help='nf-test executable path or PATH name'
    )
    result.add_argument(
        '--command-prefix',
        default='',
        help='optional argv prefix for every nf-test invocation; no shell evaluation',
    )
    result.add_argument(
        '--output-dir', type=Path, help='new report directory within checkout'
    )
    result.add_argument(
        '--plan-only',
        action='store_true',
        help='validate discovery and shards without workflow execution',
    )
    result.add_argument(
        '--cpus',
        type=int,
        help='total local executor CPU budget; default 75%% of visible CPUs',
    )
    result.add_argument(
        '--memory-gb',
        type=int,
        help='total local executor GiB budget; default 75%% of available memory',
    )
    return result


def execute(
    args: argparse.Namespace, output: Path, state: dict[str, Any], processes: Processes
) -> int:
    prefix: list[str] = shlex.split(args.command_prefix)
    if prefix:
        prefix[0] = executable(prefix[0], 'command prefix')
    nf_test: str = executable(args.nf_test, 'nf-test')
    executable('nextflow', 'Nextflow')
    for path in args.paths:
        candidate: Path = (ROOT / path).resolve()
        if not candidate.is_relative_to(ROOT) or not candidate.exists():
            raise RunnerError(f'test path must exist within checkout: {path}')
    base: list[str] = [
        *prefix,
        nf_test,
        'test',
        '--ci',
        '--verbose',
        f'--profile=+{args.profile}',
        '--shard-strategy=round-robin',
    ]
    tags: list[str] = args.tag or ([] if args.all or args.paths else ['pipeline'])
    for tag in tags:
        base += ['--tag', tag]
    base += args.paths
    before: dict[str, str] = source_fingerprint()
    manifest: dict[str, Any] = dict(
        schema_version=1,
        root=str(ROOT),
        revision=git('rev-parse', '--verify', 'HEAD').decode().strip()
        if (ROOT / '.git').exists()
        and subprocess.run(
            ['git', '-C', str(ROOT), 'rev-parse', '--verify', 'HEAD'],
            capture_output=True,
        ).returncode
        == 0
        else None,
        source_sha256=before,
        selection=dict(paths=args.paths, tags=tags, all=args.all),
        profile=args.profile,
        requested_jobs=args.jobs,
        command=base,
        python=sys.version.split()[0],
    )
    write_json(output / 'manifest.json', manifest)
    cases, assignments = plan_tests(processes, base, output, args.jobs)
    budget: dict[str, int] = resource_budget(args, len(assignments))
    discovery_log: str = (output / 'discovery/nf-test.log').read_text()
    versions: dict[str, str] = {}
    for key, pattern in (
        ('nf_test', r'\bApp - nf-test ([^\s]+)'),
        ('nextflow', r'\bNextflow Version: ([^\s]+)'),
    ):
        match = re.search(pattern, discovery_log)
        if match is None:
            raise RunnerError(f'cannot determine {key} version from discovery log')
        versions[key] = match[1]
    manifest.update(
        versions=versions,
        budget=budget,
        tests=[asdict(case) for case in cases],
        shards=[[case.id for case in group] for group in assignments],
        effective_jobs=len(assignments),
    )
    write_json(output / 'manifest.json', manifest)
    state.update(expected=len(cases), budget=budget)
    print(
        f'Plan: {len(cases)} tests / {len(assignments)} shards; '
        f'worker={budget["worker_cpus"]} CPUs / {budget["worker_memory_gb"]} GiB',
        flush=True,
    )
    if source_fingerprint() != before:
        raise RunnerError('source changed during discovery; plan invalid')
    if args.plan_only:
        state['status'] = 'planned'
        return 0
    jobs: list[Job] = []
    for index, assigned in enumerate(assignments, 1):
        if not assigned:
            continue
        job: Job = make_job(
            f'shard-{index}',
            output,
            [*base, f'--shard={index}/{len(assignments)}'],
            budget,
        )
        job.expected = assigned
        jobs.append(job)
    state['status'] = 'running'
    state['_jobs'] = jobs
    for job in jobs:
        print(f'[{job.name}] starting {len(job.expected)} tests', flush=True)
        processes.start(job)
    processes.wait(jobs)
    passed, errors = collect_results(jobs, cases, output)
    if source_fingerprint() != before:
        errors.append('source or snapshots changed during execution; run invalid')
    if errors:
        with (output / 'test.tap').open('a') as stream:
            stream.write('Bail out! runner validation failed; see summary.json\n')
    state.update(
        passed=passed,
        failed=len(cases) - passed,
        errors=errors,
        status='failed' if errors else 'passed',
    )
    return 1 if errors else 0


def main() -> int:
    cli = parser()
    args = cli.parse_args()
    if args.jobs < 1 or any(
        value is not None and value < 1 for value in (args.cpus, args.memory_gb)
    ):
        cli.error('--jobs, --cpus and --memory-gb must be positive integers')
    if args.all and (args.tag or args.paths):
        cli.error('--all cannot be combined with paths or --tag')
    if not re.fullmatch(r'[A-Za-z0-9_.,-]+', args.profile):
        cli.error('invalid appended profile')
    output: Path = (
        args.output_dir
        if args.output_dir
        else Path('.nf-test/parallel')
        / (
            datetime.now(timezone.utc).strftime('%Y%m%dT%H%M%SZ')
            + '-'
            + uuid4().hex[:8]
        )
    )
    output = (ROOT / output).resolve()
    if not output.is_relative_to(ROOT) or output == ROOT:
        cli.error('--output-dir must be a new directory within checkout')
    relative: Path = output.relative_to(ROOT)
    if any(relative.parts[0] == source for source in SOURCE_PATHS):
        cli.error(
            '--output-dir cannot be inside source/test directories; use .nf-test or .work'
        )
    state: dict[str, Any] = dict(
        schema_version=1,
        status='preflight',
        expected=0,
        passed=0,
        failed=0,
        errors=[],
        workers=[],
        start=time.time(),
    )
    code: int = 2
    created: bool = False
    try:
        lock_path: Path = ROOT / '.nf-test/parallel.lock'
        lock_path.parent.mkdir(exist_ok=True)
        with lock_path.open('a') as lock:
            try:
                fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            except BlockingIOError as error:
                raise RunnerError(
                    'another parallel nf-test run holds this checkout lock'
                ) from error
            output.mkdir(parents=True, exist_ok=False)
            created = True
            print(f'Reports: {output}', flush=True)
            with Processes() as processes:
                try:
                    code = execute(args, output, state, processes)
                except RunInterrupted as error:
                    state.update(status='interrupted', errors=[str(error)])
                    code = 128 + error.signum
                except (RunnerError, OSError, ValueError, KeyError, csv.Error) as error:
                    code = 1 if state['status'] == 'running' else 2
                    state.update(
                        status='failed' if code == 1 else 'error', errors=[str(error)]
                    )
    except (RunnerError, OSError) as error:
        state.update(status='error', errors=[str(error)])
    finally:
        if created:
            state['workers'] = [job.report() for job in state.pop('_jobs', [])]
            state.update(returncode=code, end=time.time())
            state['elapsed_seconds'] = state['end'] - state['start']
            write_json(output / 'summary.json', state)
        for error in state['errors']:
            print(f'ERROR: {error}', file=sys.stderr, flush=True)
    print(
        f'{state["status"]}: {state["passed"]}/{state["expected"]} passed; exit={code}',
        flush=True,
    )
    return code


if __name__ == '__main__':
    sys.exit(main())
