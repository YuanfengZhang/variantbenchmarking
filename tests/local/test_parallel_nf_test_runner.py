"""并行 nf-test 入口的离线 CLI 集成回归。"""

from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import signal
import subprocess
import sys
import tempfile
import time
import unittest

ROOT: Path = Path(__file__).resolve().parents[2]
RUNNER: Path = ROOT / 'tests/run_nf_test.py'

# 模拟 nf-test 0.9.4 的公开 CSV、TAP 和日志协议，不启动 Nextflow。
FAKE_NF_TEST: str = r"""#!/usr/bin/env python3
import csv
import hashlib
import json
import os
from pathlib import Path
import signal
import subprocess
import sys
import time

args = sys.argv[1:]
def option(name, default=None):
    for i, item in enumerate(args):
        if item.startswith(name + '='):
            return item.split('=', 1)[1]
        if item == name:
            return args[i + 1]
    return default

mode = os.environ.get('FAKE_MODE', '')
dry = '--dryRun' in args
shard = option('--shard')
rows = json.loads(Path('cases.json').read_text())
if option('--tag'):
    rows = [r for r in rows if option('--tag') in r['tags']]
paths = [item for item in args[1:] if item.endswith('.nf.test')]
if paths:
    rows = [r for r in rows if r['filename'] in paths]
if shard:
    index, count = map(int, shard.split('/'))
    rows = rows[index - 1::count]
    if mode == 'overlap' and index == 2:
        rows = json.loads(Path('cases.json').read_text())[:1]
    if mode == 'omitted' and index == 2:
        rows = []

record = dict(args=args, dry=dry, shard=shard, start=time.time(), pid=os.getpid(),
              env={k: os.environ.get(k) for k in ('NFT_WORKDIR', 'TMPDIR', 'TMP', 'TEMP',
                   'JAVA_TOOL_OPTIONS', 'NXF_VER', 'NFT_PARALLEL_CPUS', 'NFT_PARALLEL_MEMORY')})
record_path = Path(os.environ['FAKE_RECORDS']) / (str(os.getpid()) + '.json')
record_tmp = record_path.with_suffix('.tmp')
record_tmp.write_text(json.dumps(record))
record_tmp.replace(record_path)
log = Path(option('--log'))
log.write_text('INFO App - nf-test 0.9.4\nINFO App - Nextflow Version: 26.04.6\n'
               + f'INFO Found {len(rows)} tests to execute.\n'
               + ''.join("INFO Run test '%s: %s'. type: fake\n" % (r['id'], r['test']) for r in rows))
if not dry:
    if mode == 'interrupt':
        child = subprocess.Popen([sys.executable, '-c', 'import time; time.sleep(120)'])
        record['child'] = child.pid
        record_tmp.write_text(json.dumps(record))
        record_tmp.replace(record_path)
        def stop(signum, frame):
            child.wait(timeout=5)
            sys.exit(128 + signum)
        signal.signal(signal.SIGTERM, stop)
        time.sleep(120)
    else:
        time.sleep(0.3 if shard and shard.startswith('1/') else 0.5)
    if mode == 'mutate':
        Path('main.nf').write_text('// changed during execution\n')
    if mode == 'mutate_script':
        Path('scripts/hg002_benchmarking/fixture.py').write_text('# changed during execution\n')
    if mode == 'mutate_snapshot':
        Path('tests/example.nf.test.snap').write_text('{}\n')
    if mode == 'missing':
        record['end'] = time.time()
        record_tmp.write_text(json.dumps(record))
        record_tmp.replace(record_path)
        sys.exit(0)

fields = ['filename', 'testsuite', 'type', 'test', 'result', 'start', 'end', 'time']
with Path(option('--csv')).open('w', newline='') as handle:
    writer = csv.DictWriter(handle, fieldnames=fields)
    writer.writeheader()
    for row in rows:
        result = 'FAILED' if mode == 'failed' and not dry and row == rows[0] else 'PASSED'
        writer.writerow(dict(filename=str(Path(row['filename']).resolve()), testsuite=row['testsuite'],
                             type='PipelineTestSuite', test=row['test'], result=result,
                             start='0', end='1', time='0.001'))
lines = [f'1..{len(rows)}']
for i, row in enumerate(rows, 1):
    status = 'not ok' if mode == 'failed' and not dry and i == 1 else 'ok'
    line = f"{status} {i} {row['testsuite']}: {row['test']}"
    if mode == 'skip' and not dry:
        line += ' # SKIP simulated'
    if mode == 'todo' and not dry:
        line += ' # TODO simulated'
    lines.append(line)
if not dry:
    if mode == 'bad_count':
        lines[0] = '1..999'
    elif mode == 'bad_name' and rows:
        lines[1] = 'ok 1 wrong test identity'
    elif mode == 'duplicate' and rows:
        lines.append(lines[1])
    elif mode == 'bail':
        lines.append('Bail out! failed reporter')
    elif mode == 'yaml_failure' and rows:
        lines[1] = lines[1].replace('ok ', 'not ok ', 1)
        lines[2:2] = ['  ---', '  failure: |', '    nested error', '  ...']
Path(option('--tap')).write_text('\n'.join(lines) + '\n')
record['end'] = time.time()
record_tmp.write_text(json.dumps(record))
record_tmp.replace(record_path)
sys.exit(7 if mode == 'nonzero' and not dry and shard and shard.startswith('1/') else 0)
"""


class ParallelNfTestRunnerTests(unittest.TestCase):
    def setUp(self) -> None:
        work: Path = ROOT / '.work'
        work.mkdir(exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(
            prefix='parallel-runner-', dir=work
        )
        self.root: Path = Path(self.temporary.name)
        (self.root / 'tests').mkdir()
        shutil.copyfile(RUNNER, self.root / 'tests/run_nf_test.py')
        (self.root / 'main.nf').write_text('// fixture\n')
        (self.root / 'scripts/hg002_benchmarking').mkdir(parents=True)
        (self.root / 'scripts/hg002_benchmarking/fixture.py').write_text('# fixture\n')
        (self.root / 'nf-test.config').write_text('config { profile = "test" }\n')
        (self.root / 'tests/example.nf.test').write_text('// fake cases\n')
        (self.root / 'tests/example.nf.test.snap').write_text('{"baseline": true}\n')
        self.cases: list[dict[str, str | list[str]]] = [
            dict(
                id=f'{i:08x}',
                filename='tests/example.nf.test',
                testsuite='Example suite',
                test=f'case {i}',
                tags=['pipeline'] if i < 5 else ['module'],
            )
            for i in range(1, 6)
        ]
        self.save_cases()
        self.bin: Path = self.root / 'tools'
        self.bin.mkdir()
        for name, content in (
            ('nf-test', FAKE_NF_TEST),
            ('nextflow', '#!/usr/bin/env bash\necho "nextflow version 26.04.6"\n'),
            (
                'fake-wrapper',
                '#!/usr/bin/env bash\necho called >> "$FAKE_WRAPPER_LOG"\nexec "$@"\n',
            ),
        ):
            tool: Path = self.bin / name
            tool.write_text(content)
            tool.chmod(0o755)
        self.records: Path = self.root / 'records'
        self.records.mkdir()
        self.env: dict[str, str] = dict(os.environ)
        self.env.update(
            PATH=f'{self.bin}:{Path(sys.executable).parent}:' + os.environ['PATH'],
            FAKE_RECORDS=str(self.records),
            FAKE_WRAPPER_LOG=str(self.root / 'wrapper.log'),
            NXF_VER='inherited-version',
            JAVA_TOOL_OPTIONS='-Dkeep.this=true',
        )
        self.env.pop('FAKE_MODE', None)
        self.output: Path = self.root / '.nf-test/result'
        subprocess.run(
            ['git', 'init', '-q', str(self.root)], check=True, capture_output=True
        )
        (self.root / '.gitignore').write_text('.nf-test/\nrecords/\ntools/\n')

    def tearDown(self) -> None:
        self.temporary.cleanup()

    def save_cases(self) -> None:
        (self.root / 'cases.json').write_text(json.dumps(self.cases))

    def command(self, *args: str) -> list[str]:
        return [
            sys.executable,
            str(self.root / 'tests/run_nf_test.py'),
            '--jobs',
            '2',
            '--cpus',
            '2',
            '--memory-gb',
            '2',
            '--output-dir',
            str(self.output),
            '--command-prefix',
            'fake-wrapper',
            *args,
        ]

    def launch(self, *args: str, mode: str = '') -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            self.command(*args),
            cwd=self.root,
            env=dict(self.env, FAKE_MODE=mode),
            text=True,
            capture_output=True,
            timeout=30,
            check=False,
        )

    def summary(self) -> dict:
        return json.loads((self.output / 'summary.json').read_text())

    def recorded(self, dry: bool = False) -> list[dict]:
        return [
            row
            for file in self.records.glob('*.json')
            if (row := json.loads(file.read_text()))['dry'] == dry
        ]

    def test_default_discovers_pipeline_and_actually_overlaps_workers(self) -> None:
        result = self.launch()
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        self.assertEqual(self.summary()['passed'], 4)
        actual = self.recorded()
        self.assertEqual(len(actual), 2)
        self.assertLess(max(r['start'] for r in actual), min(r['end'] for r in actual))
        self.assertEqual(len(self.recorded(dry=True)), 3)
        self.assertEqual((self.output / 'test.tap').read_text().count('\nok '), 4)

    def test_worker_isolation_environment_and_wrapper(self) -> None:
        self.assertEqual(self.launch().returncode, 0)
        rows = self.recorded()
        for key in ('NFT_WORKDIR', 'TMPDIR', 'JAVA_TOOL_OPTIONS'):
            self.assertEqual(len({r['env'][key] for r in rows}), 2)
        for row in rows:
            env = row['env']
            self.assertEqual(env['TMPDIR'], env['TMP'])
            self.assertEqual(env['TMPDIR'], env['TEMP'])
            self.assertIn('-Dkeep.this=true', env['JAVA_TOOL_OPTIONS'])
            self.assertIn(str(self.output), env['TMPDIR'])
            self.assertEqual(env['NXF_VER'], 'inherited-version')
            self.assertEqual(env['NFT_PARALLEL_CPUS'], '1')
            self.assertEqual(env['NFT_PARALLEL_MEMORY'], '1 GB')
            self.assertIn('--ci', row['args'])
            self.assertIn('--profile=+docker', row['args'])
            self.assertNotIn('--updateSnapshot', row['args'])
        self.assertGreaterEqual(
            len((self.root / 'wrapper.log').read_text().splitlines()), 5
        )

    def test_all_and_new_cases_are_discovered_without_fixed_count(self) -> None:
        self.cases.append(
            dict(
                id='00000006',
                filename='tests/example.nf.test',
                testsuite='New suite',
                test='new case',
                tags=['pipeline'],
            )
        )
        self.save_cases()
        result = self.launch('--all')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.summary()['passed'], 6)
        self.assertTrue(all('--tag' not in r['args'] for r in self.recorded()))

    def test_explicit_path_does_not_add_default_tag(self) -> None:
        result = self.launch('tests/example.nf.test')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.summary()['passed'], 5)

    def test_explicit_tag(self) -> None:
        result = self.launch('--tag', 'module')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.summary()['passed'], 1)
        self.assertEqual(len(self.recorded()), 1)

    def test_plan_only_never_executes_tests(self) -> None:
        result = self.launch('--plan-only')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.recorded(), [])
        self.assertEqual(self.summary()['status'], 'planned')
        self.assertFalse((self.output / 'test.tap').exists())

    def test_jobs_one_uses_same_protocol(self) -> None:
        self.assertEqual(self.launch('--jobs', '1').returncode, 0)
        self.assertEqual(len(self.recorded()), 1)
        self.assertEqual(self.summary()['passed'], 4)

    def test_overlap_and_omission_are_rejected_before_execution(self) -> None:
        for mode in ('overlap', 'omitted'):
            with self.subTest(mode=mode):
                self.output = self.output.with_name(mode)
                result = self.launch(mode=mode)
                self.assertEqual(result.returncode, 2, result.stdout + result.stderr)
                self.assertEqual(self.recorded(), [])

    def test_empty_selection_is_not_a_pass(self) -> None:
        self.cases = []
        self.save_cases()
        self.assertEqual(self.launch().returncode, 2)

    def test_report_failures_cannot_be_false_success(self) -> None:
        for mode in (
            'failed',
            'skip',
            'todo',
            'bad_count',
            'bad_name',
            'duplicate',
            'bail',
            'missing',
            'yaml_failure',
        ):
            with self.subTest(mode=mode):
                self.output = self.output.with_name(mode)
                result = self.launch(mode=mode)
                self.assertEqual(result.returncode, 1, result.stdout + result.stderr)
                self.assertEqual(self.summary()['status'], 'failed')
                self.assertTrue(self.summary()['errors'])

    def test_nonzero_waits_for_other_worker_and_preserves_exit_code(self) -> None:
        result = self.launch(mode='nonzero')
        self.assertEqual(result.returncode, 1, result.stderr)
        self.assertEqual(len(self.recorded()), 2)
        self.assertTrue(all('end' in r for r in self.recorded()))
        self.assertIn(7, [r['returncode'] for r in self.summary()['workers']])
        self.assertIn('Bail out!', (self.output / 'test.tap').read_text())

    def test_code_or_snapshot_mutation_invalidates_run(self) -> None:
        for mode in ('mutate', 'mutate_snapshot', 'mutate_script'):
            with self.subTest(mode=mode):
                self.output = self.output.with_name(mode)
                self.assertEqual(self.launch(mode=mode).returncode, 1)
                self.assertIn('source', ' '.join(self.summary()['errors']).lower())
                self.assertIn('Bail out!', (self.output / 'test.tap').read_text())

    def test_output_directory_cannot_be_inside_scripts(self) -> None:
        self.output = self.root / 'scripts/reports'
        result = self.launch()
        self.assertEqual(result.returncode, 2, result.stderr)
        self.assertIn('source/test directories', result.stderr)
        self.assertFalse(self.output.exists())
        self.assertEqual(self.recorded(), [])

    def test_output_directory_is_never_overwritten(self) -> None:
        self.output.mkdir(parents=True)
        marker: Path = self.output / 'keep'
        marker.write_text('untouched')
        self.assertEqual(self.launch().returncode, 2)
        self.assertEqual(marker.read_text(), 'untouched')

    def test_invalid_arguments_and_budget_fail_early(self) -> None:
        for args in (
            ('--jobs', '0'),
            ('--cpus', '1'),
            ('--memory-gb', '1'),
            ('--updateSnapshot',),
            ('--all', '--tag', 'pipeline'),
        ):
            with self.subTest(args=args):
                self.output = self.output.with_name(
                    'invalid-' + str(len(list(self.root.iterdir())))
                )
                self.assertEqual(self.launch(*args).returncode, 2)
        self.assertEqual(self.recorded(), [])

    def test_missing_dependency_has_actionable_error(self) -> None:
        result = self.launch('--nf-test', '/nonexistent/nf-test')
        self.assertEqual(result.returncode, 2)
        self.assertIn('nf-test', result.stderr)

    def test_sigint_sigterm_reap_children_and_lock_rejects_second_run(self) -> None:
        for signum in (signal.SIGINT, signal.SIGTERM):
            with self.subTest(signum=signum):
                self.output = self.output.with_name(f'interrupt-{signum}')
                process = subprocess.Popen(
                    self.command(),
                    cwd=self.root,
                    env=dict(self.env, FAKE_MODE='interrupt'),
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    text=True,
                )
                deadline: float = time.monotonic() + 15
                owned: list[dict] = []
                try:
                    while time.monotonic() < deadline:
                        owned = [
                            r
                            for r in self.recorded()
                            if 'child' in r
                            and r['env']['TMPDIR'].startswith(str(self.output))
                        ]
                        if len(owned) == 2:
                            break
                        time.sleep(0.03)
                    self.assertEqual(len(owned), 2)
                    other = self.launch(
                        '--output-dir', str(self.output.with_name('blocked'))
                    )
                    self.assertEqual(other.returncode, 2, other.stdout + other.stderr)
                    unrelated = subprocess.Popen(
                        [sys.executable, '-c', 'import time; time.sleep(30)']
                    )
                    try:
                        process.send_signal(signum)
                        stdout, stderr = process.communicate(timeout=15)
                        self.assertEqual(
                            process.returncode, 128 + signum, stdout + stderr
                        )
                        self.assertIsNone(unrelated.poll())
                    finally:
                        unrelated.terminate()
                        unrelated.wait()
                    self.assertEqual(self.summary()['status'], 'interrupted')
                    for row in owned:
                        with self.assertRaises(ProcessLookupError):
                            os.kill(row['child'], 0)
                finally:
                    if process.poll() is None:
                        process.send_signal(signal.SIGTERM)
                        process.communicate(timeout=15)


if __name__ == '__main__':
    unittest.main()
