"""不启动计算，验证各分析模式独立的恢复定位。"""

import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

ROOT: Path = Path(__file__).resolve().parents[2]
SOURCE: Path = ROOT / 'scripts/hg002_benchmarking/run_benchmark.sh'
UUID: str = 'eef0301c-172f-483f-be1c-b41dcb3617ed'
RUN_NAME: str = 'hg002_small_pass_previous'


class RunnerTests(unittest.TestCase):
    def setUp(self) -> None:
        (ROOT / 'resources/hg002_benchmarking/tmp').mkdir(parents=True, exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=ROOT / 'resources/hg002_benchmarking/tmp')
        self.root: Path = Path(self.tmp.name)
        self.base: Path = self.root / 'resources/hg002_benchmarking'
        self.base.mkdir(parents=True)
        self.scripts: Path = self.root / 'scripts/hg002_benchmarking'
        self.scripts.mkdir(parents=True)
        shutil.copyfile(SOURCE.with_name('local_config.py'), self.scripts / 'local_config.py')
        (self.base / 'logs').mkdir()
        self.runner: Path = self.scripts / 'run_benchmark.sh'
        shutil.copyfile(SOURCE, self.runner)
        history: Path = self.root / '.nextflow/history'
        history.parent.mkdir()
        history.write_text(f'2026-10-22\t1s\t{RUN_NAME}\tOK\thash\t{UUID}\tcommand\n'
                           '2026-10-22\t1s\tother_mode\tOK\thash\t00000000-0000-0000-0000-000000000000\tcommand\n')
        self.saved: Path = self.base / 'logs/small_pass.run_name'
        self.saved.write_text(RUN_NAME + '\n')
        launcher: Path = self.root / 'bin/nextflow'
        launcher.parent.mkdir(parents=True)
        launcher.write_text(
            '#!/usr/bin/env bash\n'
            'printf "%s\\n" "$@"\n'
            'args=("$@"); name=""\n'
            'for ((i=0; i<${#args[@]}; i++)); do\n'
            '    if [[ "${args[i]}" == "-name" ]]; then name="${args[i+1]}"; fi\n'
            'done\n'
            'if [[ "${FAKE_HISTORY_STATUS-OK}" != "missing" ]]; then\n'
            '    printf "2026-10-22\\t1s\\t%s\\t%s\\thash\\t%s\\tcommand\\n" '
            f'"$name" "${{FAKE_HISTORY_STATUS-OK}}" "{UUID}" >> .nextflow/history\n'
            'fi\n'
            'exit "${FAKE_NEXTFLOW_EXIT:-0}"\n')
        launcher.chmod(0o755)
        self.params_dir: Path = self.root / '.local/hg002'
        self.params_dir.mkdir(parents=True)
        self.strata: Path = self.root / 'strata'
        self.strata.mkdir()
        (self.strata / 'regions.bed').write_text('chr1\t0\t1\n')
        (self.strata / 'strata.tsv').write_text('region\tregions.bed\n')
        self.params_text: str = (
            f'stratification_bed: {self.strata}\n'
            f'stratification_tsv: {self.strata / "strata.tsv"}\n'
        )
        (self.params_dir / 'small_pass.params.yaml').write_text(self.params_text)
        self.environment: dict[str, str] = dict(os.environ, NEXTFLOW_CMD=str(launcher), HG002_PYTHON=sys.executable)
        self.environment.pop('HG002_PARAMS_DIR', None)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def launch(self, *options: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(['bash', str(self.runner), 'small_pass', *options],
                              env=self.environment, capture_output=True, text=True, check=False)

    def assert_resume(self, *options: str) -> None:
        result = self.launch(*options)
        self.assertEqual(result.returncode, 0, result.stderr)
        arguments: list[str] = result.stdout.splitlines()
        self.assertIn('-resume', arguments)
        self.assertEqual(arguments[arguments.index('-resume') + 1], UUID)
        self.assertNotIn('last', arguments)
        self.assertNotIn(RUN_NAME, arguments)

    def test_private_parameters_are_selected(self) -> None:
        result = self.launch('-preview')
        self.assertEqual(result.returncode, 0, result.stderr)
        arguments: list[str] = result.stdout.splitlines()
        self.assertEqual(arguments[arguments.index('-params-file') + 1],
                         str(self.params_dir / 'small_pass.params.yaml'))

    def test_explicit_private_directory_is_selected(self) -> None:
        custom: Path = self.root / '.local/custom'
        custom.mkdir()
        (custom / 'small_pass.params.yaml').write_text(self.params_text)
        self.environment['HG002_PARAMS_DIR'] = str(custom)
        result = self.launch('-preview')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(str(custom / 'small_pass.params.yaml'), result.stdout.splitlines())

    def test_missing_private_parameters_fail_before_launch(self) -> None:
        (self.params_dir / 'small_pass.params.yaml').unlink()
        result = self.launch('-preview')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('缺少私有参数', result.stderr)
        self.assertEqual(result.stdout, '')

    def test_missing_stratifications_fail_before_launch_even_on_resume(self) -> None:
        (self.strata / 'strata.tsv').unlink()
        for mode in ('small_pass', 'small_all', 'small_region_small_stratified'):
            (self.params_dir / f'{mode}.params.yaml').write_text(self.params_text)
            saved: Path = self.base / f'logs/{mode}.run_name'
            saved.write_text(RUN_NAME + '\n')
            for options in (('-preview',), ('-resume', '-preview')):
                with self.subTest(mode=mode, options=options):
                    result = subprocess.run(
                        ['bash', str(self.runner), mode, *options],
                        env=self.environment, capture_output=True, text=True,
                    )
                    self.assertNotEqual(result.returncode, 0)
                    self.assertIn('分层资源未安装', result.stderr)
                    self.assertEqual(result.stdout, '')
                    self.assertEqual(saved.read_text().strip(), RUN_NAME)
                    self.assertFalse((self.root / 'work').exists())

    def test_small_region_structural_mode_does_not_require_official_strata(self) -> None:
        mode: str = 'small_region_sv_bench'
        (self.params_dir / f'{mode}.params.yaml').write_text('variant_type: structural\n')
        result = subprocess.run(
            ['bash', str(self.runner), mode, '-preview'],
            env=self.environment, capture_output=True, text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn(str(self.params_dir / f'{mode}.params.yaml'), result.stdout)

    def test_missing_listed_bed_is_rejected_before_launch(self) -> None:
        (self.strata / 'regions.bed').unlink()
        result = self.launch('-resume')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('BED', result.stderr)
        self.assertEqual(result.stdout, '')
        self.assertEqual(self.saved.read_text().strip(), RUN_NAME)

    def test_unpaired_stratification_parameter_is_rejected(self) -> None:
        (self.params_dir / 'small_pass.params.yaml').write_text(
            f'stratification_bed: {self.strata}\n'
        )
        result = self.launch('-resume')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('必须成对设置', result.stderr)
        self.assertEqual(result.stdout, '')

    def test_official_mode_cannot_silently_disable_stratifications(self) -> None:
        (self.params_dir / 'small_pass.params.yaml').write_text('igenomes_ignore: true\n')
        result = self.launch('-resume')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('分层资源未安装', result.stderr)
        self.assertEqual(result.stdout, '')

    def test_nextflow_can_be_selected_from_path(self) -> None:
        launcher: str = self.environment.pop('NEXTFLOW_CMD')
        self.environment['PATH'] = str(Path(launcher).parent) + os.pathsep + os.environ['PATH']
        result = self.launch('-preview')
        self.assertEqual(result.returncode, 0, result.stderr)

    def test_bare_resume_selects_mode_uuid_not_global_last(self) -> None:
        self.assert_resume('-resume', '-preview')

    def test_explicit_name_resolves_uuid(self) -> None:
        self.assert_resume('-resume', RUN_NAME)

    def test_explicit_uuid_passes_unchanged(self) -> None:
        self.assert_resume('-resume', UUID)

    def test_last_means_last_run_of_this_mode(self) -> None:
        self.assert_resume('-resume', 'last')

    def test_unknown_name_fails_without_overwriting_saved_run(self) -> None:
        result = self.launch('-resume', 'nonexistent')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('拒绝回退', result.stderr)
        self.assertEqual(self.saved.read_text().strip(), RUN_NAME)

    def test_first_bare_resume_starts_new_run(self) -> None:
        self.saved.unlink()
        result = self.launch('-resume', '-preview')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertNotIn('-resume', result.stdout.splitlines())
        self.assertIn('-preview', result.stdout.splitlines())


    def test_zero_exit_with_failed_history_is_rejected(self) -> None:
        self.environment['FAKE_HISTORY_STATUS'] = 'ERR'
        result = self.launch('-resume')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('history 状态为 ERR', result.stderr)

    def test_zero_exit_without_history_is_rejected(self) -> None:
        self.environment['FAKE_HISTORY_STATUS'] = 'missing'
        result = self.launch('-resume')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('history 状态为 缺失', result.stderr)

    def test_launcher_nonzero_exit_is_preserved(self) -> None:
        self.environment['FAKE_NEXTFLOW_EXIT'] = '7'
        result = self.launch('-resume')
        self.assertEqual(result.returncode, 7)


if __name__ == '__main__':
    unittest.main()
