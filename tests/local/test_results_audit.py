"""结果审计器的正反例，覆盖 Nextflow 脚本缩进与 heap 限额。"""

import importlib.util
from pathlib import Path
import tempfile
from types import ModuleType
import unittest
from unittest.mock import patch

ROOT: Path = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location('audit_results', ROOT / 'scripts/hg002_benchmarking/audit_results.py')
audit: ModuleType = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(audit)
LAUNCHER: str = 'docker run --memory 131072m --network none image /bin/bash .command.sh\n'


class ResultsAuditTests(unittest.TestCase):
    def test_heap_with_and_without_indentation(self) -> None:
        for indent in ('', '    ', '\t'):
            with self.subTest(indent=repr(indent)):
                result: dict[str, int] = audit.happy_heap_check(
                    f'#!/bin/bash\n{indent}export RTG_MEM=98304M  \nhap.py input.vcf.gz\n', LAUNCHER, 'fixture')
                self.assertEqual(result, {'happy_rtg_heap_mib': 98304, 'happy_container_memory_mib': 131072})

    def test_missing_heap_rejected(self) -> None:
        for command in ('hap.py input.vcf.gz\n', '# export RTG_MEM=98304M\n'):
            with self.subTest(command=command), self.assertRaisesRegex(AssertionError, 'heap 未受'):
                audit.happy_heap_check(command, LAUNCHER, 'fixture')

    def test_heap_outside_budget_rejected(self) -> None:
        for heap in (0, 98305, 131072):
            with self.subTest(heap=heap), self.assertRaisesRegex(AssertionError, 'heap 未受'):
                audit.happy_heap_check(f'export RTG_MEM={heap}M\n', LAUNCHER, 'fixture')

    def test_complex_region_warnings_are_deduplicated(self) -> None:
        warning: str = ('Evaluation too complex (50002 unresolved paths, 74449 iterations) at reference '
                        'region chr1:1288543-1289314. Variants in this region will not be included in results.\n')
        self.assertEqual(audit.rtg_complex_regions(warning + warning), ['chr1:1288543-1289314'])

    def test_unrelated_warning_is_not_a_complex_region(self) -> None:
        self.assertEqual(audit.rtg_complex_regions('WARNING: Creating template for vcfeval.\n'), [])

    def test_missing_container_limit_rejected(self) -> None:
        with self.assertRaisesRegex(AssertionError, 'heap 未受'):
            audit.happy_heap_check('export RTG_MEM=98304M\n', 'docker run image', 'fixture')


class RetryAuditTests(unittest.TestCase):
    def setUp(self) -> None:
        (ROOT / 'resources/hg002_benchmarking/tmp').mkdir(parents=True, exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=ROOT / 'resources/hg002_benchmarking/tmp')
        self.addCleanup(self.tmp.cleanup)
        self.root: Path = Path(self.tmp.name)
        self.base: Path = self.root / 'resources/hg002_benchmarking'
        (self.base / 'logs').mkdir(parents=True)
        self.mode: str = 'fixture'
        self.source: Path = self.root / 'input.vcf'
        self.source.write_text('input\n')
        self.root_patch = patch.object(audit, 'ROOT', self.root)
        self.base_patch = patch.object(audit, 'BASE', self.base)
        self.root_patch.start()
        self.base_patch.start()
        self.addCleanup(self.root_patch.stop)
        self.addCleanup(self.base_patch.stop)
        self.failed: dict[str, str] = self.attempt('1', 'aa/111111', 'FAILED')
        self.final: dict[str, str] = self.attempt('2', 'bb/222222', 'COMPLETED')
        self.log: Path = self.base / 'logs/fixture.nextflow.log'
        self.log.write_text(f'[{self.failed["hash"]}] NOTE: Process `{self.failed["name"]}` '
                            'terminated with an error exit status (137) -- Execution is retried (1)\n')

    def attempt(self, task_id: str, task_hash: str, status: str) -> dict[str, str]:
        bucket, prefix = task_hash.split('/')
        directory: Path = self.root / 'work/hg002_benchmarking' / self.mode / bucket / prefix
        directory.mkdir(parents=True)
        (directory / '.command.sh').write_text('vcf_to_csv.py input.vcf output.csv\n')
        (directory / '.exitcode').write_text('137' if status == 'FAILED' else '0')
        (directory / 'input.vcf').symlink_to(self.source)
        return {'task_id': task_id, 'hash': task_hash, 'status': status,
                'name': 'PIPELINE:VCF_TO_CSV (happy)', 'exit': '137' if status == 'FAILED' else '0'}

    def test_successful_retry_retains_failed_attempt_evidence(self) -> None:
        successful, recovered = audit.successful_attempts(self.mode, [self.failed, self.final])
        self.assertEqual(successful, [self.final])
        self.assertEqual(len(recovered), 1)
        self.assertEqual(recovered[0]['failed_exit'], '137')
        self.assertEqual(recovered[0]['successful_hash'], self.final['hash'])
        self.assertTrue(recovered[0]['recovery_verified'])

    def test_same_name_with_different_command_rejected(self) -> None:
        directory: Path = audit.task_work_directory(self.mode, self.final)
        (directory / '.command.sh').write_text('vcf_to_csv.py other.vcf output.csv\n')
        with self.assertRaisesRegex(AssertionError, '无唯一同命令同输入'):
            audit.successful_attempts(self.mode, [self.failed, self.final])

    def test_same_command_with_different_input_rejected(self) -> None:
        other: Path = self.root / 'other.vcf'
        other.write_text('other\n')
        staged: Path = audit.task_work_directory(self.mode, self.final) / 'input.vcf'
        staged.unlink()
        staged.symlink_to(other)
        with self.assertRaisesRegex(AssertionError, '无唯一同命令同输入'):
            audit.successful_attempts(self.mode, [self.failed, self.final])

    def test_missing_retry_log_rejected(self) -> None:
        self.log.write_text('No retry\n')
        with self.assertRaisesRegex(AssertionError, '缺少明确 retry'):
            audit.successful_attempts(self.mode, [self.failed, self.final])

    def test_aborted_attempt_rejected(self) -> None:
        self.failed['status'] = 'ABORTED'
        with self.assertRaisesRegex(AssertionError, '未恢复'):
            audit.successful_attempts(self.mode, [self.failed, self.final])

    def test_successful_trace_with_nonzero_actual_exit_rejected(self) -> None:
        directory: Path = audit.task_work_directory(self.mode, self.final)
        (directory / '.exitcode').write_text('137')
        with self.assertRaisesRegex(AssertionError, '实际退出码非零'):
            audit.successful_attempts(self.mode, [self.failed, self.final])


class ModeClassificationTests(unittest.TestCase):
    def test_small_region_sv_modes_do_not_enter_small_variant_task_checks(self) -> None:
        temporary: Path = ROOT / '.local/resource-migration/A/tmp'
        temporary.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(dir=temporary) as directory:
            root: Path = Path(directory)
            base: Path = root / 'resources/hg002_benchmarking'
            output: Path = root / 'output'
            (base / 'logs').mkdir(parents=True)
            (root / '.nextflow').mkdir()
            (root / '.nextflow/history').write_text('date\t1s\trun\tOK\thash\tuuid\tcommand\n')
            row: dict[str, str] = {'name': 'PIPELINE:STRUCTURAL_TOOL (fixture)', 'status': 'COMPLETED', 'hash': 'aa/bbbb'}
            for mode in (
                'small_region_sv_refine', 'small_region_sv_bench', 'small_region_sv_bnd',
                'small_region_sv_svanalyzer', 'small_region_sv_wittyer',
            ):
                pipeline: Path = output / mode / 'pipeline_info'
                pipeline.mkdir(parents=True)
                (pipeline / 'execution_trace_fixture.txt').write_text('fixture\n')
                (base / f'logs/{mode}.run_name').write_text('run\n')
                with (
                    self.subTest(mode=mode),
                    patch.multiple(audit, ROOT=root, BASE=base, OUTPUT=output),
                    patch.object(audit, 'read_csv', return_value=[row]),
                    patch.object(audit, 'successful_attempts', return_value=([row], [])),
                ):
                    result: dict = audit.execution_check(mode)
                    self.assertNotIn('truth_alt_gt_pass_or_unfiltered_confirmed', result)
                    self.assertEqual(result['tasks'], 1)


if __name__ == '__main__':
    unittest.main()
