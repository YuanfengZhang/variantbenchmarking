"""Check resource and configuration contracts without running analysis tasks.

Configuration assertions are static: effective Nextflow resolution and task-image
acceptance need separate Nextflow validation.
"""

import json
import os
import re
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

ROOT: Path = Path(__file__).resolve().parents[2]
SCRIPTS: Path = ROOT / 'scripts/hg002_benchmarking'


class ReleaseConfigurationContractTests(unittest.TestCase):
    def test_site_config_preserves_resources_without_overriding_release(self) -> None:
        config: str = (ROOT / 'resources/hg002_benchmarking/hg002.config').read_text()
        selector: re.Match[str] | None = re.search(
            r"withName:\s*'HAPPY_\(HAPPY\|PREPY\)'\s*\{([^{}]*)\}",
            config,
        )
        self.assertIsNotNone(selector)
        assert selector is not None
        body: str = selector.group(1)
        self.assertRegex(body, r'\bcpus\s*=\s*24\b')
        self.assertRegex(body, r"\bmemory\s*=\s*'128 GB'")
        self.assertNotRegex(body, r'\bcontainer\s*=')


class WorkflowConfigurationContractTests(unittest.TestCase):
    def test_pair_guard_precedes_optional_stratification_channels(self) -> None:
        source: str = (ROOT / 'workflows/variantbenchmarking.nf').read_text()
        optional_branch: str = (
            'if (params.stratification_bed && params.stratification_tsv)'
        )
        self.assertIn(optional_branch, source)
        prefix: str = source.split(optional_branch, maxsplit=1)[0]
        self.assertIn(
            '(params.stratification_bed && !params.stratification_tsv)', prefix
        )
        self.assertIn(
            '(!params.stratification_bed && params.stratification_tsv)', prefix
        )
        self.assertIn(
            'error "[nf-core/variantbenchmarking] ERROR: Please specify '
            '--stratification_bed and --stratification_tsv together"',
            prefix,
        )


class LocalResourceContractTests(unittest.TestCase):
    def test_local_payloads_are_covered_by_ignore_rules(self) -> None:
        paths: list[str] = [
            'resources/' + 'modern' + '_happy/Dockerfile',
            'resources/' + 'modern' + '_happy/patches/local.patch',
            'resources/giab_stratifications/download_v3.6/archive.tar.gz',
            'resources/giab_stratifications/extract_v3.6/GRCh38/local.bed.gz',
            'resources/giab_stratifications/extract_v3.6.manifest.json',
        ]
        result: subprocess.CompletedProcess[str] = subprocess.run(
            ['git', '-C', str(ROOT), 'check-ignore', '--no-index', '--stdin'],
            input='\n'.join(paths) + '\n',
            capture_output=True,
            text=True,
            check=False,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertCountEqual(result.stdout.splitlines(), paths)

    def test_formal_scripts_replace_the_resource_script_directory(self) -> None:
        self.assertFalse(
            os.path.lexists(ROOT / 'resources/hg002_benchmarking' / 'scripts')
        )
        names: tuple[str, ...] = (
            'audit_preprocessing.py',
            'audit_reference.py',
            'audit_results.py',
            'audit_small_filters.py',
            'check_reports.py',
            'collect_provenance.py',
            'local_config.py',
            'make_small_region_inputs.py',
            'make_small_region_reordering_fixture.py',
            'make_small_region_stratified_inputs.py',
            'make_small_region_sv_inputs.py',
            'prepare_inputs.py',
            'prepare_stratifications.py',
            'run_benchmark.sh',
            'summarize_coverage.py',
        )
        for name in names:
            with self.subTest(script=name):
                self.assertTrue((SCRIPTS / name).is_file())
        retired: str = 'sm' + 'oke'
        self.assertFalse(any(retired in entry.name for entry in SCRIPTS.iterdir()))


class StratificationGuardCliTests(unittest.TestCase):
    def setUp(self) -> None:
        scratch: Path = ROOT / '.work'
        scratch.mkdir(exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(dir=scratch)
        self.addCleanup(self.temporary.cleanup)
        self.root: Path = Path(self.temporary.name)
        self.private: Path = self.root / 'private'
        self.private.mkdir()
        self.strata: Path = self.root / 'strata'
        self.strata.mkdir()
        (self.strata / 'fixture.bed').write_text('chr20\t0\t10\n')
        self.tsv: Path = self.strata / 'stratifications.tsv'
        self.tsv.write_text('fixture\tfixture.bed\n')
        self.environment: dict[str, str] = dict(
            os.environ,
            HG002_PARAMS_DIR=str(self.private),
            PYTHONDONTWRITEBYTECODE='1',
        )

    def launch(self, script: str, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, '-I', '-B', str(SCRIPTS / script), *args],
            cwd=self.root,
            env=self.environment,
            capture_output=True,
            text=True,
            check=False,
        )

    def check_mode(
        self,
        mode: str,
        params: dict[str, str | None],
    ) -> subprocess.CompletedProcess[str]:
        path: Path = self.private / f'{mode}.params.yaml'
        content: str = json.dumps(params) + '\n'
        path.write_text(content)
        result: subprocess.CompletedProcess[str] = self.launch(
            'local_config.py',
            '--check-mode',
            mode,
        )
        self.assertEqual(path.read_text(), content)
        return result

    def test_official_modes_require_explicit_stratifications(self) -> None:
        for mode in ('small_pass', 'small_all', 'small_region_small_stratified'):
            with self.subTest(mode=mode):
                result = self.check_mode(mode, {})
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('分层资源未安装', result.stderr)

    def test_unstratified_modes_accept_absent_optional_resources(self) -> None:
        for mode in (
            'small_region_small',
            'small_region_small_nested',
            'small_region_small_reordering_fixture',
            'small_region_sv_refine',
            'small_region_sv_bench',
            'small_region_sv_bnd',
            'small_region_sv_svanalyzer',
            'small_region_sv_wittyer',
        ):
            with self.subTest(mode=mode):
                result = self.check_mode(mode, {})
                self.assertEqual(result.returncode, 0, result.stderr)

    def test_a_single_stratification_field_is_not_silently_ignored(self) -> None:
        for field, value in (
            ('stratification_bed', self.strata),
            ('stratification_tsv', self.tsv),
        ):
            with self.subTest(field=field):
                result = self.check_mode('small_region_small', {field: str(value)})
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('必须成对设置', result.stderr)

    def test_absent_installed_paths_fail_before_analysis(self) -> None:
        cases: tuple[dict[str, str], ...] = (
            {
                'stratification_bed': str(self.root / 'absent'),
                'stratification_tsv': str(self.tsv),
            },
            {
                'stratification_bed': str(self.strata),
                'stratification_tsv': str(self.root / 'absent.tsv'),
            },
        )
        for params in cases:
            with self.subTest(params=params):
                result = self.check_mode('small_pass', params)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('分层资源未安装', result.stderr)

    def test_tsv_cannot_reference_a_missing_bed(self) -> None:
        self.tsv.write_text('missing\tabsent.bed\n')
        result = self.check_mode(
            'small_pass',
            {
                'stratification_bed': str(self.strata),
                'stratification_tsv': str(self.tsv),
            },
        )
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('分层资源未安装', result.stderr)
        self.assertIn('absent.bed', result.stderr)
        self.assertFalse((self.strata / 'absent.bed').exists())

    def test_complete_installed_stratifications_validate_read_only(self) -> None:
        before: dict[Path, bytes] = {
            path: path.read_bytes() for path in self.strata.iterdir()
        }
        for mode in ('small_pass', 'small_all', 'small_region_small_stratified'):
            with self.subTest(mode=mode):
                result = self.check_mode(
                    mode,
                    {
                        'stratification_bed': str(self.strata),
                        'stratification_tsv': str(self.tsv),
                    },
                )
                self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(
            {path: path.read_bytes() for path in self.strata.iterdir()},
            before,
        )

    def test_historical_manifest_blocks_recreation_before_archive_access(self) -> None:
        historical: bytes = b'Historical manifest must remain byte-for-byte intact.\n'
        archive: Path = self.root / 'absent-archive.tar.gz'
        for explicit in (False, True):
            with self.subTest(explicit_manifest=explicit):
                destination: Path = self.root / f'extracted-{explicit}'
                manifest: Path = (
                    self.root / 'independent-history.json'
                    if explicit
                    else self.root / f'{destination.name}.manifest.json'
                )
                manifest.write_bytes(historical)
                args: list[str] = [
                    '--archive',
                    str(archive),
                    '--destination',
                    str(destination),
                ]
                if explicit:
                    args.extend(['--manifest', str(manifest)])
                result = self.launch('prepare_stratifications.py', *args)
                self.assertNotEqual(result.returncode, 0)
                self.assertIn('拒绝覆盖历史清单', result.stderr)
                self.assertNotIn('FileNotFoundError', result.stderr)
                self.assertEqual(manifest.read_bytes(), historical)
                self.assertFalse(destination.exists())
        self.assertFalse(archive.exists())


if __name__ == '__main__':
    unittest.main()
