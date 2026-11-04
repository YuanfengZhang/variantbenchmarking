"""Exercise provenance path handling through the real collector entry point."""

from contextlib import chdir, redirect_stdout
import hashlib
import importlib.util
import io
import json
import os
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import yaml

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'


class ProvenanceConfigurationTests(unittest.TestCase):
    def setUp(self) -> None:
        temporary_root: Path = ROOT / '.work'
        temporary_root.mkdir(exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(dir=temporary_root)
        self.addCleanup(self.temporary.cleanup)
        self.sandbox: Path = Path(self.temporary.name)
        self.root: Path = self.sandbox / 'checkout'
        self.base: Path = self.root / 'resources/hg002_benchmarking'
        self.output: Path = self.root / 'output/HG002_GIABv5q_20261022'
        spec = importlib.util.spec_from_file_location(
            'fixture_provenance',
            ROOT / 'scripts/hg002_benchmarking/collect_provenance.py',
        )
        self.collector = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.collector)
        for name in (
            'main.nf',
            'nextflow.config',
            'nextflow_schema.json',
            'conf/local.config',
            'conf/modules.config',
            'resources/hg002_benchmarking/hg002.config',
            'resources/hg002_benchmarking/derived/manifest.json',
            'resources/hg002_benchmarking/derived/reference_compatibility.json',
            'resources/giab_stratifications/extract_v3.6.manifest.json',
        ):
            self.put(self.root / name, '{}')
        (self.root / 'scripts/hg002_benchmarking').mkdir(parents=True)
        self.put(
            self.root / 'scripts/hg002_benchmarking/fixture.py', '# source fixture\n'
        )
        self.put(
            self.root / '.nextflow/history', 'date\t1s\trun\tOK\t0\tuuid\tcommand\n'
        )
        self.put(self.base / 'logs/small_pass.run_name', 'run\n')
        self.put(self.base / 'logs/small_pass.nextflow.log', 'retained fixture log\n')
        for name in ('happy', 'svanalyzer'):
            self.put(self.base / f'logs/{name}_package_metadata.json', '{}')
        pipeline: Path = self.output / 'small_pass/pipeline_info'
        self.put(pipeline / 'execution_trace_fixture.txt', 'name\tstatus\thash\n')
        self.put(
            pipeline / 'nf_core_variantbenchmarking_software_mqc_versions.yml', '{}'
        )

    @staticmethod
    def put(path: Path, content: str) -> None:
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)

    @staticmethod
    def git_output(command: list[str], **kwargs: object) -> str | bytes:
        if command == ['git', 'diff', '--name-only', 'HEAD']:
            return ''
        if command == ['git', 'diff', '--binary', 'HEAD']:
            return b''
        if command == ['git', 'branch', '--show-current']:
            return 'master\n'
        if command == ['git', 'rev-parse', 'HEAD']:
            return 'fixture-head\n'
        raise AssertionError(f'Unexpected external command: {command}')

    def collect(
        self,
        private: Path,
        csv_path: Path,
        *,
        relative_csv: bool = False,
        relative_directory: bool = False,
    ) -> dict[str, object]:
        self.put(csv_path, 'id,test_vcf,caller,subsample\n')
        input_path: str = str(
            csv_path.relative_to(self.root) if relative_csv else csv_path
        )
        params: Path = private / 'small_pass.params.yaml'
        self.put(params, yaml.safe_dump({'input': input_path}))
        selected: str = str(
            private.relative_to(self.root) if relative_directory else private
        )
        with (
            patch.multiple(
                self.collector, ROOT=self.root, BASE=self.base, OUTPUT=self.output
            ),
            patch.dict(os.environ, HG002_PARAMS_DIR=selected),
            patch('sys.argv', ['collect_provenance.py', '--modes', 'small_pass']),
            patch.object(
                self.collector.subprocess, 'check_output', side_effect=self.git_output
            ),
            patch.object(
                self.collector.AUDIT, 'successful_attempts', return_value=([], 0)
            ),
            chdir(self.sandbox),
            redirect_stdout(io.StringIO()),
        ):
            self.collector.main()
        result: dict[str, object] = json.loads(
            (self.base / 'derived/software_and_run_manifest.json').read_text()
        )
        for path in (
            params,
            csv_path,
            self.root / 'scripts/hg002_benchmarking/fixture.py',
        ):
            key: str = (
                str(path.relative_to(self.root))
                if path.is_relative_to(self.root)
                else str(path)
            )
            self.assertEqual(
                result['files'][key], hashlib.sha256(path.read_bytes()).hexdigest()
            )
        return result

    def test_absolute_checkout_configuration(self) -> None:
        self.collect(self.root / '.local/hg002', self.root / 'samples.csv')

    def test_relative_csv_is_checkout_relative(self) -> None:
        self.collect(
            self.root / '.local/hg002', self.root / 'samples.csv', relative_csv=True
        )

    def test_relative_private_directory_is_checkout_relative(self) -> None:
        self.collect(
            self.root / '.local/hg002',
            self.root / 'samples.csv',
            relative_csv=True,
            relative_directory=True,
        )

    def test_external_private_directory_and_csv(self) -> None:
        self.collect(self.sandbox / 'private', self.sandbox / 'inputs/samples.csv')

    def test_public_output_templates_match_audit_consumers(self) -> None:
        templates: list[Path] = sorted(BASE.glob('*.params.yaml'))
        self.assertEqual(len(templates), 16)
        for template in templates:
            with self.subTest(template=template.name):
                mode: str = template.name.removesuffix('.params.yaml')
                params: dict[str, object] = yaml.safe_load(template.read_text())
                self.assertEqual(
                    ROOT / str(params['outdir']), self.collector.OUTPUT / mode
                )


if __name__ == '__main__':
    unittest.main()
