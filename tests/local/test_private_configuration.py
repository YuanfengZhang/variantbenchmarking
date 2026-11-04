"""Check portable configuration without touching actual inputs or public templates."""

from contextlib import chdir
import importlib.util
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch

import yaml
import pysam

ROOT: Path = Path(__file__).resolve().parents[2]
SCRIPTS: Path = ROOT / 'scripts/hg002_benchmarking'


class PrivateConfigurationTests(unittest.TestCase):
    def setUp(self) -> None:
        directory: Path = ROOT / '.work'
        directory.mkdir(exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(dir=directory)
        self.addCleanup(self.temporary.cleanup)
        self.root: Path = Path(self.temporary.name)
        self.base: Path = self.root / 'resources/hg002_benchmarking'
        self.scripts: Path = self.root / 'scripts/hg002_benchmarking'
        self.base.mkdir(parents=True)
        self.scripts.mkdir(parents=True)
        for source in SCRIPTS.glob('*.py'):
            shutil.copyfile(source, self.scripts / source.name)
        self.private: Path = self.root / '.local/hg002'
        self.private.mkdir(parents=True)
        self.environment: dict[str, str] = dict(
            os.environ, HG002_PARAMS_DIR=str(self.private)
        )
        spec = importlib.util.spec_from_file_location(
            'private_fixture_config', self.scripts / 'local_config.py'
        )
        self.config = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(self.config)

    def launch(self, script: str, *args: str) -> subprocess.CompletedProcess[str]:
        return subprocess.run(
            [sys.executable, str(self.scripts / script), *args],
            cwd=self.root,
            env=self.environment,
            capture_output=True,
            text=True,
        )

    def test_default_private_directory_is_checkout_relative(self) -> None:
        with patch.dict(os.environ):
            os.environ.pop('HG002_PARAMS_DIR', None)
            self.assertEqual(self.config.parameter_directory(), self.private)

    def test_explicit_private_directory_is_supported(self) -> None:
        with tempfile.TemporaryDirectory(dir=self.root.parent) as directory:
            external: Path = Path(directory) / 'private'
            with patch.dict(os.environ, HG002_PARAMS_DIR=str(external)):
                self.assertEqual(self.config.parameter_directory(), external)
                self.config.write_params(
                    'small_region_small', {'variant_type': 'small'}
                )
                self.assertEqual(
                    self.config.read_params('small_region_small')['variant_type'],
                    'small',
                )
            self.assertTrue((external / 'small_region_small.params.yaml').is_file())

    def test_relative_private_directory_cli_is_checkout_relative_from_sibling_cwd(
        self,
    ) -> None:
        (self.private / 'small_region_small.params.yaml').write_text(
            'variant_type: small\n'
        )
        with tempfile.TemporaryDirectory(dir=self.root.parent) as directory:
            outside: Path = Path(directory)
            result = subprocess.run(
                [
                    sys.executable,
                    '-I',
                    str(self.scripts / 'local_config.py'),
                    '--check-mode',
                    'small_region_small',
                ],
                cwd=outside,
                env=dict(self.environment, HG002_PARAMS_DIR='.local/hg002'),
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertFalse((outside / '.local').exists())

    def test_relative_private_directory_generator_writes_to_checkout_from_sibling_cwd(
        self,
    ) -> None:
        (self.private / 'small_region_small.params.yaml').write_text(
            'analysis: germline\n'
        )
        with tempfile.TemporaryDirectory(dir=self.root.parent) as directory:
            outside: Path = Path(directory)
            result = subprocess.run(
                [
                    sys.executable,
                    str(self.scripts / 'make_small_region_reordering_fixture.py'),
                ],
                cwd=outside,
                env=dict(self.environment, HG002_PARAMS_DIR='.local/hg002'),
                capture_output=True,
                text=True,
            )
            self.assertEqual(result.returncode, 0, result.stderr)
            self.assertTrue(
                (
                    self.private / 'small_region_small_reordering_fixture.params.yaml'
                ).is_file()
            )
            self.assertFalse((outside / '.local').exists())
            self.assertFalse((outside / 'resources').exists())

    def test_relative_public_template_directory_is_rejected_from_sibling_cwd(
        self,
    ) -> None:
        with tempfile.TemporaryDirectory(dir=self.root.parent) as directory:
            outside: Path = Path(directory)
            with (
                chdir(outside),
                patch.dict(os.environ, HG002_PARAMS_DIR='resources/hg002_benchmarking'),
            ):
                with self.assertRaises(ValueError):
                    self.config.write_params(
                        'small_region_small', {'fasta': 'fixture.fa'}
                    )
            self.assertFalse((outside / 'resources').exists())
        self.assertFalse((self.base / 'small_region_small.params.yaml').exists())

    def test_public_template_directory_is_rejected(self) -> None:
        with patch.dict(os.environ, HG002_PARAMS_DIR=str(self.base)):
            with self.assertRaises(ValueError):
                self.config.write_params('small_region_small', {'fasta': 'fixture.fa'})
        self.assertFalse((self.base / 'small_region_small.params.yaml').exists())

    def test_missing_private_file_never_falls_back_to_public_template(self) -> None:
        (self.base / 'small_pass.params.yaml').write_text('fasta: public-template.fa\n')
        with patch.dict(os.environ, self.environment):
            with self.assertRaises(FileNotFoundError):
                self.config.read_params('small_pass')

    def test_private_roundtrip_does_not_overwrite_template(self) -> None:
        template: Path = self.base / 'small_pass.params.yaml'
        template.write_text('fasta: null\n')
        with patch.dict(os.environ, self.environment):
            self.config.write_params('small_pass', {'fasta': 'configured.fa'})
            self.assertEqual(
                self.config.read_params('small_pass')['fasta'], 'configured.fa'
            )
        self.assertEqual(template.read_text(), 'fasta: null\n')

    def test_reordering_generator_writes_only_private_parameters(self) -> None:
        (self.private / 'small_region_small.params.yaml').write_text(
            'analysis: germline\n'
        )
        template: Path = self.base / 'small_region_small_reordering_fixture.params.yaml'
        template.write_text('public-template\n')
        result = self.launch('make_small_region_reordering_fixture.py')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(template.read_text(), 'public-template\n')
        params: dict = yaml.safe_load((self.private / template.name).read_text())
        self.assertTrue(Path(params['fasta']).is_file())
        self.assertTrue(Path(params['fai']).is_file())
        self.assertEqual(params['genome'], None)

    def write_variant(self, path: Path, *, structural: bool = False) -> None:
        header = pysam.VariantHeader()
        header.contigs.add('chr20', length=20_000_000)
        header.formats.add('GT', 1, 'String', 'Genotype')
        header.add_sample('HG002_HG002' if structural else 'HG002')
        with pysam.VariantFile(str(path), 'wz', header=header) as handle:
            alleles: tuple[str, str] = (
                ('A', 'A' + 'T' * 50) if structural else ('A', 'C')
            )
            record = header.new_record(
                contig='chr20', start=10_000_010, alleles=alleles
            )
            record.filter.add('PASS')
            record.samples[0]['GT'] = (0, 1)
            handle.write(record)
        pysam.tabix_index(str(path), preset='vcf', force=True)

    def test_real_small_region_generator_uses_new_inputs_and_shared_sv_bed(
        self,
    ) -> None:
        truth: Path = self.root / 'truth'
        truth.mkdir()
        fasta: Path = self.root / 'reference.fa'
        fasta.write_text('>chr20\n' + 'A' * 20_000_000 + '\n')
        pysam.faidx(str(fasta))
        for kind, analysis in (('smvar', 'small_pass'), ('stvar', 'sv_refine')):
            self.write_variant(
                truth / f'HG002_GRCh38_v5.0q_{kind}.vcf.gz', structural=kind == 'stvar'
            )
            (truth / f'HG002_GRCh38_v5.0q_{kind}.benchmark.bed').write_text(
                'chr20\t0\t20000000\n'
            )
            (self.private / f'{analysis}.params.yaml').write_text(
                'analysis: germline\n'
            )
        result = self.launch(
            'make_small_region_inputs.py',
            '--fasta',
            str(fasta),
            '--truth-dir',
            str(truth),
            '--small-query',
            str(truth / 'HG002_GRCh38_v5.0q_smvar.vcf.gz'),
            '--sv-query',
            str(truth / 'HG002_GRCh38_v5.0q_stvar.vcf.gz'),
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        for mode in ('small_region_small', 'small_region_sv_refine'):
            params: dict = yaml.safe_load(
                (self.private / f'{mode}.params.yaml').read_text()
            )
            self.assertEqual(Path(params['input']).parent, self.base / 'small_region')
            for label in ('truth', 'query'):
                source: Path = self.base / 'small_region' / f'{mode}.{label}.vcf.gz'
                self.assertTrue(source.with_suffix('.gz.tbi').is_file())
                with pysam.VariantFile(str(source)) as handle:
                    self.assertEqual(len(list(handle)), 1)
            bed_name: str = (
                'small_region_small.bed'
                if mode == 'small_region_small'
                else 'small_region_sv.bed'
            )
            self.assertEqual(Path(params['regions_bed']).name, bed_name)
            self.assertTrue(Path(params['regions_bed']).is_file())
            self.assertTrue(Path(params['fai']).is_file())

    def test_real_sv_generator_uses_explicit_structural_modes(self) -> None:
        source: Path = self.root / 'variants.vcf.gz'
        self.write_variant(source, structural=True)
        sheet: Path = self.root / 'samples.csv'
        sheet.write_text(
            f'id,test_vcf,caller,subsample\nHG002,{source},manta,HG002_HG002\n'
        )
        for analysis in ('sv_bench', 'sv_bnd', 'sv_svanalyzer', 'sv_wittyer'):
            (self.private / f'{analysis}.params.yaml').write_text(
                yaml.safe_dump(
                    {
                        'input': str(sheet),
                        'truth_vcf': str(source),
                        'variant_type': 'structural',
                    }
                )
            )
        result = self.launch('make_small_region_sv_inputs.py')
        self.assertEqual(result.returncode, 0, result.stderr)
        for analysis in ('sv_bench', 'sv_bnd', 'sv_svanalyzer', 'sv_wittyer'):
            mode: str = f'small_region_{analysis}'
            params: dict = yaml.safe_load(
                (self.private / f'{mode}.params.yaml').read_text()
            )
            self.assertEqual(params['variant_type'], 'structural')
            self.assertEqual(Path(params['input']).stem, mode)
            self.assertEqual(Path(params['regions_bed']).name, 'small_region_sv.bed')
            self.assertTrue(Path(params['truth_vcf']).is_file())

    def test_stratified_generator_missing_official_tree_has_no_side_effects(
        self,
    ) -> None:
        (self.private / 'small_region_small.params.yaml').write_text(
            'analysis: germline\n'
        )
        result = self.launch('make_small_region_stratified_inputs.py')
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('分层资源未安装', result.stderr)
        self.assertFalse((self.base / 'small_region').exists())
        self.assertEqual(len(list(self.private.iterdir())), 1)

    def test_real_stratified_generator_preserves_both_stratification_modes(
        self,
    ) -> None:
        official: Path = (
            self.root / 'resources/giab_stratifications/extract_v3.6/GRCh38@all'
        )
        (official / 'nested').mkdir(parents=True)
        (official / 'nested/region.bed').write_text('chr20\t10000000\t10200000\n')
        (official / 'GRCh38-all-stratifications.tsv').write_text(
            'official\tnested/region.bed\n'
        )
        (self.private / 'small_region_small.params.yaml').write_text(
            'analysis: germline\n'
        )
        result = self.launch('make_small_region_stratified_inputs.py')
        self.assertEqual(result.returncode, 0, result.stderr)
        for mode in ('small_region_small_nested', 'small_region_small_stratified'):
            params: dict = yaml.safe_load(
                (self.private / f'{mode}.params.yaml').read_text()
            )
            self.assertTrue(Path(params['stratification_bed']).is_dir())
            self.assertTrue(Path(params['stratification_tsv']).is_file())
            self.assertEqual(Path(params['outdir']).name, mode)

    def test_small_filter_audit_accepts_explicit_reference_and_truth_directory(
        self,
    ) -> None:
        fasta: Path = self.root / 'audit-reference.fa'
        fasta.write_text('>chr1\n' + 'A' * 100 + '\n')
        pysam.faidx(str(fasta))
        truth: Path = self.root / 'audit-truth'
        truth.mkdir()
        (truth / 'HG002_GRCh38_v5.0q_smvar.benchmark.bed').write_text('chr1\t0\t50\n')
        derived: Path = self.base / 'derived'
        derived.mkdir()
        header = pysam.VariantHeader()
        header.contigs.add('chr1', length=100)
        header.filters.add('LowQual', None, None, 'low quality')
        header.formats.add('GT', 1, 'String', 'Genotype')
        header.add_sample('HG002')
        for name in (
            'truth.small.compatible.vcf.gz',
            'deepvariant.all.compatible.vcf.gz',
        ):
            with pysam.VariantFile(str(derived / name), 'wz', header=header) as handle:
                for start, status in ((9, 'PASS'), (19, 'LowQual')):
                    record = header.new_record(
                        contig='chr1', start=start, alleles=('A', 'C')
                    )
                    record.filter.add(status)
                    record.samples[0]['GT'] = (0, 1)
                    handle.write(record)
        result = self.launch(
            'audit_small_filters.py', '--fasta', str(fasta), '--truth-dir', str(truth)
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        audit: dict = json.loads((derived / 'small_filter_audit.json').read_text())
        for label in ('truth', 'query_all'):
            self.assertEqual(audit[label]['counts']['records'], 2)
            self.assertEqual(
                audit[label]['counts']['pass_or_unfiltered_alt_gt_bed_span'], 1
            )
            self.assertEqual(audit[label]['counts']['filtered_alt_gt_bed_start'], 1)

    def test_report_and_collector_cli_keep_only_seven_formal_modes(self) -> None:
        for script in ('collect_provenance.py', 'check_reports.py'):
            with self.subTest(script=script):
                result = self.launch(script, '--modes', 'small_region_sv_bench')
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn('invalid choice', result.stderr)

    def test_preparation_requires_explicit_external_inputs(self) -> None:
        for script in (
            'prepare_inputs.py',
            'make_small_region_inputs.py',
            'audit_reference.py',
            'audit_small_filters.py',
        ):
            with self.subTest(script=script):
                result = self.launch(script)
                self.assertEqual(result.returncode, 2, result.stderr)
                self.assertIn('required', result.stderr)
        self.assertFalse((self.base / 'small_region').exists())
        self.assertFalse((self.base / 'derived').exists())

    def test_small_region_module_import_has_no_filesystem_side_effect(self) -> None:
        result = subprocess.run(
            [
                sys.executable,
                '-c',
                'import sys; sys.path.insert(0, sys.argv[1]); import make_small_region_inputs',
                str(self.scripts),
            ],
            cwd=self.root,
            env=self.environment,
            capture_output=True,
            text=True,
        )
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertFalse((self.base / 'small_region').exists())


if __name__ == '__main__':
    unittest.main()
