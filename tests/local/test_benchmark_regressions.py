"""无需联网的汇总和派生输入回归测试。"""

import importlib.util
import hashlib
import io
import os
import subprocess
import sys
import json
import tempfile
import tarfile
import unittest
from pathlib import Path

import pandas as pd
import pysam

ROOT: Path = Path(__file__).resolve().parents[2]


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


merge = load_module('merge_reports', ROOT / 'bin/merge_reports.py')
prepare = load_module('prepare_inputs', ROOT / 'scripts/hg002_benchmarking/prepare_inputs.py')
stratifications = load_module('prepare_stratifications', ROOT / 'scripts/hg002_benchmarking/prepare_stratifications.py')


class BenchmarkRegressionTests(unittest.TestCase):
    def setUp(self) -> None:
        (ROOT / 'resources/hg002_benchmarking/tmp').mkdir(parents=True, exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=ROOT / 'resources/hg002_benchmarking/tmp')
        self.directory = Path(self.tmp.name)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def test_happy_distinguishes_totals_and_each_tp(self) -> None:
        path = self.directory / 'HG002.GIABv5q.deepvariant.summary.csv'
        row: dict = {
            'Type': 'SNP', 'Filter': 'PASS', 'TRUTH.TOTAL': 100, 'TRUTH.TP': 90,
            'TRUTH.FN': 10, 'QUERY.TOTAL': 95, 'QUERY.TP': 88, 'QUERY.FP': 5,
            'QUERY.UNK': 2, 'FP.gt': 1, 'FP.al': 4, 'METRIC.Recall': 0.9,
            'METRIC.Precision': 88 / 93, 'METRIC.Frac_NA': 2 / 95,
            'METRIC.F1_Score': 0.92, 'TRUTH.TOTAL.TiTv_ratio': 2.0,
            'QUERY.TOTAL.TiTv_ratio': 2.1, 'TRUTH.TOTAL.het_hom_ratio': 1.5,
            'QUERY.TOTAL.het_hom_ratio': 1.6,
        }
        pd.DataFrame([row]).to_csv(path, index=False)
        result = merge.get_happy_results([str(path)]).iloc[0]
        self.assertEqual(result['TP_base'], 90)
        self.assertEqual(result['TP_comp'], 88)
        self.assertEqual(result['TRUTH_TOTAL'], 100)
        self.assertEqual(result['QUERY_TOTAL'], 95)
        self.assertEqual(result['Precision'], 88 / 93)
        pd.DataFrame([row]).drop(columns='QUERY.TP').to_csv(path, index=False)
        legacy = merge.get_happy_results([str(path)]).iloc[0]
        self.assertEqual(legacy['TP_base'], 90)
        self.assertEqual(legacy['TP_comp'], 88)

    def test_svanalyzer_distinguishes_truth_and_query_tp(self) -> None:
        path: Path = self.directory / 'HG002.GIABv5q.manta.report'
        path.write_text(
            'Number of detected true variants (DTP): 10\n'
            'Number of undetected true variants (FN): 3\n'
            'Recall (DTP/(DTP+FN)): 76.92%\n'
            'Number of predictions that are true (PTP): 8\n'
            'Number of false positives (FP): 2\n'
            'Precision (PTP/(PTP+FP)): 80.00%\n'
            'F1 (2*Recall*Precision/(Recall+Precision): 0.78431372549\n')
        row = merge.get_svbenchmark_results([str(path)]).iloc[0]
        self.assertEqual((row['TP_base'], row['TP_comp'], row['FN'], row['FP']), (10, 8, 3, 2))
        self.assertEqual(row['Precision'], 0.8)

    def test_refine_summary_parser(self) -> None:
        path = self.directory / 'HG002.GIABv5q.manta.refine.variant_summary.json'
        path.write_text(json.dumps({'TP-base': 10, 'TP-comp': 9, 'FP': 2, 'FN': 3,
                                    'precision': 9 / 11, 'recall': 10 / 13, 'f1': 0.79}))
        result = merge.get_truvari_results([str(path)]).iloc[0]
        self.assertEqual((result['TP_base'], result['TP_comp']), (10, 9))

    def test_unknown_insertion_size_not_inferred_from_partial_sequence(self) -> None:
        header = pysam.VariantHeader()
        header.contigs.add('chr1', length=1000)
        header.info.add('SVLEN', 1, 'Integer', 'length')
        header.info.add('SVTYPE', 1, 'String', 'type')
        header.info.add('LEFT_SVINSSEQ', 1, 'String', 'partial')
        header.info.add('RIGHT_SVINSSEQ', 1, 'String', 'partial')
        record = header.new_record(contig='chr1', start=99, stop=100, alleles=('A', '<INS>'))
        record.info['SVTYPE'] = 'INS'
        record.info['LEFT_SVINSSEQ'] = 'A' * 60
        record.info['RIGHT_SVINSSEQ'] = 'T' * 60
        self.assertIsNone(prepare.variant_size(record))

    def test_size_boundary_and_missing_filter(self) -> None:
        header = pysam.VariantHeader()
        header.contigs.add('chr1', length=1000)
        header.info.add('SVLEN', 1, 'Integer', 'length')
        for length in (49, 50, 51):
            record = header.new_record(contig='chr1', start=99, alleles=('A', 'A' + 'T' * length))
            self.assertEqual(prepare.variant_size(record), length)
            self.assertTrue(prepare.is_pass(record))


    def reference_fixture(self) -> tuple[pysam.VariantHeader, pysam.FastaFile]:
        path: Path = self.directory / 'reference.fa'
        path.write_text('>chr1\n' + 'ACGT' * 1000 + '\n')
        pysam.faidx(str(path))
        header = pysam.VariantHeader()
        header.contigs.add('chr1', length=2_000_000)
        header.info.add('SVLEN', 1, 'Integer', 'length')
        header.info.add('SVTYPE', 1, 'String', 'type')
        header.info.add('END', 1, 'Integer', 'end')
        header.info.add('SVINSSEQ', 1, 'String', 'complete insertion sequence')
        return header, pysam.FastaFile(str(path))

    def test_symbolic_deletion_reconstructed_without_mutating_source(self) -> None:
        header, reference = self.reference_fixture()
        with reference:
            record = header.new_record(contig='chr1', start=99, stop=150, alleles=('T', '<DEL>'))
            record.info['SVTYPE'] = 'DEL'
            record.info['SVLEN'] = -50
            converted, reason = prepare.resolve(record, reference)
            self.assertEqual(reason, 'reference_resolved_deletion')
            self.assertEqual(converted.ref, reference.fetch('chr1', 99, 150).upper())
            self.assertEqual(converted.alts, ('T',))
            self.assertEqual(prepare.variant_size(converted), 50)
            self.assertEqual(record.alts, ('<DEL>',))

    def test_tandem_duplication_reconstructed_as_insertion(self) -> None:
        header, reference = self.reference_fixture()
        with reference:
            record = header.new_record(contig='chr1', start=199, stop=250, alleles=('T', '<DUP:TANDEM>'))
            record.info['SVTYPE'] = 'DUP'
            record.info['SVLEN'] = 50
            converted, reason = prepare.resolve(record, reference)
            self.assertEqual(reason, 'reference_resolved_tandem_duplication')
            self.assertEqual(converted.alts, ('T' + reference.fetch('chr1', 200, 250).upper(),))
            self.assertEqual(converted.info['SVTYPE'], 'INS')
            self.assertEqual(converted.stop, 200)
            self.assertEqual(record.info['SVTYPE'], 'DUP')

    def test_large_duplication_not_materialized(self) -> None:
        header, reference = self.reference_fixture()
        with reference:
            record = header.new_record(contig='chr1', start=99, stop=1_000_101, alleles=('T', '<DUP:TANDEM>'))
            record.info['SVTYPE'] = 'DUP'
            record.info['SVLEN'] = 1_000_001
            self.assertEqual(prepare.resolve(record, reference), (None, 'sequence_resolution_limit_1Mb'))

    def test_breakend_star_and_filter_boundaries(self) -> None:
        header, reference = self.reference_fixture()
        header.filters.add('LowQual', None, None, 'low quality')
        with reference:
            record = header.new_record(contig='chr1', start=99, alleles=('T', 'T]chr1:200]'))
            self.assertIsNone(prepare.variant_size(record))
            self.assertEqual(prepare.resolve(record, reference), (None, 'breakend'))
            record.alleles = ('T', '*')
            self.assertIsNone(prepare.variant_size(record))
            record.filter.add('PASS')
            self.assertTrue(prepare.is_pass(record))
            record.filter.add('LowQual')
            self.assertFalse(prepare.is_pass(record))
            record.filter.clear()
            self.assertTrue(prepare.is_pass(record))

    def test_stratification_archive_rejects_escape_links_and_special_files(self) -> None:
        for name in ('/absolute', '../escape', 'GRCh38@all/../escape', 'other/file'):
            with self.assertRaises(ValueError):
                stratifications.check_member(tarfile.TarInfo(name))
        for kind in (tarfile.SYMTYPE, tarfile.LNKTYPE, tarfile.FIFOTYPE, tarfile.CHRTYPE):
            member = tarfile.TarInfo('GRCh38@all/unsafe')
            member.type = kind
            with self.assertRaises(ValueError):
                stratifications.check_member(member)
        stratifications.check_member(tarfile.TarInfo('GRCh38@all/nested/valid.bed.gz'))


class StratificationEntryPointTests(unittest.TestCase):
    def setUp(self) -> None:
        temporary: Path = ROOT / '.local/resource-migration/A/tmp'
        temporary.mkdir(parents=True, exist_ok=True)
        self.temporary = tempfile.TemporaryDirectory(dir=temporary)
        self.addCleanup(self.temporary.cleanup)
        self.directory: Path = Path(self.temporary.name)
        self.source: Path = ROOT / 'scripts/hg002_benchmarking/prepare_stratifications.py'
        self.destination: Path = self.directory / 'custom/extracted'
        self.manifest: Path = self.destination.parent / 'extracted.manifest.json'
        self.archive: Path = self.directory / 'fixture.tar.gz'
        with tarfile.open(self.archive, 'w:gz') as package:
            for name, content in (
                ('GRCh38@all/GRCh38-all-stratifications.tsv', b'region\tnested/region.bed\n'),
                ('GRCh38@all/nested/region.bed', b'chr1\t0\t10\n'),
            ):
                member = tarfile.TarInfo(name)
                member.size = len(content)
                package.addfile(member, io.BytesIO(content))
        self.environment: dict[str, str] = dict(
            os.environ, TMPDIR=str(temporary), TMP=str(temporary), TEMP=str(temporary),
        )

    def launch(self, *extra: str, fixture_metadata: bool = False) -> subprocess.CompletedProcess[str]:
        if fixture_metadata:
            # Keep the production parser, checks and main; only replace official archive metadata.
            program: str = (
                'import hashlib, importlib.util, pathlib, sys; '
                'spec=importlib.util.spec_from_file_location("fixture_extract", sys.argv[1]); '
                'module=importlib.util.module_from_spec(spec); spec.loader.exec_module(module); '
                'archive=pathlib.Path(sys.argv[2]); '
                'module.EXPECTED_SIZE=archive.stat().st_size; '
                'module.EXPECTED_MD5=hashlib.md5(archive.read_bytes()).hexdigest(); '
                'sys.argv=[sys.argv[1], *sys.argv[3:]]; module.main()'
            )
            command: list[str] = [sys.executable, '-I', '-c', program, str(self.source), str(self.archive)]
        else:
            command = [sys.executable, '-I', str(self.source)]
        return subprocess.run(
            [*command, '--archive', str(self.archive), '--destination', str(self.destination), *extra],
            cwd=ROOT, env=self.environment, capture_output=True, text=True,
        )

    def snapshot(self) -> dict[str, tuple[str, int]]:
        return {
            str(path.relative_to(self.directory)): (
                hashlib.sha256(path.read_bytes()).hexdigest(), path.stat().st_mtime_ns,
            )
            for path in self.directory.rglob('*') if path.is_file()
        }

    def test_real_cli_preserves_historical_manifest_before_any_archive_read(self) -> None:
        self.manifest.parent.mkdir(parents=True)
        retained: bytes = b'{"retained": "historical"}\n'
        self.manifest.write_bytes(retained)
        self.archive.unlink()
        before: dict = self.snapshot()
        result = self.launch()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('已有 manifest', result.stderr)
        self.assertIn('--destination', result.stderr)
        self.assertIn('--manifest', result.stderr)
        self.assertEqual(self.manifest.read_bytes(), retained)
        self.assertEqual(self.snapshot(), before)
        self.assertFalse(self.destination.exists())

    def test_explicit_manifest_is_also_protected(self) -> None:
        manifest: Path = self.directory / 'independent/historical.json'
        manifest.parent.mkdir()
        manifest.write_bytes(b'old manifest bytes\n')
        before: dict = self.snapshot()
        result = self.launch('--manifest', str(manifest))
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('已有 manifest', result.stderr)
        self.assertEqual(self.snapshot(), before)
        self.assertFalse(self.destination.exists())

    def test_tiny_archive_extracts_and_complete_directory_is_reused_read_only(self) -> None:
        result = self.launch(fixture_metadata=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        before: dict = self.snapshot()
        result = self.launch(fixture_metadata=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn('复用', result.stdout)
        self.assertEqual(self.snapshot(), before)
        self.assertEqual(json.loads(self.manifest.read_text())['stratification_count'], 1)

    def test_independent_new_manifest_preserves_old_default_manifest(self) -> None:
        self.manifest.parent.mkdir(parents=True)
        retained: bytes = b'old default manifest\n'
        self.manifest.write_bytes(retained)
        independent: Path = self.directory / 'new-manifests/fixture.json'
        result = self.launch('--manifest', str(independent), fixture_metadata=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.manifest.read_bytes(), retained)
        self.assertTrue(independent.is_file())
        before: dict = self.snapshot()
        result = self.launch('--manifest', str(independent), fixture_metadata=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertEqual(self.snapshot(), before)

    def test_incomplete_tree_cannot_be_reextracted_or_mutated(self) -> None:
        result = self.launch(fixture_metadata=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        (self.destination / 'GRCh38@all/nested/region.bed').unlink()
        before: dict = self.snapshot()
        result = self.launch(fixture_metadata=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('保留现有内容', result.stderr)
        self.assertEqual(self.snapshot(), before)


if __name__ == '__main__':
    unittest.main()
