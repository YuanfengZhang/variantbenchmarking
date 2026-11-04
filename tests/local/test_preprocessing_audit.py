"""排序审计本身的正反例，避免仅凭产物存在判断记录守恒。"""

import importlib.util
from pathlib import Path
import tempfile
from types import ModuleType
import unittest

import pysam

ROOT: Path = Path(__file__).resolve().parents[2]
SPEC = importlib.util.spec_from_file_location('audit_preprocessing', ROOT / 'scripts/hg002_benchmarking/audit_preprocessing.py')
audit: ModuleType = importlib.util.module_from_spec(SPEC)
SPEC.loader.exec_module(audit)
HEADER: str = ('##fileformat=VCFv4.2\n##contig=<ID=chr1,length=10000>\n'
               '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
               '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tHG002\n')


class PreprocessingAuditTests(unittest.TestCase):
    def setUp(self) -> None:
        (ROOT / 'resources/hg002_benchmarking/tmp').mkdir(parents=True, exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=ROOT / 'resources/hg002_benchmarking/tmp')
        self.directory: Path = Path(self.tmp.name)

    def tearDown(self) -> None:
        self.tmp.cleanup()

    def vcf(self, name: str, positions: list[int], indexed: bool = False) -> Path:
        path: Path = self.directory / f'{name}.vcf.gz'
        with pysam.BGZFile(str(path), 'w') as handle:
            handle.write(HEADER.encode())
            for position in positions:
                handle.write(f'chr1\t{position}\t.\tA\tC\t60\tPASS\t.\tGT\t0/1\n'.encode())
        if indexed:
            pysam.tabix_index(str(path), preset='vcf', force=True)
        return path

    def test_reordering_preserves_multiset_not_ordered_hash(self) -> None:
        before: dict = audit.signature(self.vcf('before', [2000, 1]), require_sorted=False)
        after: dict = audit.signature(self.vcf('after', [1, 2000], indexed=True), require_sorted=True)
        self.assertEqual(before['records'], after['records'])
        self.assertEqual(before['record_multiset_sha256_sum_mod_2_256'], after['record_multiset_sha256_sum_mod_2_256'])
        self.assertNotEqual(before['ordered_record_sha256'], after['ordered_record_sha256'])
        self.assertTrue(after['sorted_and_tbi_readable'])

    def test_changed_or_missing_records_change_signature(self) -> None:
        original: dict = audit.signature(self.vcf('original', [1, 2]), require_sorted=False)
        mutated: dict = audit.signature(self.vcf('mutated', [1, 3]), require_sorted=False)
        missing: dict = audit.signature(self.vcf('missing', [1]), require_sorted=False)
        self.assertNotEqual(original['record_multiset_sha256_sum_mod_2_256'], mutated['record_multiset_sha256_sum_mod_2_256'])
        self.assertNotEqual(original['records'], missing['records'])

    def test_unsorted_output_rejected(self) -> None:
        with self.assertRaisesRegex(ValueError, '输出无序'):
            audit.signature(self.vcf('unsorted', [2000, 1]), require_sorted=True)

    def test_missing_index_rejected(self) -> None:
        with self.assertRaises(FileNotFoundError):
            audit.signature(self.vcf('noindex', [1]), require_sorted=True)


if __name__ == '__main__':
    unittest.main()
