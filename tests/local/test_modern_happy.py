"""检查 Docker 发布镜像配置及版本标识契约。"""

from pathlib import Path
import unittest

ROOT: Path = Path(__file__).resolve().parents[2]


class ModernHappyConfigTests(unittest.TestCase):
    def test_release_image_and_pull_allowed(self) -> None:
        text: str = (ROOT / 'conf/modern_happy.config').read_text()
        self.assertIn("withName: 'HAPPY_(HAPPY|PREPY)'", text)
        self.assertIn('ghcr.io/yuanfengzhang/hap.py:v0.3.16-alpha', text)
        self.assertNotIn('--pull=never', text)
        self.assertIn("ext.happy_version = 'v0.3.16-alpha'", text)
        self.assertIn("includeConfig 'conf/modern_happy.config'", (ROOT / 'nextflow.config').read_text())
        self.assertNotIn('--network=none', text)

    def test_version_override_preserves_default(self) -> None:
        for module in ('happy', 'prepy'):
            with self.subTest(module=module):
                text: str = (ROOT / f'modules/nf-core/happy/{module}/main.nf').read_text()
                self.assertIn("val(task.ext.happy_version ?: '0.3.15')", text)

    def test_optional_prepy_survives_upstream_merge(self) -> None:
        text: str = (ROOT / 'subworkflows/local/happy_benchmark/main.nf').read_text()
        self.assertIn('params.preprocess.contains("prepy")', text)
        self.assertIn('test_ch = HAPPY_PREPY.out.preprocessed_vcf', text)
        self.assertIn('_regionsbed ?: prepy_regions', text)
        self.assertTrue((ROOT / 'modules/nf-core/happy/prepy/environment.yml').is_file())
        self.assertIn('stratified_reports', text)

    def test_truth_and_query_tp_channels_are_not_swapped(self) -> None:
        text: str = (ROOT / 'subworkflows/local/happy_benchmark/main.nf').read_text()
        truth: str = text.split('BCFTOOLS_FILTER_TRUTH_TP.out.vcf', 1)[1].split('BCFTOOLS_FILTER_TRUTH_FN(', 1)[0]
        query: str = text.split('BCFTOOLS_FILTER_QUERY_TP.out.vcf', 1)[1].split('BCFTOOLS_FILTER_QUERY_FP(', 1)[0]
        self.assertIn('[tag: "TP_base"]', truth)
        self.assertIn('.set { vcf_tp_base }', truth)
        self.assertIn('[tag: "TP_comp"]', query)
        self.assertIn('.set { vcf_tp_comp }', query)

    def test_upstream_high_conf_region_semantics_preserved(self) -> None:
        text: str = (ROOT / 'modules/nf-core/happy/happy/main.nf').read_text()
        self.assertIn('regions_bed ? "-R ${regions_bed}"', text)
        self.assertIn('--false-positives ${false_positives_bed}', text)
        self.assertIn('export RTG_MEM=', text)
        self.assertIn('stratification.local.tsv', text)


if __name__ == '__main__':
    unittest.main()
