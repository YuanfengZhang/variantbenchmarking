"""使用真实 Nextflow 入口检验本地参考优先级和缺失文件错误，不执行计算任务。"""

import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import yaml

ROOT: Path = Path(__file__).resolve().parents[2]
NEXTFLOW: Path = Path(os.environ.get('NEXTFLOW_CMD') or shutil.which('nextflow') or 'nextflow')


class LocalReferenceTests(unittest.TestCase):
    def setUp(self) -> None:
        work_root: Path = ROOT / '.work'
        work_root.mkdir(exist_ok=True)
        self.tmp = tempfile.TemporaryDirectory(dir=work_root)
        self.directory: Path = Path(self.tmp.name)
        self.addCleanup(self.tmp.cleanup)
        fasta: Path = self.directory / 'reference.fa'
        fasta.write_text('>chr1\nACGT\n')
        fai: Path = self.directory / 'reference.fa.fai'
        fai.write_text('chr1\t4\t6\t4\t5\n')
        vcf: Path = self.directory / 'variants.vcf'
        vcf.write_text(
            '##fileformat=VCFv4.2\n'
            '##contig=<ID=chr1,length=4>\n'
            '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n'
            '#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n'
            'chr1\t2\t.\tC\tT\t60\tPASS\t.\tGT\t0/1\n'
        )
        samplesheet: Path = self.directory / 'samplesheet.csv'
        samplesheet.write_text(f'id,test_vcf,caller\nSAMPLE,{vcf},gatk\n')
        self.params: dict = {
            'input': str(samplesheet),
            'outdir': str(self.directory / 'output'),
            'analysis': 'germline',
            'variant_type': 'small',
            'method': 'happy,rtgtools',
            'truth_id': 'TRUTH',
            'truth_vcf': str(vcf),
            'fasta': str(fasta),
            'fai': str(fai),
            'genome': None,
            'igenomes_ignore': True,
            'custom_config_base': None,
            'monochrome_logs': True,
        }
        (self.directory / 'tmp').mkdir()
        (self.directory / 'java_tmp').mkdir()

    def run_preview(self, config: str = '', profile: str = 'local,docker') -> subprocess.CompletedProcess[str]:
        params_file: Path = self.directory / 'params.yaml'
        params_file.write_text(yaml.safe_dump(self.params))
        config_file: Path = self.directory / 'fixture.config'
        config_file.write_text(config)
        environment: dict[str, str] = dict(os.environ)
        environment.update(NXF_VER='26.04.6', NXF_OFFLINE='true', NXF_ANSI_LOG='false',
                           TMPDIR=str(self.directory / 'tmp'), TMP=str(self.directory / 'tmp'), TEMP=str(self.directory / 'tmp'))
        environment['PATH'] = f'{NEXTFLOW.parent}:{environment["PATH"]}'
        environment['JAVA_TOOL_OPTIONS'] = f'-Djava.io.tmpdir={self.directory / "java_tmp"}'
        return subprocess.run(
            [str(NEXTFLOW), '-log', str(self.directory / 'nextflow.log'), 'run', str(ROOT / 'main.nf'),
             '-profile', profile, '-c', str(config_file), '-params-file', str(params_file),
             '-work-dir', str(self.directory / 'work'), '-preview', '-ansi-log', 'false'],
            cwd=ROOT, env=environment, text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
        )

    def load_dumped_params(self, stdout: str) -> dict:
        dumped: list[Path] = list((self.directory / 'output/pipeline_info').glob('params*.json'))
        self.assertTrue(dumped, stdout)
        return json.loads(dumped[0].read_text())

    def test_genome_preset_resolves_fasta_and_fai_before_schema_validation(self) -> None:
        fasta: Path = self.directory / 'local-reference.fa'
        fasta.write_text('>chr1\nACGT\n')
        fai: Path = self.directory / 'local-reference.fa.fai'
        fai.write_text('chr1\t4\t6\t4\t5\n')
        dictionary: Path = self.directory / 'local-reference.dict'
        dictionary.write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\n')
        self.params.pop('fasta')
        self.params.pop('fai')
        self.params.update(
            genome='LOCAL_TEST',
            igenomes_ignore=False,
        )

        config: str = f"params.genomes = [LOCAL_TEST: [fasta: '{fasta}', fai: '{fai}', dict: '{dictionary}']]\n"
        result = self.run_preview(config, profile='test,docker')

        self.assertEqual(result.returncode, 0, result.stdout)
        values: dict = self.load_dumped_params(result.stdout)
        self.assertEqual(values['fasta'], str(fasta))
        self.assertEqual(values['fai'], str(fai))
        self.assertEqual(values['dictionary'], str(dictionary))

    def test_explicit_reference_and_dictionary_override_genome_preset(self) -> None:
        dictionary: Path = self.directory / 'reference.dict'
        dictionary.write_text('@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:4\n')
        self.params.update(genome='GRCh38', dictionary=str(dictionary))
        result = self.run_preview("params.genomes = [GRCh38: [fasta: '/missing/preset.fa', fai: '/missing/preset.fa.fai', dict: '/missing/preset.dict']]\n")
        self.assertEqual(result.returncode, 0, result.stdout)
        self.assertNotIn('Downloading plugin', result.stdout)
        self.assertIn(str(dictionary), result.stdout)
        values: dict = self.load_dumped_params(result.stdout)
        self.assertEqual(values['fasta'], self.params['fasta'])
        self.assertEqual(values['fai'], self.params['fai'])
        self.assertEqual(values['dictionary'], str(dictionary))
        self.assertTrue(values['igenomes_ignore'])
        self.assertIsNone(values['igenomes_base'])
        self.assertIsNone(values['custom_config_base'])

    def test_missing_fasta_rejected(self) -> None:
        self.params['fasta'] = str(self.directory / 'missing.fa')
        result = self.run_preview()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn('missing.fa', result.stdout)
        self.assertNotIn('Downloading plugin', result.stdout)

    def test_missing_fai_rejected(self) -> None:
        self.params['fai'] = str(self.directory / 'missing.fa.fai')
        result = self.run_preview()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn('missing.fa.fai', result.stdout)

    def test_omitted_reference_parameters_rejected(self) -> None:
        self.params.pop('fasta')
        self.params.pop('fai')
        result = self.run_preview()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn('Missing required parameter(s): fasta, fai', result.stdout)

    def test_missing_reference_parameters_rejected(self) -> None:
        self.params.update(fasta=None, fai=None)
        result = self.run_preview()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn('Missing required parameter(s): fasta, fai', result.stdout)

    def test_custom_reference_check_without_schema_validation(self) -> None:
        self.params.update(fasta=None, fai=None, validate_params=False)
        result = self.run_preview()
        self.assertNotEqual(result.returncode, 0, result.stdout)
        self.assertIn('请提供本地 --fasta', result.stdout)


if __name__ == '__main__':
    unittest.main()
