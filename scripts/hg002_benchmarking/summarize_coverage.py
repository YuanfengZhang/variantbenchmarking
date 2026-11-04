#!/usr/bin/env python
"""汇总 Manta 逐条覆盖审计；不计算或替代任何 benchmark 指标。"""

from collections import Counter
import csv
import json
from pathlib import Path
from typing import Any

import pysam

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
OUT: Path = BASE / 'derived'


def main() -> None:
    manifest: dict[str, Any] = json.loads((OUT / 'manifest.json').read_text())
    with (OUT / 'manta.coverage.tsv').open() as handle:
        rows: list[dict[str, str]] = list(csv.DictReader(handle, delimiter='\t'))
    tools: dict[str, Any] = {}
    for tool in ('bench', 'refine', 'wittyer', 'svanalyzer', 'bndeval'):
        selected: list[dict[str, str]] = [row for row in rows if row[tool] == '1']
        tools[tool] = {
            'eligible_records_before_bed_and_genotype_filter': len(selected),
            'bed_start_records': sum(row['bed_start'] == '1' for row in selected),
            'bed_span_records': sum(row['bed_span'] == '1' for row in selected),
            'types': dict(Counter(row['type'] for row in selected)),
            'resolution': dict(Counter(row['resolution'] for row in selected)),
        }
    native_bnds: dict[str, Any] = {}
    genotypes: Counter[str] = Counter()
    source: Path = Path(manifest['signature']['inputs']['sv_query']['path'])
    with pysam.VariantFile(str(source)) as handle:
        for record in handle:
            genotype: tuple[int | None, ...] = record.samples[0].get('GT', ())
            genotypes['/'.join('.' if allele is None else str(allele) for allele in genotype)] += 1
            if any('[' in alt or ']' in alt for alt in record.alts or ()):
                native_bnds[record.id] = record.copy()
    pairs: set[tuple[str, ...]] = set()
    missing: list[str] = []
    events: set[str] = set()
    for record_id, record in native_bnds.items():
        mates: Any = record.info.get('MATEID', ())
        if isinstance(mates, str):
            mates = (mates,)
        if not mates or any(mate not in native_bnds for mate in mates):
            missing.append(record_id)
        pairs.add(tuple(sorted({record_id, *mates})))
        event: Any = record.info.get('EVENT')
        if event:
            events.add(str(event))
    result: dict[str, Any] = {
        'source_manifest': str(OUT / 'manifest.json'),
        'native_records': len(rows),
        'genotypes': dict(genotypes),
        'native_bnd_records': len(native_bnds),
        'native_bnd_mate_groups': len(pairs),
        'native_bnd_event_tags': len(events),
        'native_bnd_missing_mate_ids': missing,
        'resolution_all_filters': dict(Counter(row['resolution'] for row in rows)),
        'exclusion_reasons_nonexclusive': dict(Counter(reason for row in rows for reason in row['exclusion'].split(';') if reason)),
        'tools': tools,
        'notes': [
            '资格计数不是工具实际评分分母；预处理还会移除缺失或参考基因型，各工具 BED 边界规则不同。',
            'bench/refine 的已知长度小变异上下文仍写入 VCF，工具通过 50 bp 双端阈值控制统计。',
            'BND 记录、mate group、EVENT 数不等同于评分的 breakend 数，也不等同于完整 SV 事件数。',
            '符号型记录超过 1 Mb 不解析为序列，仍可进入已知长度的结构比较子集。',
        ],
    }
    target: Path = OUT / 'coverage_summary.json'
    target.write_text(json.dumps(result, indent=2, ensure_ascii=False) + '\n')
    print(json.dumps(result, indent=2, ensure_ascii=False))


if __name__ == '__main__':
    main()
