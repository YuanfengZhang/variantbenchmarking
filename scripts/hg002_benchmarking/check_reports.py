#!/usr/bin/env python
"""检查报告静态资源、PNG 完整性及执行文档；不冒充浏览器视觉验收。"""

import argparse
from html.parser import HTMLParser
import json
from pathlib import Path
from typing import Any
from urllib.parse import unquote, urlsplit

from PIL import Image

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'
OUTPUT: Path = ROOT / 'output/HG002_GIABv5q_20261022'
MODES: tuple[str, ...] = ('small_pass', 'small_all', 'sv_bench', 'sv_refine', 'sv_wittyer', 'sv_svanalyzer', 'sv_bnd')


class ResourceParser(HTMLParser):
    def __init__(self) -> None:
        super().__init__()
        self.references: list[str] = []

    def handle_starttag(self, tag: str, attrs: list[tuple[str, str | None]]) -> None:
        for key, value in attrs:
            if value and ((tag in ('script', 'img', 'iframe') and key == 'src') or (tag == 'link' and key == 'href')):
                self.references.append(value)


def check_html(path: Path) -> dict[str, Any]:
    text: str = path.read_text()
    if not text.strip() or '<html' not in text.lower():
        raise ValueError(f'不是完整 HTML：{path}')
    parser = ResourceParser()
    parser.feed(text)
    external: list[str] = []
    for value in parser.references:
        url = urlsplit(value)
        if url.scheme in ('http', 'https') or url.netloc:
            external.append(value)
        elif not url.scheme and url.path:
            target: Path = path.parent / unquote(url.path)
            if not target.is_file():
                raise FileNotFoundError(f'HTML 本地资源缺失：{path}: {value}')
    return {'file': str(path), 'size': path.stat().st_size, 'references_checked': len(parser.references),
            'external_references_not_fetched': external}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--modes', nargs='+', choices=MODES, default=list(MODES))
    args = parser.parse_args()
    result: dict[str, Any] = {'modes': {}, 'browser_visual_check': {
        'status': 'blocked',
        'reason': 'Chrome 150/140 及系统 Chrome 启动失败；直接诊断见 SIGTRAP，根因未确认。未禁用 sandbox，未获得浏览器截图。',
        'logs': ['logs/chrome_diagnostic.log', 'logs/chrome_system_diagnostic.log', 'logs/chrome_strace.log'],
    }}
    for mode in args.modes:
        kind: str = 'small' if mode in ('small_pass', 'small_all') else 'structural'
        directory: Path = OUTPUT / mode / kind
        multiqc: dict[str, Any] = check_html(directory / 'multiqc/multiqc_report.html')
        datavzrd: list[dict[str, Any]] = []
        for table in sorted((directory / 'summary/tables').iterdir()):
            if table.is_dir():
                root: Path = directory / 'summary/datavzrd' / table.name
                pages: list[Path] = sorted(root.rglob('*.html'))
                if not pages:
                    raise FileNotFoundError(f'缺少 datavzrd 报告：{root}')
                datavzrd.extend(check_html(page) for page in pages)
        plots: list[dict[str, Any]] = []
        for path in sorted((directory / 'summary/plots').rglob('*.png')):
            with Image.open(path) as image:
                size: tuple[int, int] = image.size
                image.verify()
            if min(size) < 10:
                raise ValueError(f'PNG 尺寸异常：{path}')
            plots.append({'file': str(path), 'pixels': size})
        if not plots:
            raise FileNotFoundError(f'缺少图表：{mode}')
        info: Path = OUTPUT / mode / 'pipeline_info'
        expected: dict[str, str] = {'execution_report': 'execution_report_*.html',
                                  'timeline': 'execution_timeline_*.html', 'trace': 'execution_trace_*.txt',
                                  'dag': 'pipeline_dag_*.html', 'provenance': 'manifest_*.bco.json'}
        execution: dict[str, str] = {}
        for label, pattern in expected.items():
            files: list[Path] = sorted(info.glob(pattern))
            if not files or not files[-1].stat().st_size:
                raise FileNotFoundError(f'缺少执行产物：{mode}/{label}')
            execution[label] = str(files[-1])
        json.loads(Path(execution['provenance']).read_text())
        result['modes'][mode] = {'multiqc': multiqc, 'datavzrd_pages': datavzrd, 'plots': plots,
                                'execution_documents': execution, 'static_checks_passed': True}
    target: Path = BASE / 'derived/report_checks.json'
    target.write_text(json.dumps(result, ensure_ascii=False, indent=2) + '\n')
    print(f'静态报告检查通过：{len(args.modes)} 个分析；浏览器视觉检查仍受阻；{target}', flush=True)


if __name__ == '__main__':
    main()
