#!/usr/bin/env python
"""校验并安全解压官方 GIAB GRCh38 v3.6 全量分层包；不执行归档内容。"""

import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import tarfile
from typing import Any

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/giab_stratifications'
ARCHIVE_NAME: str = 'genome-stratifications-GRCh38@all.tar.gz'
EXPECTED_MD5: str = 'f6b0666987b01aec08e9f5fa17707b10'
EXPECTED_SIZE: int = 1_384_175_704
URL: str = f'https://ftp-trace.ncbi.nlm.nih.gov/ReferenceSamples/giab/release/genome-stratifications/v3.6/{ARCHIVE_NAME}'


def check_member(member: tarfile.TarInfo) -> None:
    path: PurePosixPath = PurePosixPath(member.name)
    if path.is_absolute() or '..' in path.parts or not path.parts or path.parts[0] != 'GRCh38@all':
        raise ValueError(f'归档路径越界：{member.name}')
    if not (member.isfile() or member.isdir()):
        raise ValueError(f'拒绝链接或特殊文件：{member.name}')


def read_strata(destination: Path) -> dict[str, str]:
    root: Path = destination / 'GRCh38@all'
    tsv: Path = root / 'GRCh38-all-stratifications.tsv'
    strata: dict[str, str] = {}
    for number, line in enumerate(tsv.read_text().splitlines(), 1):
        if not line:
            continue
        fields: list[str] = line.split('\t')
        if len(fields) != 2 or not fields[0] or not fields[1] or fields[0] in strata:
            raise ValueError(f'分层 TSV 格式或 ID 错误：{tsv}:{number}')
        label, relative = fields
        path: Path = (root / relative).resolve()
        if Path(relative).is_absolute() or not path.is_relative_to(root) or not path.is_file():
            raise ValueError(f'分层 BED 缺失或越界：{relative}')
        strata[label] = relative
    if not strata:
        raise ValueError(f'分层 TSV 为空：{tsv}')
    return strata


def reusable_tree(destination: Path, previous: dict[str, Any], archive_sha256: str) -> bool:
    files: dict[str, int] = previous.get('files', {})
    if previous.get('archive_sha256') != archive_sha256 or not files:
        return False
    for name, size in files.items():
        path: Path = (destination / name).resolve()
        if not path.is_relative_to(destination) or not path.is_file() or path.stat().st_size != size:
            return False
    try:
        strata: dict[str, str] = read_strata(destination)
    except (OSError, ValueError):
        return False
    return strata == previous.get('strata') and len(strata) == previous.get('stratification_count')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, default=BASE / 'download_v3.6' / ARCHIVE_NAME)
    parser.add_argument('--destination', type=Path, default=BASE / 'extract_v3.6')
    parser.add_argument('--manifest', type=Path, help='Independent manifest path; defaults beside destination')
    args = parser.parse_args()
    archive: Path = args.archive.resolve()
    destination: Path = args.destination.resolve()
    manifest_path: Path = (
        args.manifest.resolve() if args.manifest else destination.parent / f'{destination.name}.manifest.json'
    )
    if manifest_path.exists() and not destination.exists():
        raise FileExistsError(
            f'已有 manifest 但提取目录缺失；拒绝覆盖历史清单：{manifest_path}；'
            '请选择新的 --destination 或独立 --manifest 清单位置'
        )
    if archive.stat().st_size != EXPECTED_SIZE:
        raise ValueError(f'归档大小不符或尚未下载完成：{archive.stat().st_size} != {EXPECTED_SIZE}')
    md5 = hashlib.md5()
    sha256 = hashlib.sha256()
    with archive.open('rb') as handle:
        for block in iter(lambda: handle.read(8 * 1024 * 1024), b''):
            md5.update(block)
            sha256.update(block)
    if md5.hexdigest() != EXPECTED_MD5:
        raise ValueError(f'官方 MD5 校验失败：{md5.hexdigest()}')
    if destination.exists():
        if manifest_path.is_file():
            previous: dict[str, Any] = json.loads(manifest_path.read_text())
            if reusable_tree(destination, previous, sha256.hexdigest()):
                print(f'校验和一致，复用：{destination}', flush=True)
                return
        raise FileExistsError(f'解压目标必须为新空目录；保留现有内容：{destination}')
    with tarfile.open(archive, 'r:gz') as package:
        members: list[tarfile.TarInfo] = package.getmembers()
        names: set[str] = set()
        for member in members:
            check_member(member)
            name: str = str(PurePosixPath(member.name))
            if name in names:
                raise ValueError(f'归档含重复路径：{name}')
            names.add(name)
        destination.mkdir(parents=True, exist_ok=False)
        package.extractall(destination, members=members, filter='data')
    root: Path = destination / 'GRCh38@all'
    tsv: Path = root / 'GRCh38-all-stratifications.tsv'
    strata: dict[str, str] = read_strata(destination)
    result: dict[str, Any] = {
        'source_url': URL, 'archive': str(archive), 'archive_size': EXPECTED_SIZE,
        'official_md5': EXPECTED_MD5, 'archive_sha256': sha256.hexdigest(),
        'extraction_directory': str(destination), 'stratification_tsv': str(tsv),
        'stratification_count': len(strata), 'strata': strata,
        'files': {member.name: member.size for member in members if member.isfile()},
        'safety': '已拒绝绝对路径、父目录逃逸、链接、特殊文件和重复成员；仅解压未执行。',
    }
    manifest_path.parent.mkdir(parents=True, exist_ok=True)
    manifest_path.write_text(json.dumps(result, indent=2, ensure_ascii=False) + '\n')
    print(f'官方 MD5 通过；SHA256={sha256.hexdigest()}；分层数={len(strata)}；清单={manifest_path}', flush=True)


if __name__ == '__main__':
    main()
