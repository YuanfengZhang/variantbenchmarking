"""Keep generated machine-specific parameters separate from public templates."""

import argparse
import os
from pathlib import Path
from typing import Any

import yaml

ROOT: Path = Path(__file__).resolve().parents[2]
BASE: Path = ROOT / 'resources/hg002_benchmarking'


def parameter_directory() -> Path:
    selected: Path = Path(os.environ.get('HG002_PARAMS_DIR', '.local/hg002'))
    directory: Path = (ROOT / selected).resolve()
    if directory == BASE.resolve():
        raise ValueError(
            'Private parameters must not overwrite the public template directory'
        )
    return directory


def read_params(mode: str) -> dict[str, Any]:
    path: Path = parameter_directory() / f'{mode}.params.yaml'
    if not path.is_file():
        raise FileNotFoundError(f'Configure private parameters first: {path}')
    return yaml.safe_load(path.read_text())


def write_params(mode: str, params: dict[str, Any]) -> None:
    directory: Path = parameter_directory()
    directory.mkdir(parents=True, exist_ok=True)
    (directory / f'{mode}.params.yaml').write_text(
        yaml.safe_dump(params, sort_keys=False)
    )


OFFICIAL_STRATIFICATION_MODES: frozenset[str] = frozenset(
    {
        'small_pass',
        'small_all',
        'small_region_small_stratified',
    }
)


def validate_stratifications(params: dict[str, Any], *, required: bool = False) -> None:
    """Fail before task submission if configured stratifications are unavailable."""
    directory_value: Any = params.get('stratification_bed')
    tsv_value: Any = params.get('stratification_tsv')
    if bool(directory_value) != bool(tsv_value):
        raise ValueError('stratification_bed 与 stratification_tsv 必须成对设置')
    if not directory_value:
        if required:
            raise FileNotFoundError(
                '分层资源未安装：必须显式配置 stratification_bed 和 stratification_tsv'
            )
        return
    directory: Path = (ROOT / str(directory_value)).resolve()
    tsv: Path = (ROOT / str(tsv_value)).resolve()
    if not directory.is_dir() or not tsv.is_file():
        raise FileNotFoundError(f'分层资源未安装：目录={directory}；TSV={tsv}')
    labels: set[str] = set()
    for number, line in enumerate(tsv.read_text().splitlines(), 1):
        if not line:
            continue
        fields: list[str] = line.split('\t')
        if len(fields) != 2 or not all(fields) or fields[0] in labels:
            raise ValueError(f'分层 TSV 格式或 ID 错误：{tsv}:{number}')
        labels.add(fields[0])
        relative: Path = Path(fields[1])
        bed: Path = (directory / relative).resolve()
        if (
            relative.is_absolute()
            or not bed.is_relative_to(directory)
            or not bed.is_file()
        ):
            raise FileNotFoundError(
                f'分层资源未安装或 BED 越界：{tsv}:{number}: {fields[1]}'
            )
    if not labels:
        raise ValueError(f'分层 TSV 为空：{tsv}')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--check-mode', required=True)
    args = parser.parse_args()
    validate_stratifications(
        read_params(args.check_mode),
        required=args.check_mode in OFFICIAL_STRATIFICATION_MODES,
    )


if __name__ == '__main__':
    main()
