#!/usr/bin/env python3
"""Keep native buffered region components intact in CPU-independent PHAB chunks."""

import argparse
import hashlib
import json
import shlex
from pathlib import Path


def split_regions(bed: Path, directory: Path, extra_args: str = '') -> None:
    tokens: list[str] = shlex.split(extra_args)
    buffer: int = 100
    # PHAB exposes only a long --buffer option; honor repeated values like argparse.
    supplied: list[int] = []
    for i, token in enumerate(tokens):
        if token == '--buffer':
            supplied.append(int(tokens[i + 1]))
        elif token.startswith('--buffer='):
            supplied.append(int(token.split('=', 1)[1]))
        elif token.startswith('--b'):
            raise ValueError('Use the full --buffer option name')
    if len(supplied) > 1:
        raise ValueError('Repeated --buffer is ambiguous')
    if supplied:
        buffer = supplied[0]
    rows: list[tuple[str, int, int, int, bytes]] = []
    for ordinal, line in enumerate(bed.read_bytes().splitlines(keepends=True)):
        chrom, start, end, *_ = line.decode().strip().split('\t')
        rows.append((chrom, int(start), int(end), ordinal, line if line.endswith(b'\n') else line + b'\n'))
    rows.sort(key=lambda r: (r[0], max(0, r[1] - buffer), r[2] + buffer, r[3]))
    groups: list[list[tuple]] = []
    chrom: str | None = None
    stop: int = -1
    for row in rows:
        c, start, end, _, _ = row
        left, right = max(0, start - buffer), end + buffer
        # Native IntervalTree rejects null intervals and merges strict overlaps only.
        if right <= left:
            raise ValueError(f'Invalid buffered interval: {c}:{left}-{right}')
        if c != chrom or left >= stop:
            groups.append([])
            chrom, stop = c, right
        else:
            stop = max(stop, right)
        groups[-1].append(row)
    manifest: dict = {
        'buffer': buffer,
        'target_components': 100,
        'input_rows': len(rows),
        'input_sha256': hashlib.sha256(bed.read_bytes()).hexdigest(),
        'chunks': [],
    }
    for offset in range(0, len(groups), 100):
        chunk: list = groups[offset : offset + 100]
        name: str = f'phab-part.{offset // 100:08d}.bed'
        content: bytes = b''.join(row[4] for group in chunk for row in group)
        (directory / name).write_bytes(content)
        manifest['chunks'].append(
            {
                'path': name,
                'components': len(chunk),
                'rows': sum(map(len, chunk)),
                'sha256': hashlib.sha256(content).hexdigest(),
            }
        )
    (directory / 'phab-chunks.json').write_text(json.dumps(manifest, indent=2) + '\n')


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('bed', type=Path)
    parser.add_argument('--args-file', type=Path, required=True)
    args = parser.parse_args()
    split_regions(args.bed, Path.cwd(), args.args_file.read_text())


if __name__ == '__main__':
    main()
