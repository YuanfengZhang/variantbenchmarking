#!/usr/bin/env python3
"""Merge PHAB records in header-contig and position order without rewriting fields."""

import glob
import gzip
import sqlite3
import sys
from contextlib import closing
from pathlib import Path
from tempfile import TemporaryDirectory

import pysam


def merge(parts: list[str], output: str) -> None:
    with pysam.VariantFile(parts[0]) as first:
        ranks: dict[bytes, int] = {name.encode(): i for i, name in enumerate(first.header.contigs)}
    # Stage the sort beside the output. The ordinal preserves duplicates and tie order.
    count: int = 0
    header: list[bytes] = []
    with (
        TemporaryDirectory(dir=Path(output).parent) as scratch,
        closing(sqlite3.connect(Path(scratch) / 'records.sqlite')) as db,
    ):
        db.execute(
            'CREATE TABLE records (rank INTEGER, pos INTEGER, ordinal INTEGER, line BLOB, '
            'PRIMARY KEY(rank,pos,ordinal)) WITHOUT ROWID'
        )
        for i, part in enumerate(parts):
            with gzip.open(part, 'rb') as stream:
                part_header: list[bytes] = []
                for line in stream:
                    part_header.append(line)
                    if line.startswith(b'#CHROM\t'):
                        break
                else:
                    raise ValueError(f'Missing VCF column header in {part}')
                if i == 0:
                    header = part_header
                elif part_header != header:
                    raise ValueError(f'Incompatible PHAB headers in {part} and {parts[0]}')
                for line in stream:
                    chrom, pos, _ = line.split(b'\t', 2)
                    db.execute('INSERT INTO records VALUES (?,?,?,?)', (ranks[chrom], int(pos), count, line))
                    count += 1
        with pysam.BGZFile(output, 'wb') as dest:
            for line in header:
                dest.write(line)
            for (line,) in db.execute('SELECT line FROM records ORDER BY rank,pos,ordinal'):
                dest.write(line)
    pysam.tabix_index(output, preset='vcf', force=True)
    print(f'merge_phab_parts: {len(parts)} parts, {count} records -> {output}')


def main() -> None:
    pattern: str = sys.argv[1] if len(sys.argv) > 1 else 'out-phab-part.*.vcf.gz'
    output: str = sys.argv[2] if len(sys.argv) > 2 else 'phab.vcf.gz'
    parts: list[str] = sorted(glob.glob(pattern))
    if not parts:
        sys.exit(f'merge_phab_parts: no files match {pattern}')
    merge(parts, output)


if __name__ == '__main__':
    main()
