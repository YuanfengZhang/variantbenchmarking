#!/usr/bin/env python3
"""Export independent benchmark decisions; never infer a decision from absence."""

import csv
import inspect
import fcntl
import os
from concurrent.futures import ProcessPoolExecutor
import multiprocessing
import resource
from contextlib import ExitStack
import time
import gzip
import shutil
import tempfile
from contextlib import closing, contextmanager
import hashlib
import itertools
from functools import lru_cache
import json
import re
import sqlite3
import sys
from collections import Counter, OrderedDict
from pathlib import Path
from typing import Iterator
from urllib.parse import quote

import pysam
import pysam.bcftools

Allele = tuple[str, int, str, str]


def pack(*values: object) -> str:
    return '|'.join(quote(str(v), safe='') for v in values)


def equivalent_key(a: Allele, ref: pysam.FastaFile) -> str | None:
    chrom, pos, r, alt = a
    if not re.fullmatch('[ACGTacgt]+', r + alt):
        return None
    if ref.fetch(chrom, pos - 1, pos - 1 + len(r)).upper() != r.upper():
        raise ValueError(f'Reference mismatch: {chrom}:{pos} {r[:48]}')
    r, alt = r.upper(), alt.upper()
    while r and alt and r[-1] == alt[-1]:
        r, alt = r[:-1], alt[:-1]
    while r and alt and r[0] == alt[0]:
        r, alt, pos = r[1:], alt[1:], pos + 1
    if not r or not alt:
        seq = r or alt
        while seq and pos > 1 and ref.fetch(chrom, pos - 2, pos - 1).upper() == seq[-1]:
            seq, pos = seq[-1] + seq[:-1], pos - 1
        r, alt = (seq, '') if r else ('', seq)
    return pack(chrom, pos, r, alt)


@contextmanager
def native_vcf(path: str) -> Iterator[pysam.VariantFile]:
    try:
        stream = pysam.VariantFile(path)
    except NotImplementedError:
        # The legacy SUBTRACT_VCF writer emits ordinary gzip, not BGZF.
        with tempfile.NamedTemporaryFile(dir='.', suffix='.vcf') as plain:
            with gzip.open(path, 'rb') as compressed:
                shutil.copyfileobj(compressed, plain)
            plain.flush()
            with pysam.VariantFile(plain.name) as stream:
                yield stream
        return
    with stream:
        yield stream


def decisions(src: dict, with_signature: bool = False) -> Iterator[tuple]:
    kind = src['kind']
    if kind == 'features':
        with open(src['path'], newline='') as stream:
            reader = csv.DictReader(stream)
            required = {'tag', 'CHROM', 'POS', 'REF', 'ALT', 'REF.truth', 'ALT.truth'}
            missing = required - set(reader.fieldnames or ())
            if missing:
                raise ValueError(f'Invalid som.py CSV header in {src["path"]}: missing {sorted(missing)}')
            for ordinal, row in enumerate(reader, 1):
                status = row['tag']
                sides = [('query', ''), ('truth', '.truth')]
                emitted = False
                for side, suffix in sides:
                    if (status == 'FN' and side == 'query') or (status == 'FP' and side == 'truth'):
                        continue
                    ref, alts = row['REF' + suffix], row['ALT' + suffix]
                    if ref in ('', '.', 'NA') or alts in ('', '.', 'NA'):
                        continue
                    for i, alt in enumerate(alts.split(','), 1):
                        decision = (
                            (row['CHROM'], int(row['POS']), ref, alt),
                            side,
                            status,
                            ordinal,
                            i,
                            '.',
                            '',
                            None,
                            'csv',
                        )
                        yield decision + (None,) if with_signature else decision
                        emitted = True
                if not emitted:
                    raise ValueError(f'No allele for som.py tag {status!r} at CSV record {ordinal}')
        return
    with native_vcf(src['path']) as vcf:
        for ordinal, rec in enumerate(vcf, 1):
            if kind in ('BD', 'WIT'):
                scores = [(side, rec.samples[side.upper()].get(kind)) for side in ('truth', 'query')]
            else:
                side, label = kind.split('_', 1)
                status = (
                    rec.info.get('STATUS')
                    if label == 'STATUS'
                    else rec.samples[0].get('BD')
                    if label == 'BD'
                    else label
                )
                scores = [(side, status)]
            for side, status in scores:
                if status in (None, '.', ''):
                    continue  # Empty opposite-side sample, not a negative observation.
                called = None
                if kind in ('BD', 'WIT') or kind.endswith('_BD'):
                    sample = rec.samples[side.upper()] if kind in ('BD', 'WIT') else rec.samples[0]
                    gt = sample.get('GT') or ()
                    called = {idx for idx in gt if idx not in (0, None)} or None
                for i, alt in enumerate(rec.alts or (), 1):
                    if called is not None and i not in called:
                        continue
                    detail = ''
                    if alt.startswith('<') or '[' in alt or ']' in alt:
                        detail = pack(
                            rec.stop,
                            *(
                                rec.info[k] if k in rec.info else '.'
                                for k in ('SVTYPE', 'SVLEN', 'SVINSSEQ', 'SEQ', 'STRANDS', 'CHR2', 'END2', 'CT')
                            ),
                        )
                        unknown_insertion = alt.startswith('<INS') and not any(
                            k in rec.info for k in ('SVINSSEQ', 'SEQ')
                        )
                        unknown_span = alt.startswith('<') and not alt.startswith('<INS') and rec.stop <= rec.pos
                        if unknown_insertion or unknown_span:
                            detail += '|' + pack(src['name'], src['comparison'], ordinal, i)
                    decision = (
                        (rec.chrom, rec.pos, rec.ref, alt),
                        side,
                        str(status),
                        ordinal,
                        i,
                        rec.id or '.',
                        detail,
                        rec.stop,
                        'record' if len(rec.alts) > 1 else 'allele',
                    )
                    yield decision + (record_signature(rec, i),) if with_signature else decision


@lru_cache(maxsize=4096)
def file_digest(path: str) -> str:
    # Cache by resolved immutable staged input path, including aliases across comparisons.
    return _file_digest(str(Path(path).resolve()))


@lru_cache(maxsize=4096)
def _file_digest(path: str) -> str:
    h = hashlib.sha256()
    with open(path, 'rb') as f:
        for block in iter(lambda: f.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def record_signature(rec: pysam.VariantRecord, index: int) -> str:
    """Exact representation, including structural identity, never position alone."""
    return json.dumps(
        [
            rec.chrom,
            rec.pos,
            rec.ref,
            rec.alts[index - 1],
            rec.stop,
            {
                k: rec.info[k] if k in rec.info else None
                for k in ('SVTYPE', 'SVLEN', 'SVINSSEQ', 'SEQ', 'STRANDS', 'CHR2', 'END2', 'CT')
            },
        ],
        sort_keys=True,
        separators=(',', ':'),
    )


def filename_token(value: object) -> str:
    """Encode delimiters too, so different metadata cannot collapse into one name."""
    text = str(value) if value not in (None, '') else 'unknown'
    return (
        ''.join(
            chr(b) if chr(b).isascii() and (chr(b).isalnum() or chr(b) in '._') else f'%{b:02X}' for b in text.encode()
        )
        if text not in ('.', '..')
        else '%2E' * len(text)
    )


def input_reference(descriptor: dict) -> str:
    return descriptor.get('file_ref') or '/'.join(
        filename_token(descriptor.get(k, 'unknown')) for k in ('role', 'comparison', 'side', 'callset')
    ) + '/' + filename_token(descriptor.get('name') or Path(descriptor['path']).name)


def prepare_sources(manifest: list) -> None:
    """Publish immutable native bytes; use exactly the same names in INFO."""
    destinations: dict[str, str] = {}
    references: dict[str, tuple[str, str]] = {}
    for group in manifest:
        for descriptor in group.get('inputs', []):
            reference = input_reference(descriptor)
            identity = (
                descriptor.get('uri') or str(Path(descriptor['path']).resolve()),
                file_digest(descriptor['path']),
            )
            if reference in references and references[reference] != identity:
                raise ValueError(f'Ambiguous external input reference: {reference}')
            references[reference] = identity
            descriptor['file_ref'] = reference
        records = group['records']
        runinfo = [r for r in records if r['kind'] == 'runinfo']
        engine = None
        if runinfo:
            engine = json.loads(Path(runinfo[0]['path']).read_text()).get('final_args', {}).get('engine')
        evidence = [r for r in records if r['kind'] not in ('runinfo', 'index')]
        indexes = {r['name']: r for r in records if r['kind'] == 'index'}
        for src in evidence:
            if not src.get('date'):
                # Direct helper fixtures still use schema v2 with their real source basename.
                src['file_ref'] = src.get('name') or Path(src['path']).name
                continue
            tool = {'happy': 'hap.py', 'truvari': 'Truvari', 'wittyer': 'Wittyer', 'sompy': 'som.py'}.get(
                src['tool'], src['tool']
            )
            if src['tool'] == 'happy':
                src['engine'] = engine or 'unknown'
                tool += '_' + filename_token(src['engine'])
            kind = 'both' if src['kind'] in ('BD', 'WIT') else src['kind']
            extension = (
                '.features.csv'
                if src['kind'] == 'features'
                else '.vcf.gz'
                if src['name'].endswith('.vcf.gz')
                else '.vcf'
            )
            name = (
                '-'.join(
                    (
                        filename_token(src['query']),
                        filename_token(src['caller']),
                        tool,
                        'vs_' + filename_token(src['truth']),
                        filename_token(kind),
                        src['date'],
                    )
                )
                + extension
            )
            src['file_ref'] = name
            src['relative_path'] = str(Path(src['run_uuid']) / 'native' / name)
            pairs = [(Path(src['path']), Path(src['relative_path']))]
            index = indexes.get(src['name'] + '.tbi')
            if index:
                pairs.append((Path(index['path']), Path(str(src['relative_path']) + '.tbi')))
            for source, target in pairs:
                digest = file_digest(str(source))
                key = str(target)
                if key in destinations and destinations[key] != digest:
                    raise ValueError(f'Conflicting native evidence filename: {target}')
                destinations[key] = digest
                published = Path(src['publish_root']) / target
                if published.exists() and file_digest(str(published)) != digest:
                    raise ValueError(f'Refusing to overwrite different native evidence: {published}')
                target.parent.mkdir(parents=True, exist_ok=True)
                if target.exists():
                    if file_digest(str(target)) != digest:
                        raise ValueError(f'Conflicting native evidence: {target}')
                else:
                    shutil.copyfile(source, target)
        group['records'] = evidence


def provenance_index(db: sqlite3.Connection, group: dict, sources: list) -> None:
    db.execute('CREATE TABLE inputs(role,side,callset,signature,digest,ordinal,alt,rid,samples,file_ref)')
    for descriptor in group.get('inputs', []):
        digest = file_digest(descriptor['path'])
        sources.append(
            {k: v for k, v in descriptor.items() if k != 'path'}
            | {'sha256': digest, 'file_ref': input_reference(descriptor)}
        )
        file_ref = input_reference(descriptor)
        role, side, callset = descriptor['role'], descriptor.get('side', ''), str(descriptor['callset'])
        with native_vcf(descriptor['path']) as vcf:
            samples = pack(*vcf.header.samples) or '.'

            def input_rows() -> Iterator[tuple]:
                for ordinal, rec in enumerate(vcf, 1):
                    for index in range(1, len(rec.alts or ()) + 1):
                        yield (
                            role,
                            side,
                            callset,
                            record_signature(rec, index),
                            digest,
                            ordinal,
                            index,
                            rec.id or '.',
                            samples,
                            file_ref,
                        )

            db.executemany('INSERT INTO inputs VALUES(?,?,?,?,?,?,?,?,?,?)', input_rows())
    db.execute('CREATE INDEX input_lookup ON inputs(role,callset,signature)')


def original_member(db: sqlite3.Connection, src: dict, side: str, signature: str | None) -> str:
    callset = str(src[side])
    if signature is None:
        return pack('UNRESOLVED_NATIVE_REPRESENTATION', '.', '.', '.', '.', '.', '.')
    evaluated = db.execute(
        "SELECT file_ref,ordinal,alt,rid,samples FROM inputs WHERE role='evaluated' AND side=? AND callset=? "
        'AND signature=? LIMIT 2',
        (side, callset, signature),
    ).fetchall()
    original = db.execute(
        "SELECT file_ref,ordinal,alt,rid,samples FROM inputs WHERE role='original' AND callset=? AND "
        'signature=? LIMIT 2',
        (callset, signature),
    ).fetchall()
    if len(evaluated) != 1:
        return pack('UNRESOLVED_EVALUATED_MAPPING', '.', '.', '.', '.', '.', '.')
    ev = pack(*evaluated[0])
    if len(original) != 1:
        return pack('UNRESOLVED_ORIGINAL_MAPPING', '.', '.', '.', '.', '.', ev)
    digest, ordinal, index, rid, samples = original[0]
    return pack('EXACT_REPRESENTATION', digest, ordinal, index, rid, samples, ev)


def normalization_index(index: sqlite3.Connection, group: dict, reference: str) -> None:
    index.execute('CREATE TABLE norms(side,k,p,r,a,PRIMARY KEY(side,k,p,r,a)) WITHOUT ROWID')
    with pysam.FastaFile(reference) as ref:
        for descriptor in group['normalized']:
            with pysam.VariantFile(descriptor['path']) as vcf:

                def normalized_rows() -> Iterator[tuple]:
                    for rec in vcf:
                        for name, sample in rec.samples.items():
                            side = descriptor['side'] if descriptor['side'] != 'both' else name
                            for i in set(sample.get('GT') or ()) - {0, None}:
                                allele = rec.chrom, rec.pos, rec.ref, rec.alts[i - 1]
                                equivalent = equivalent_key(allele, ref)
                                if equivalent:
                                    yield side, equivalent, *allele[1:]

                index.executemany('INSERT OR IGNORE INTO norms VALUES(?,?,?,?,?)', normalized_rows())


INDEX_SEMANTICS_VERSION = 1
_INDEX_FUNCTIONS = (
    pack,
    equivalent_key,
    native_vcf,
    record_signature,
    filename_token,
    input_reference,
    provenance_index,
    normalization_index,
)


def index_implementation() -> dict:
    digest = hashlib.sha256('\n'.join(inspect.getsource(fn) for fn in _INDEX_FUNCTIONS).encode()).hexdigest()
    return {'version': INDEX_SEMANTICS_VERSION, 'functions_sha256': digest, 'pysam': pysam.__version__}


def shared_index(group: dict, reference: str, cache_root: str) -> tuple[str, list]:
    root = Path(cache_root).resolve()
    root.mkdir(parents=True, exist_ok=True)
    identity_started = time.monotonic()
    timings: dict = {}
    identity = {
        'implementation': index_implementation(),
        'reference': file_digest(reference),
        'inputs': [
            {k: v for k, v in item.items() if k != 'path'}
            | {'sha256': file_digest(item['path']), 'file_ref': input_reference(item)}
            for item in group.get('inputs', [])
        ],
        'normalized': [{'side': item['side'], 'sha256': file_digest(item['path'])} for item in group['normalized']],
    }
    timings['identity'] = time.monotonic() - identity_started
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    target = root / key
    with open(root / (key + '.lock'), 'a') as lock:
        lock_started = time.monotonic()
        fcntl.flock(lock, fcntl.LOCK_EX)
        timings['lock_wait'] = time.monotonic() - lock_started
        hit = target.exists()
        if not hit:
            with tempfile.TemporaryDirectory(prefix=key + '.', dir=root) as folder:
                temporary = Path(folder)
                metadata = []
                with closing(sqlite3.connect(str(temporary / 'index.sqlite'))) as index:
                    provenance_started = time.monotonic()
                    provenance_index(index, group, metadata)
                    timings['provenance'] = time.monotonic() - provenance_started
                    normalization_started = time.monotonic()
                    normalization_index(index, group, reference)
                    timings['normalization'] = time.monotonic() - normalization_started
                    publish_started = time.monotonic()
                    index.commit()
                (temporary / 'metadata.json').write_text(
                    json.dumps({'identity': identity, 'sources': metadata}, sort_keys=True)
                )
                # 同一文件系统内原子发布；锁持有至完整索引可见。
                os.rename(temporary, target)
                temporary.mkdir()
                timings['commit_publish'] = time.monotonic() - publish_started
        metadata = json.loads((target / 'metadata.json').read_text())
        if metadata['identity'] != identity:
            raise ValueError(f'Shared index identity mismatch: {target}')
    print(
        json.dumps(
            {
                'phase': 'shared_index_detail',
                'index': str(target),
                'cache_hit': hit,
                'seconds': time.monotonic() - identity_started,
                'timings': timings,
            }
        ),
        file=sys.stderr,
        flush=True,
    )
    return str(target / 'index.sqlite'), metadata['sources']


def build_index_job(job: tuple) -> tuple[str, list]:
    return shared_index(*job)


def map_batch(job: tuple) -> tuple:
    database, reference, src, decisions_batch = job
    with (
        closing(sqlite3.connect(Path(database).resolve().as_uri() + '?mode=ro&immutable=1', uri=True)) as db,
        pysam.FastaFile(reference) as ref,
    ):
        return map_decisions(db, ref, src, decisions_batch)


def map_decisions(db: sqlite3.Connection, ref: pysam.FastaFile, src: dict, decisions_batch: list) -> tuple:
    audit, provenance = Counter(), Counter()
    rows: list = []
    prefixes: dict = {}
    ranks = {c: i for i, c in enumerate(ref.references)}
    for allele, side, status, ordinal, i, rid, detail, end, granularity, signature in decisions_batch:
        chrom, pos, r, alt = allele
        key = equivalent_key(allele, ref)
        prefix_key = (side, status)
        if prefix_key not in prefixes:
            prefixes[prefix_key] = pack(
                src['comparison'],
                src['query'],
                src['truth'],
                side,
                src[side],
                src['caller'],
                status,
                status.split('-derived')[0],
                src['file_ref'],
            )
        member = prefixes[prefix_key] + '|' + pack(ordinal, i, rid, granularity)
        origin = original_member(db, src, side, signature)
        provenance[origin.split('|')[0]] += 1
        raw = ranks[chrom], pos, r, alt, detail, end or pos + len(r) - 1
        rows.append((0, *raw, member, 'RAW', origin))
        matches = (
            db.execute('SELECT p,r,a FROM norms WHERE side=? AND k=? LIMIT 2', (side, key)).fetchall() if key else []
        )
        new = raw
        reason = 'UNSUPPORTED_ALLELE' if not key else 'NO_UNIQUE_MAPPING'
        if len(matches) == 1:
            position, nr, na = matches[0]
            new = ranks[chrom], position, nr, na, '', position + len(nr) - 1
            reason = 'VERIFIED_EQUIVALENT'
        rows.append((1, *new, member, reason, origin))
        audit[(side, status, reason)] += 1
    return rows, audit, provenance


def write_layer(job: tuple) -> dict:
    database, header_path, references, prefix, expected, layer, suffix = job
    with pysam.VariantFile(header_path) as template:
        header = template.header.copy()
    with closing(sqlite3.connect(f'file:{database}?mode=ro', uri=True)) as db:
        db.execute('PRAGMA temp_store=FILE')
        phase_started = time.monotonic()
        name = f'{prefix}{suffix}.vcf.gz'
        n = 0
        record_counts: Counter = Counter()
        member_counts: Counter = Counter()
        with pysam.VariantFile(name, 'wz', header=header) as out:
            rows = db.execute(
                'SELECT rank,pos,ref,alt,detail,endpos,member,reason,origin FROM obs WHERE layer=? ORDER BY '
                'rank,pos,ref,alt,detail,endpos,member,reason',
                (layer,),
            )
            for (rank, p, r, a, detail, end), records in itertools.groupby(rows, key=lambda row: row[:6]):
                members, reasons, origins = zip(*((row[6], row[7], row[8]) for row in records))
                n += len(members)
                rec = out.new_record(contig=references[rank], start=p - 1, stop=end, alleles=(r, a))
                rec.info['BENCH_OBS'] = members
                rec.info['NORM_STATUS'] = reasons
                rec.info['BENCH_ORIGIN'] = origins
                if detail:
                    rec.info['ALLELE_DETAIL'] = detail
                out.write(rec)
                record_counts[rec.chrom] += 1
                member_counts[rec.chrom] += len(members)
        if n != expected:
            raise ValueError('Observation conservation check failed')
        pysam.tabix_index(name, preset='vcf', force=True)
        # Check serialized observations, including duplicate members, against native decisions.
        db.execute(
            'CREATE TEMP TABLE IF NOT EXISTS balance(member TEXT, origin TEXT, n INTEGER NOT NULL, PRIMARY '
            'KEY(member,origin)) WITHOUT ROWID'
        )
        db.execute('INSERT INTO balance SELECT member, origin, count(*) FROM obs WHERE layer=0 GROUP BY member,origin')
        with pysam.VariantFile(name) as check:
            for record in check.fetch():
                members = record.info['BENCH_OBS']
                if len(members) != len(record.info['NORM_STATUS']) or len(members) != len(record.info['BENCH_ORIGIN']):
                    raise ValueError(f'Observation/status mismatch in {name}')
                db.executemany(
                    'INSERT INTO balance VALUES(?,?,-1) ON CONFLICT(member,origin) DO UPDATE SET n=n-1',
                    zip(members, record.info['BENCH_ORIGIN']),
                )
        if db.execute('SELECT 1 FROM balance WHERE n != 0 LIMIT 1').fetchone():
            raise ValueError(f'Serialized observation multiset differs from native decisions: {name}')
        db.execute('DELETE FROM balance')
        print(
            json.dumps(
                {
                    'phase': 'sort_write_validate',
                    'prefix': prefix,
                    'layer': layer,
                    'seconds': time.monotonic() - phase_started,
                }
            ),
            file=sys.stderr,
            flush=True,
        )
        return {'records': dict(record_counts), 'members': dict(member_counts)}


def trace_header(reference: str, prefix: str, sources: list) -> pysam.VariantHeader:
    with pysam.FastaFile(reference) as ref:
        header = pysam.VariantHeader()
        for c, length in zip(ref.references, ref.lengths):
            header.contigs.add(c, length=length)
        header.add_meta('traceRunTool', value=prefix)
        header.add_meta('reference', value=Path(reference).name)
        header.info.add('END', 1, 'Integer', 'End coordinate of symbolic allele')
        header.info.add(
            'ALLELE_DETAIL',
            1,
            'String',
            'Percent-escaped structural identity fields: END|SVTYPE|SVLEN|SVINSSEQ|SEQ|STRANDS|CHR2|END2|CT. '
            'Missing values are dots. Unsupported alleles with insufficient identity append '
            'source_name|comparison|record_ordinal|alt_index. Split before percent-decoding; tuple-valued '
            'fields preserve their native Python tuple representation.',
        )
        header.info.add(
            'BENCH_OBS',
            '.',
            'String',
            'Percent-escaped '
            'comparison|query_id|truth_id|side|callset|caller|native_status|status|source_file|record_ordinal|'
            'alt_index|source_id|scope. Ordinals are 1-based.',
        )
        header.add_meta('traceProvenanceSchema', value='2')
        for source in sorted(sources, key=lambda row: json.dumps(row, sort_keys=True)):
            header.add_meta('traceInput', value=quote(json.dumps(source, sort_keys=True), safe=''))
        header.info.add(
            'BENCH_ORIGIN',
            '.',
            'String',
            'In BENCH_OBS order: percent-escaped '
            'mapping_status|original_file|original_record_ordinal|original_alt_index|original_id|'
            'original_sample_names|evaluated_record_key. Nested evaluated_record_key begins with '
            'evaluated_file. File references resolve through traceInput; original/evaluated are logical '
            'references to external URIs, not native published paths. Nested keys are percent-escaped again. '
            'Ordinals and ALT indices are 1-based. EXACT_REPRESENTATION requires unique exact '
            'CHROM/POS/REF/ALT/END and structural attributes in both evaluated and original callsets, not '
            'biological equivalence or transformation lineage. Multiple original samples are file membership, '
            'not inferred sample attribution. Missing fields are dots; UNRESOLVED_* preserves the observation '
            'without claiming original attribution.',
        )
        header.info.add(
            'NORM_STATUS',
            '.',
            'String',
            'In BENCH_OBS order: RAW, VERIFIED_EQUIVALENT, NO_UNIQUE_MAPPING or UNSUPPORTED_ALLELE',
        )
    return header


def atomic_json(path: Path, value: dict) -> None:
    temporary = path.with_suffix(path.suffix + '.pending')
    temporary.write_text(json.dumps(value, sort_keys=True) + '\n')
    temporary.replace(path)


def checksum(path: Path) -> str:
    # 不使用文件摘要缓存，恢复时必须检测分片篡改。
    h = hashlib.sha256()
    with path.open('rb') as stream:
        for block in iter(lambda: stream.read(1 << 20), b''):
            h.update(block)
    return h.hexdigest()


def source_partition(job: tuple) -> dict:
    gi, si, source, references, directory = job
    started = time.monotonic()
    root = Path(directory)
    root.mkdir(parents=True, exist_ok=True)
    marker = root / 'complete.json'
    identity = {
        'group': gi,
        'source': si,
        'descriptor': source,
        'sha256': file_digest(source['path']),
        'references': list(references),
        'format': 2,
        'implementation': file_digest(__file__),
    }
    if marker.exists():
        value = json.loads(marker.read_text())
        if value['identity'] != identity:
            raise ValueError(f'Source partition identity mismatch: {root}')
        for part in value['parts']:
            path = root / part['file']
            if not path.is_file() or checksum(path) != part['sha256']:
                raise ValueError(f'Corrupt decision shard: {path}')
        return value
    for path in root.glob('decisions-*.jsonl'):
        path.unlink()
    ranks = {name: rank for rank, name in enumerate(references)}
    handles: OrderedDict = OrderedDict()
    counts: Counter = Counter()
    digests: dict = {}
    try:
        for decision in decisions(source, with_signature=True):
            chrom = decision[0][0]
            if chrom not in ranks:
                raise ValueError(f'Input contig absent from reference: {chrom}')
            rank = ranks[chrom]
            if rank in handles:
                handle = handles.pop(rank)
            else:
                if len(handles) >= 32:
                    _, previous = handles.popitem(last=False)
                    previous.close()
                handle = (root / f'decisions-{rank:06d}.jsonl').open('ab')
            handles[rank] = handle
            data = (json.dumps([gi, si, decision], separators=(',', ':')) + '\n').encode()
            handle.write(data)
            digests.setdefault(rank, hashlib.sha256()).update(data)
            counts[rank] += 1
    finally:
        for handle in handles.values():
            handle.close()
    value = {
        'identity': identity,
        'counts': {str(k): v for k, v in counts.items()},
        'parts': [
            {'rank': rank, 'file': f'decisions-{rank:06d}.jsonl', 'sha256': digests[rank].hexdigest()}
            for rank in sorted(counts)
        ],
        'pid': os.getpid(),
        'started': started,
        'seconds': time.monotonic() - started,
    }
    atomic_json(marker, value)
    print(
        json.dumps(
            {
                'phase': 'source_partition',
                'group': gi,
                'source': si,
                'observations': sum(counts.values()),
                'pid': value['pid'],
                'started': started,
                'seconds': value['seconds'],
            }
        ),
        file=sys.stderr,
        flush=True,
    )
    return value


def partition_decisions(manifest: list, references: tuple, root: Path, workers: int = 1) -> dict:
    root.mkdir(parents=True, exist_ok=True)
    jobs = [
        (gi, si, source, references, str(root / f'source-{gi:04d}-{si:04d}'))
        for gi, group in enumerate(manifest)
        for si, source in enumerate(group['records'])
    ]
    if workers > 1 and len(jobs) > 1:
        with ProcessPoolExecutor(
            max_workers=min(workers, 4, len(jobs)), mp_context=multiprocessing.get_context('fork')
        ) as pool:
            results = list(pool.map(source_partition, jobs))
    else:
        results = [source_partition(job) for job in jobs]
    counts: Counter = Counter()
    parts: dict = {}
    for job, result in zip(jobs, results):
        counts.update({int(k): v for k, v in result['counts'].items()})
        for part in result['parts']:
            parts.setdefault(part['rank'], []).append(str(Path(job[-1]) / part['file']))
    value = {
        'counts': {str(k): v for k, v in counts.items()},
        'parts': [{'rank': rank, 'files': files} for rank, files in sorted(parts.items())],
    }
    atomic_json(root / 'partition.json', value)
    return value


def contig_worker(job: tuple) -> dict:
    rank, shard, expected, indexes, manifest, reference, header_path, references, root = job
    started = time.monotonic()
    folder = Path(root) / f'contig-{rank:06d}'
    folder.mkdir(exist_ok=True)
    marker = folder / 'complete.json'
    if marker.exists():
        result = json.loads(marker.read_text())
        if result['rank'] != rank or result['expected'] != expected:
            raise ValueError(f'Contig identity mismatch: {folder}')
        for name, digest in result['files'].items():
            path = folder / name
            if not path.is_file() or checksum(path) != digest:
                raise ValueError(f'Corrupt completed contig: {path}')
        return result
    database = folder / 'observations.sqlite'
    if database.exists():
        database.unlink()
    audit, provenance = Counter(), Counter()
    with ExitStack() as stack:
        db = stack.enter_context(closing(sqlite3.connect(str(database))))
        db.execute('PRAGMA temp_store=FILE')
        db.execute('CREATE TABLE obs(layer,rank,pos,ref,alt,detail,endpos,member,reason,origin)')
        ref = stack.enter_context(pysam.FastaFile(reference))
        connections: dict = {}

        def consume(group_index: int, source_index: int, batch: list) -> None:
            if group_index not in connections:
                connections[group_index] = stack.enter_context(
                    closing(
                        sqlite3.connect(
                            Path(indexes[group_index]).resolve().as_uri() + '?mode=ro&immutable=1', uri=True
                        )
                    )
                )
            rows, counts, origins = map_decisions(
                connections[group_index], ref, manifest[group_index]['records'][source_index], batch
            )
            if any(row[1] != rank for row in rows):
                raise ValueError('Contig changed during mapping')
            db.executemany('INSERT INTO obs VALUES(?,?,?,?,?,?,?,?,?,?)', rows)
            audit.update(counts)
            provenance.update(origins)

        with ExitStack() as streams:

            def shard_lines() -> Iterator[str]:
                for path in shard:
                    with Path(path).open() as handle:
                        yield from handle

            stream = shard_lines()
            previous = None
            batch: list = []
            for line in stream:
                gi, si, decision = json.loads(line)
                decision[0] = tuple(decision[0])
                if previous is not None and (previous != (gi, si) or len(batch) >= 10_000):
                    consume(*previous, batch)
                    batch = []
                previous = (gi, si)
                batch.append(tuple(decision))
            if batch:
                consume(*previous, batch)
        if sum(audit.values()) != expected:
            raise ValueError('Partition decision count differs from mapped count')
        db.commit()
    # 复用既有逐成员多重集守恒，不在 contig 内再次开池。
    layer_stats = []
    for layer, suffix in ((0, ''), (1, '.normed')):
        layer_stats.append(
            write_layer((str(database), header_path, references, str(folder / 'part'), expected, layer, suffix))
        )
    files = {
        name: checksum(folder / name)
        for name in ('part.vcf.gz', 'part.vcf.gz.tbi', 'part.normed.vcf.gz', 'part.normed.vcf.gz.tbi')
    }
    result = {
        'rank': rank,
        'expected': expected,
        'audit': [[list(k), v] for k, v in sorted(audit.items())],
        'provenance': dict(provenance),
        'files': files,
        'layers': layer_stats,
        'seconds': time.monotonic() - started,
        'pid': os.getpid(),
        'started': started,
        'peak_rss_kb': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
    }
    atomic_json(marker, result)
    database.unlink()
    print(json.dumps({'phase': 'contig', **result}), file=sys.stderr, flush=True)
    return result


def concatenate_layer(job: tuple) -> tuple:
    root, header_path, results, layer, expected = job
    started = time.monotonic()
    suffix = '' if layer == 0 else '.normed'
    output = Path(root) / f'final{suffix}.vcf.gz'
    with pysam.VariantFile(header_path) as template:
        header = template.header.copy()
    record_counts: Counter = Counter()
    members: Counter = Counter()
    paths = []
    for result in sorted(results, key=lambda r: r['rank']):
        part = Path(root) / f'contig-{result["rank"]:06d}' / f'part{suffix}.vcf.gz'
        with pysam.VariantFile(str(part)) as reader:
            if str(reader.header) != str(header):
                raise ValueError(f'Incompatible concatenation header: {part}')
        paths.append(str(part))
        record_counts.update(result['layers'][layer]['records'])
        members.update(result['layers'][layer]['members'])
    concat_started = time.monotonic()
    if paths:
        listing = Path(root) / f'concat{suffix}.list'
        listing.write_text('\n'.join(paths) + '\n')
        pysam.bcftools.concat('--naive', '--no-version', '-f', str(listing), '-o', str(output), catch_stdout=False)
    else:
        with pysam.VariantFile(str(output), 'wz', header=header):
            pass
    timings = {'concat': time.monotonic() - concat_started}
    index_started = time.monotonic()
    pysam.tabix_index(str(output), preset='vcf', force=True)
    timings['index'] = time.monotonic() - index_started

    # 独立顺序读取和索引读取，检查拼接未漏片、索引未漏记录。
    def inspect(indexed: bool) -> tuple:
        seen, totals = Counter(), Counter()
        with pysam.VariantFile(str(output)) as reader:
            ranks = {chrom: i for i, chrom in enumerate(reader.header.contigs)}
            last = (-1, -1)
            stream = (r for c in reader.header.contigs for r in reader.fetch(c)) if indexed else iter(reader)
            for record in stream:
                position = (ranks[record.chrom], record.pos)
                if position < last:
                    raise ValueError('Final VCF out of reference order')
                last = position
                obs, origins, norms = (record.info[k] for k in ('BENCH_OBS', 'BENCH_ORIGIN', 'NORM_STATUS'))
                if not len(obs) == len(origins) == len(norms):
                    raise ValueError('Misaligned concatenated observations')
                seen[record.chrom] += 1
                totals[record.chrom] += len(obs)
        return seen, totals

    for indexed, label in ((False, 'sequential_validate'), (True, 'indexed_validate')):
        validation_started = time.monotonic()
        if sum(members.values()) != expected or inspect(indexed) != (record_counts, members):
            raise ValueError('Final concatenation conservation failed')
        timings[label] = time.monotonic() - validation_started
    print(
        json.dumps(
            {'phase': 'concatenate_validate', 'layer': layer, 'seconds': time.monotonic() - started, 'timings': timings}
        ),
        file=sys.stderr,
        flush=True,
    )
    return str(output), str(output) + '.tbi'


def run(manifest: list, reference: str, prefix: str, workers: int = 1, index_cache: str | None = None) -> None:
    if workers < 1:
        raise ValueError('workers must be positive')
    started = time.monotonic()
    # Python SQLite 在加载时读取临时目录，入口也强制项目本地目录。
    local_temp = str(Path.cwd().resolve())
    os.environ['SQLITE_TMPDIR'] = local_temp
    os.environ['TMPDIR'] = local_temp
    prepare_sources(manifest)
    sources: list = []
    for group in manifest:
        for src in group['records']:
            sources.append(
                {
                    **{k: v for k, v in src.items() if k != 'path'},
                    'sha256': file_digest(src['path']),
                    'role': 'benchmark',
                }
            )
    identity = {
        'manifest': manifest,
        'native': sources,
        'reference': file_digest(reference),
        'implementation': file_digest(__file__),
        'prefix': prefix,
        'format': 2,
    }
    for group in manifest:
        for section in ('inputs', 'normalized'):
            for item in group.get(section, []):
                identity.setdefault('inputs', []).append([item['path'], file_digest(item['path'])])
    key = hashlib.sha256(json.dumps(identity, sort_keys=True).encode()).hexdigest()
    scratch = Path('.trace-contigs') / key
    scratch.mkdir(parents=True, exist_ok=True)
    # 同一 identity 的重叠运行不能同时写分区或发布同名结果。
    with (scratch / 'run.lock').open('a') as lock:
        fcntl.flock(lock, fcntl.LOCK_EX)
        index_started = time.monotonic()
        index_jobs = [(group, reference, index_cache or '.trace-indexes') for group in manifest]
        if workers > 1 and len(index_jobs) > 1:
            with ProcessPoolExecutor(
                max_workers=min(workers, len(index_jobs)), mp_context=multiprocessing.get_context('fork')
            ) as pool:
                prepared = list(pool.map(build_index_job, index_jobs))
        else:
            prepared = [build_index_job(job) for job in index_jobs]
        for _, metadata in prepared:
            sources.extend(metadata)
        print(
            json.dumps({'phase': 'shared_index_prepare', 'seconds': time.monotonic() - index_started}),
            file=sys.stderr,
            flush=True,
        )
        with pysam.FastaFile(reference) as ref:
            references = tuple(ref.references)
        partition_started = time.monotonic()
        partition = partition_decisions(manifest, references, scratch, workers)
        print(
            json.dumps(
                {
                    'phase': 'partition',
                    'seconds': time.monotonic() - partition_started,
                    'observations': sum(partition['counts'].values()),
                }
            ),
            file=sys.stderr,
            flush=True,
        )
        header = trace_header(reference, prefix, sources)
        header_path = scratch / 'header.vcf'
        with pysam.VariantFile(str(header_path), 'w', header=header):
            pass
        jobs = [
            (
                part['rank'],
                part['files'],
                partition['counts'][str(part['rank'])],
                [database for database, _ in prepared],
                manifest,
                reference,
                str(header_path),
                references,
                str(scratch),
            )
            for part in partition['parts']
        ]
        jobs.sort(key=lambda job: (-job[2], job[0]))
        if workers > 1 and jobs:
            with ProcessPoolExecutor(
                max_workers=min(workers, len(jobs)), mp_context=multiprocessing.get_context('fork')
            ) as pool:
                results = list(pool.map(contig_worker, jobs))
        else:
            results = [contig_worker(job) for job in jobs]
        audit, provenance = Counter(), Counter()
        for result in results:
            audit.update({tuple(k): v for k, v in result['audit']})
            provenance.update(result['provenance'])
        expected = sum(partition['counts'].values())
        if sum(audit.values()) != expected:
            raise ValueError('Global observation conservation failed')
        merges = [(str(scratch), str(header_path), results, layer, expected) for layer in (0, 1)]
        if workers > 1:
            with ProcessPoolExecutor(max_workers=2, mp_context=multiprocessing.get_context('fork')) as pool:
                outputs = list(pool.map(concatenate_layer, merges))
        else:
            outputs = [concatenate_layer(job) for job in merges]
        # 不覆盖不同内容的既有成功产物；先检查全部目标，再发布。
        for suffix, (vcf, index) in zip(('', '.normed'), outputs):
            for source, destination in ((vcf, f'{prefix}{suffix}.vcf.gz'), (index, f'{prefix}{suffix}.vcf.gz.tbi')):
                if Path(destination).exists() and checksum(Path(source)) != checksum(Path(destination)):
                    raise FileExistsError(f'Refusing to overwrite different trace output: {destination}')
        for suffix, (vcf, index) in zip(('', '.normed'), outputs):
            os.replace(vcf, f'{prefix}{suffix}.vcf.gz')
            os.replace(index, f'{prefix}{suffix}.vcf.gz.tbi')
        audit_value = {
            'sources': sorted(sources, key=lambda x: json.dumps(x, sort_keys=True)),
            'provenance_counts': dict(sorted(provenance.items())),
            'counts': {'|'.join(k): v for k, v in sorted(audit.items())},
        }
        # audit 最后发布，表示两层数据及索引已经校验成功。
        pending = Path(prefix + '.audit.json.pending')
        pending.write_text(json.dumps(audit_value, indent=2) + '\n')
        pending.replace(prefix + '.audit.json')
        print(
            json.dumps(
                {
                    'phase': 'export',
                    'workers': workers,
                    'seconds': time.monotonic() - started,
                    'scratch_bytes': sum(path.stat().st_size for path in scratch.rglob('*') if path.is_file()),
                    'peak_rss_kb': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
                }
            ),
            file=sys.stderr,
            flush=True,
        )
        # 成功后只清理本次专属可再生中间文件；失败保留现场。
        # run.lock 保留，避免等待同 inode 的进程与新建锁之间竞争。
        for path in scratch.iterdir():
            if path.name == 'run.lock':
                continue
            if path.is_dir():
                shutil.rmtree(path)
            else:
                path.unlink()


if __name__ == '__main__':
    run(
        json.loads(Path(sys.argv[1]).read_text()),
        sys.argv[2],
        sys.argv[3],
        int(sys.argv[4]) if len(sys.argv) > 4 else 1,
        sys.argv[5] if len(sys.argv) > 5 else None,
    )
