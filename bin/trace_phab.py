#!/usr/bin/env python3
"""Truvari 5.4.0 PHAB with a reference-correct region-start anchor.

Native msa_to_vars initializes the previous-position anchor from the first
alignment column. A variant starting in that column is emitted at start-1,
where the reference base can differ. Read that base from FASTA instead.
"""

import sys
from collections import defaultdict
from importlib import import_module
from importlib.metadata import version

import pysam
from truvari.phab import phab_main

_reference: str = ''


def anchored_msa_to_vars(
    msa: dict, chrom: str, ref_seq: str | None = None, start_pos: int = 0, abs_anchor_base: str = 'N'
) -> tuple:
    converter = import_module('truvari.msatovcf')
    with pysam.FastaFile(_reference) as fasta:
        if start_pos < 2:
            raise ValueError(f'PHAB region must leave a preceding reference base: {chrom}:{start_pos}')
        anchor = fasta.fetch(chrom, start_pos - 2, start_pos - 1).upper()
    if len(anchor) != 1:
        raise ValueError(f'Cannot fetch PHAB preceding anchor: {chrom}:{start_pos}')
    names: set[str] = set()
    variants: dict = defaultdict(list)
    for key in msa:
        if key.startswith('ref_'):
            continue
        sample_haplotype = key[: key.rindex('_')]
        names.add(sample_haplotype[:-2])
        if isinstance(msa[key], tuple):
            reference, alternate = (s.upper() for s in msa[key])
        else:
            reference, alternate = ref_seq, msa[key].upper()
        for variant in converter.aln_to_vars(chrom, start_pos, reference, alternate, anchor):
            variants[variant].append(sample_haplotype)
    return sorted(names), variants


def main() -> None:
    global _reference
    installed = version('truvari')
    if installed != '5.4.0':
        raise RuntimeError(f'PHAB anchor patch requires Truvari 5.4.0, found {installed}')
    args = sys.argv[1:]
    if '-f' not in args or args.index('-f') + 1 >= len(args):
        raise ValueError('PHAB anchor patch requires -f FASTA')
    _reference = args[args.index('-f') + 1]
    import_module('truvari.msatovcf').msa_to_vars = anchored_msa_to_vars
    phab_main(args)


if __name__ == '__main__':
    main()
