"""Convert each tool's primer output into one common table on a shared reference.

Output TSV columns (one row per oligo, after expanding IUPAC codes):
  tool, amplicon, pool, side (LEFT/RIGHT), site, oligo, sequence (5'->3' as ordered),
  ref_start, ref_end (0-based half-open on the reference), ref_mismatches,
  share (fraction of the ordered primer that is this exact sequence: 1/d for the d
  expansions of a degenerate primer, 1 for an ordinary oligo)

Coordinates reported by the tools are ignored: every primer is placed on the
reference by its best ungapped match (either strand), so tools that report
consensus or alignment coordinates become directly comparable.
"""
import argparse
import csv
import itertools
import re
from pathlib import Path

import numpy as np

IUPAC = {'A': 'A', 'C': 'C', 'G': 'G', 'T': 'T', 'R': 'AG', 'Y': 'CT', 'S': 'CG', 'W': 'AT',
         'K': 'GT', 'M': 'AC', 'B': 'CGT', 'D': 'AGT', 'H': 'ACT', 'V': 'ACG', 'N': 'ACGT'}
COMPLEMENT = str.maketrans('ACGTRYSWKMBDHVN', 'TGCAYRSWMKVHDBN')


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def expand(seq):
    return [''.join(p) for p in itertools.product(*(IUPAC[b] for b in seq.upper()))]


def read_fasta(path):
    seq = []
    for line in open(path):
        if not line.startswith('>'):
            seq.append(line.strip().upper())
    return ''.join(seq)


class Reference:
    def __init__(self, seq):
        self.seq = seq
        self.codes = np.frombuffer(seq.encode(), dtype=np.uint8)

    def best_match(self, oligo):
        """Best ungapped placement of oligo (in reference orientation) -> (start, mismatches)."""
        query = np.frombuffer(oligo.encode(), dtype=np.uint8)
        n = len(query)
        windows = np.lib.stride_tricks.sliding_window_view(self.codes, n)
        mismatches = (windows != query).sum(axis=1)
        start = int(mismatches.argmin())
        return start, int(mismatches[start])


def place(reference, side, sequence):
    """Place an oligo given 5'->3' as ordered. RIGHT primers bind the reverse strand."""
    target = revcomp(sequence) if side == 'RIGHT' else sequence
    start, mismatches = reference.best_match(expand(target)[0])
    return start, start + len(sequence), mismatches


def parse_bed(path, name_pattern, sequence_column=6, pool_column=4):
    rows = []
    for line in open(path):
        if not line.strip() or line.startswith('#'):
            continue
        fields = line.rstrip('\n').split('\t')
        match = re.search(name_pattern, fields[3])
        if not match:
            raise ValueError(f'Unexpected primer name {fields[3]!r} in {path}')
        rows.append({'amplicon': match['amp'], 'side': match['side'], 'site': fields[3],
                     'pool': fields[pool_column], 'sequence': fields[sequence_column].upper()})
    return rows


def read_tool(tool, run):
    out = run / 'out'
    if tool == 'primalscheme':
        return parse_bed(next(out.glob('*.primer.bed')), r'_(?P<amp>\d+)_(?P<side>LEFT|RIGHT)')
    if tool == 'primalscheme3':
        rows = parse_bed(out / 'primer.bed', r'_(?P<amp>\d+)_(?P<side>LEFT|RIGHT)_\d+$')
        for row in rows:  # Variant oligos of one site share the name stem.
            row['site'] = row['site'].rsplit('_', 1)[0]
        return rows
    if tool == 'varvamp':
        return parse_bed(out / 'primers.bed', r'_(?P<amp>\d+)_(?P<side>LEFT|RIGHT)')
    if tool == 'olivar':
        rows = []
        with open(next(out.glob('*.csv'))) as stream:
            for record in csv.DictReader(stream):
                amp = record.get('amp_id') or record.get('amplicon_id')
                for side, column in (('LEFT', 'fP'), ('RIGHT', 'rP')):
                    rows.append({'amplicon': amp, 'side': side, 'site': f'{amp}_{side}',
                                 'pool': record['pool'], 'sequence': record[column].upper()})
        return rows
    if tool.startswith('dpro'):  # Any Δ-PRO configuration label (dpro, dpro-pair-binding, ...).
        rows = []
        for line in open(run / 'dpro.bed'):
            fields = line.rstrip('\n').split('\t')
            match = re.search(r'_(?P<amp>\d+)_(?P<side>LEFT|RIGHT)_\d+$', fields[3])
            sequence = fields[6].upper()
            if match['side'] == 'RIGHT':  # dpro stores right primers in reference orientation.
                sequence = revcomp(sequence)
            rows.append({'amplicon': f"{fields[0]}_{match['amp']}", 'side': match['side'],
                         'site': fields[3], 'pool': fields[4], 'sequence': sequence})
        return rows
    raise ValueError(tool)


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--runs', required=True, help='Directory with <tool>/seed<N>/ run folders')
    parser.add_argument('--reference', required=True)
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--out', required=True)
    parser.add_argument('--tools', nargs='+', default=['dpro', 'primalscheme', 'primalscheme3', 'olivar', 'varvamp'])
    args = parser.parse_args()

    reference = Reference(read_fasta(args.reference))
    columns = ['tool', 'amplicon', 'pool', 'side', 'site', 'oligo', 'sequence', 'ref_start', 'ref_end',
               'ref_mismatches', 'share']
    with open(args.out, 'w', newline='') as stream:
        writer = csv.DictWriter(stream, columns, delimiter='\t')
        writer.writeheader()
        for tool in args.tools:
            run = Path(args.runs) / tool / f'seed{args.seed}'
            for row in read_tool(tool, run):
                start, end, mismatches = place(reference, row['side'], row['sequence'])
                expansions = expand(row['sequence'])
                for index, oligo in enumerate(expansions, 1):
                    # Name by the ordered primer, so variant oligos of one site stay distinct.
                    writer.writerow({'tool': tool, **row, 'oligo': f"{row['site']}#{row['sequence']}#{index}",
                                     'sequence': oligo, 'ref_start': start, 'ref_end': end,
                                     'ref_mismatches': mismatches, 'share': 1 / len(expansions)})


if __name__ == '__main__':
    main()
