"""Score normalized primer panels (from normalize.py) with one shared set of rules.

Metrics per tool:
  panel    amplicons, primer sites, oligos after expanding degenerate/variant primers
  tiling   reference bases covered by amplicon inserts (between primers), gaps, ends
  binding  for each aligned sequence and amplicon: both sites bound, where a site is
           bound if any of its oligos has <= k mismatches overall and none in the
           3'-terminal window. Indels inside the site count as mismatches; a
           sequence whose alignment has missing data (leading/trailing gaps, N) over a
           site is not evaluable for that amplicon.
           Concentration-weighted coverage scores a sequence at a site by the
           concentration of matching primer relative to one ordinary primer (capped
           at 1): an exact oligo gives 1, one form of an R primer 0.5. An amplicon
           takes the smaller of its two sites. Separate variant oligos (PrimalScheme3)
           are pooled per oligo (equimolar, each at full concentration) or, in the
           per-site variant, share one primer's concentration equally.
  dimers   primer3 ntthal heterodimer dG (cal/mol) for every oligo pair in a pool,
           worst over the temperature window; pairs within one primer site
           (variants of the same primer) are excluded, like self-dimers.
"""
import argparse
import collections
import csv
import json
from pathlib import Path

import numpy as np
import primer3

COMPLEMENT = str.maketrans('ACGT', 'TGCA')


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def read_fasta(path):
    records, name = {}, None
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            name = line[1:].split()[0]
            records[name] = []
        elif line:
            records[name].append(line.upper())
    return {k: ''.join(v) for k, v in records.items()}


class Alignment:
    """Aligned sequences with the reference as the first record."""

    def __init__(self, path):
        records = read_fasta(path)
        self.names = list(records)
        self.matrix = np.array([list(s) for s in records.values()])
        ref_row = self.matrix[0]
        self.ref_columns = np.flatnonzero(ref_row != '-')  # ungapped ref position -> column
        present = self.matrix != '-'
        self.first = present.argmax(axis=1)
        self.last = self.matrix.shape[1] - 1 - present[:, ::-1].argmax(axis=1)

    def site_mismatches(self, row, ref_start, ref_end, oligo_ref, three_prime_left, window):
        """Mismatches of an oligo (reference orientation) against one aligned sequence.

        Returns (total, three_prime) or None when the sequence has no data there.
        """
        c0, c1 = self.ref_columns[ref_start], self.ref_columns[ref_end - 1]
        if c0 < self.first[row] or c1 > self.last[row]:
            return None
        columns = self.matrix[row, c0:c1 + 1]
        ref = self.matrix[0, c0:c1 + 1]
        if np.isin(columns, list('NRYSWKMBDHV')).any():
            return None
        total = three = 0
        position = 0  # index into the oligo
        for ref_base, base in zip(ref, columns):
            if ref_base == '-':
                if base != '-':  # insertion in this sequence relative to the reference
                    total += 1
                continue
            mismatch = base != oligo_ref[position]
            total += mismatch
            in_three = (position >= len(oligo_ref) - window) if three_prime_left else (position < window)
            three += mismatch and in_three
            position += 1
        return total, three


def load_panels(path):
    panels = collections.defaultdict(list)
    for row in csv.DictReader(open(path), delimiter='\t'):
        row['ref_start'], row['ref_end'] = int(row['ref_start']), int(row['ref_end'])
        panels[row['tool']].append(row)
    return panels


def amplicon_structure(rows):
    amplicons = collections.defaultdict(lambda: {'LEFT': collections.defaultdict(list),
                                                 'RIGHT': collections.defaultdict(list), 'pool': None})
    for row in rows:
        amp = amplicons[row['amplicon']]
        amp[row['side']][row['site']].append(row)
        amp['pool'] = row['pool']
    return amplicons


def tiling(amplicons, ref_length):
    inserts = []
    for amp in amplicons.values():
        left_end = max(r['ref_end'] for site in amp['LEFT'].values() for r in site)
        right_start = min(r['ref_start'] for site in amp['RIGHT'].values() for r in site)
        if right_start > left_end:
            inserts.append((left_end, right_start))
    covered = np.zeros(ref_length, dtype=bool)
    for start, end in inserts:
        covered[start:end] = True
    if not covered.any():
        return {'insert_coverage_percent': 0.0, 'uncovered_5prime_end': ref_length,
                'uncovered_3prime_end': ref_length, 'internal_gaps': 0, 'largest_internal_gap': 0}
    first, last = np.flatnonzero(covered)[[0, -1]]
    # Internal gaps: uncovered runs between the first and last covered base.
    internal, run = [], 0
    for value in covered[first:last + 1]:
        if not value:
            run += 1
        elif run:
            internal.append(run)
            run = 0
    return {'insert_coverage_percent': round(100 * covered.mean(), 2),
            'uncovered_5prime_end': int(first), 'uncovered_3prime_end': int(ref_length - 1 - last),
            'internal_gaps': len(internal), 'largest_internal_gap': max(internal, default=0)}


def binding(amplicons, alignment, max_mismatches, window, rows_to_score):
    site_ok, site_conc, site_conc_split = {}, {}, {}
    for amp_id, amp in amplicons.items():
        for side in ('LEFT', 'RIGHT'):
            for site, oligos in amp[side].items():
                ordered = {o['oligo'].rsplit('#', 1)[0] for o in oligos}  # distinct primers ordered for this site
                for row in rows_to_score:
                    status = None  # None = not evaluable
                    conc = 0.0
                    for oligo in oligos:
                        oligo_ref = oligo['sequence'] if side == 'LEFT' else revcomp(oligo['sequence'])
                        result = alignment.site_mismatches(row, oligo['ref_start'], oligo['ref_end'], oligo_ref,
                                                           side == 'LEFT', window)
                        if result is None:
                            continue
                        hit = result[0] <= max_mismatches and result[1] == 0
                        status = bool(status) or hit
                        conc += float(oligo['share']) * hit
                    site_ok[(amp_id, site, row)] = status
                    site_conc[(amp_id, site, row)] = min(1.0, conc)
                    site_conc_split[(amp_id, site, row)] = min(1.0, conc / len(ordered))
    per_amplicon, weighted, weighted_split, complete = {}, [], [], []
    for row in rows_to_score:
        all_bound = True
        for amp_id, amp in amplicons.items():
            keys = [(amp_id, s, row) for side in ('LEFT', 'RIGHT') for s in amp[side]]
            statuses = [site_ok[k] for k in keys]
            if any(s is None for s in statuses):
                continue
            bound = all(statuses)
            per_amplicon.setdefault(amp_id, []).append(bound)
            weighted.append(min(site_conc[k] for k in keys))
            weighted_split.append(min(site_conc_split[k] for k in keys))
            all_bound &= bound
        complete.append(all_bound)
    fractions = {a: float(np.mean(v)) for a, v in per_amplicon.items()}
    pairs = [b for v in per_amplicon.values() for b in v]
    return {'joint_amplicon_coverage': round(float(np.mean(pairs)), 4),
            'concentration_weighted_coverage': round(float(np.mean(weighted)), 4),
            'concentration_weighted_coverage_per_site_pooling': round(float(np.mean(weighted_split)), 4),
            'worst_amplicon_coverage': round(min(fractions.values()), 4),
            'amplicons_below_90pct': sum(f < 0.9 for f in fractions.values()),
            'sequences_all_amplicons_bound': round(float(np.mean(complete)), 4),
            'evaluated_pairs': len(pairs)}


def dimers(rows, temperatures, conditions, cutoffs):
    worst_by_site, worst_pool = {}, {}
    by_pool = collections.defaultdict(list)
    for row in rows:
        by_pool[row['pool']].append(row)
    for pool, oligos in by_pool.items():
        worst_pool[pool] = 0.0
        for i, a in enumerate(oligos):
            for b in oligos[i + 1:]:
                if a['site'] == b['site']:
                    continue
                dg = min(primer3.calc_heterodimer(a['sequence'], b['sequence'], temp_c=t, **conditions).dg
                         for t in temperatures)
                for site in (a['site'], b['site']):
                    worst_by_site[site] = min(worst_by_site.get(site, 0.0), dg)
                worst_pool[pool] = min(worst_pool[pool], dg)
    sites = {r['site'] for r in rows}
    values = [worst_by_site.get(s, 0.0) for s in sites]
    result = {'worst_dg_cal_per_mol': round(min(values), 1),
              'median_site_worst_dg': round(float(np.median(values)), 1)}
    for cutoff in cutoffs:
        result[f'sites_below_{cutoff}'] = sum(v < cutoff for v in values)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--panels', required=True, help='normalize.py output')
    parser.add_argument('--train', required=True, help='train.msa.fasta (reference first)')
    parser.add_argument('--test', required=True, help='test.msa.fasta (reference first)')
    parser.add_argument('--runs', help='Run directory with <tool>/seed<N>/run.json for timings')
    parser.add_argument('--seed', type=int, default=1)
    parser.add_argument('--three-prime-window', type=int, default=5)
    parser.add_argument('--mismatches', type=int, nargs='+', default=[0, 1, 2])
    parser.add_argument('--out', required=True, help='JSON output')
    args = parser.parse_args()

    train, test = Alignment(args.train), Alignment(args.test)
    ref_length = len(train.ref_columns)
    conditions = dict(mv_conc=50, dv_conc=1.5, dntp_conc=0.6, dna_conc=200)  # Δ-PRO defaults
    cutoffs = [-2000, -3000, -4000, -5000, -6000]
    report = {'settings': {'three_prime_window': args.three_prime_window, 'dimer_conditions': conditions,
                           'dimer_temperatures_c': [58, 62], 'dimer_cutoffs_cal_per_mol': cutoffs}, 'tools': {}}
    for tool, rows in load_panels(args.panels).items():
        amplicons = amplicon_structure(rows)
        sites = {r['site'] for r in rows}
        entry = {'amplicons': len(amplicons), 'sites': len(sites), 'oligos': len(rows),
                 'max_oligos_per_site': max(collections.Counter(r['site'] for r in rows).values()),
                 'tiling': tiling(amplicons, ref_length)}
        for k in args.mismatches:
            entry[f'train_k{k}'] = binding(amplicons, train, k, args.three_prime_window, range(1, len(train.names)))
            entry[f'test_k{k}'] = binding(amplicons, test, k, args.three_prime_window, range(1, len(test.names)))
        entry['dimers'] = dimers(rows, [58, 62], conditions, cutoffs)
        if args.runs:
            run = json.loads((Path(args.runs) / tool / f'seed{args.seed}' / 'run.json').read_text())
            entry['runtime_seconds'] = run['seconds']
        report['tools'][tool] = entry
        print(tool, 'done', flush=True)
    Path(args.out).write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
