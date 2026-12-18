#!/usr/bin/env python3
"""Compare a designed panel with baselines on the same lab-genome check.

  python3 tools/wetlab/baselines.py --run-prefix RUN --genomes LAB.fasta --out PREFIX
      [--panel NAME=PANEL.bed ...] [--draws 20] [--seed 1]

RUN is the output prefix of a dpro design run; its final candidate sets
RUN.segment<S>.pdr<K>.pair-msa.tsv (one per window of the final W) define two baselines:
  random        one candidate pair per window drawn uniformly, --draws times
                (same windows and candidates as the design; selection replaced by chance)
  top-binding   the pair with the highest joint bound fraction per window, dimers ignored
                (what these windows offer at best on the design corpus)
--panel adds finished dpro panels (BED with right primers in template orientation, e.g.
the design and --baseline greedy); --artic-panel adds ARTIC/PrimalScheme-style BEDs
(right primers as oligos, 5'->3'; e.g. Olivar's <title>.primer.bed). Alternative primers
of one amplicon side (ARTIC "_alt", Olivar duplicates) are ignored: the first one counts.
Every panel goes through the check of validate_panel.py (same thresholds). Writes
PREFIX.tsv (one row per panel or draw and genome) and prints a summary table.
"""
import argparse
import csv
import random
import re
import statistics
import sys
from functools import lru_cache
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from validate_panel import best_site, records, three_prime_mm  # noqa: E402


def windows(run_prefix):
    """Candidate pairs per window, in window order: [(left, right, bound), ...] each."""
    prefix = Path(run_prefix)
    out = []
    segment = 0
    while True:
        k, found = 0, False
        while True:
            path = prefix.parent / f'{prefix.name}.segment{segment}.pdr{k}.pair-msa.tsv'
            if not path.exists():
                break
            found = True
            with path.open() as stream:
                rows = list(csv.DictReader(stream, delimiter='\t'))
            out.append([(r['left_reference_sequence'].upper(), r['right_reference_sequence'].upper(),
                         float(r['joint_bound_fraction'])) for r in rows])
            k += 1
        if not found:
            break
        segment += 1
    if not out:
        sys.exit(f'no candidate files {run_prefix}.segment0.pdr0.pair-msa.tsv ...')
    return out


COMPLEMENT = str.maketrans('ACGTUMRWSYKVHDBN', 'TGCAAKYWSRMBDHVN')


def revcomp(seq):
    return seq.translate(COMPLEMENT)[::-1]


def bed_panel(path, artic=False):
    """(left, right) per amplicon, right in template orientation."""
    amplicons = {}
    for line in Path(path).read_text().splitlines():
        f = line.split('\t')
        if len(f) < 7 or line.startswith(('#', 'track')):
            continue
        # <prefix>_<amplicon>_<LEFT|RIGHT>[_<n>|_alt<n>]
        m = re.search(r'_(\d+)_(LEFT|RIGHT)(?:_.*)?$', f[3])
        if not m:
            continue
        side = amplicons.setdefault(int(m.group(1)), {})
        seq = f[6].upper()
        if artic and m.group(2) == 'RIGHT':
            seq = revcomp(seq)
        side.setdefault(m.group(2), seq)
    return [(a['LEFT'], a['RIGHT']) for _, a in sorted(amplicons.items()) if 'LEFT' in a and 'RIGHT' in a]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run-prefix', required=True)
    ap.add_argument('--genomes', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--panel', action='append', default=[], metavar='NAME=BED')
    ap.add_argument('--artic-panel', action='append', default=[], metavar='NAME=BED')
    ap.add_argument('--draws', type=int, default=20)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--min-product', type=int, default=380)
    ap.add_argument('--max-product', type=int, default=420)
    ap.add_argument('--max-mismatches', type=int, default=2)
    ap.add_argument('--three-prime', type=int, default=5)
    args = ap.parse_args()

    genomes = dict(records(args.genomes))
    lo, hi = args.min_product - 30, args.max_product + 30

    @lru_cache(maxsize=None)
    def site(gid, primer, right):
        pos, mm = best_site(genomes[gid], primer)
        return pos, mm, three_prime_mm(genomes[gid], pos, primer, args.three_prime, right)

    def check(panel, gid):
        counts = {'OK': 0, 'WARN': 0, 'FAIL': 0}
        for left, right in panel:
            lpos, lmm, l3 = site(gid, left, False)
            rpos, rmm, r3 = site(gid, right, True)
            product = rpos + len(right) - lpos
            if l3 or r3 or lmm > args.max_mismatches or rmm > args.max_mismatches or not lo <= product <= hi:
                counts['FAIL'] += 1
            elif lmm or rmm:
                counts['WARN'] += 1
            else:
                counts['OK'] += 1
        return counts

    panels = []  # (name, draw, [(left, right)])
    for item in args.panel:
        name, _, path = item.partition('=')
        panels.append((name, '.', bed_panel(path)))
    for item in args.artic_panel:
        name, _, path = item.partition('=')
        panels.append((name, '.', bed_panel(path, artic=True)))
    cands = windows(args.run_prefix)
    panels.append(('top-binding', '.', [max(w, key=lambda p: p[2])[:2] for w in cands]))
    rng = random.Random(args.seed)
    for draw in range(1, args.draws + 1):
        panels.append(('random', str(draw), [rng.choice(w)[:2] for w in cands]))

    rows = ['panel\tdraw\tgenome\tamplicons\tok\twarn\tfail']
    results = {}  # (name, gid) -> list of (amplicons, counts)
    for name, draw, panel in panels:
        for gid in genomes:
            c = check(panel, gid)
            rows.append(f'{name}\t{draw}\t{gid}\t{len(panel)}\t{c["OK"]}\t{c["WARN"]}\t{c["FAIL"]}')
            results.setdefault((name, gid), []).append((len(panel), c))
    Path(args.out + '.tsv').write_text('\n'.join(rows) + '\n')

    def cell(values):
        if len(values) == 1:
            return str(values[0])
        return f'{statistics.mean(values):.1f} [{min(values)}-{max(values)}]'

    table = [['Panel', 'Genome', 'Amplicons', 'OK', 'WARN', 'FAIL']]
    names = list(dict.fromkeys(name for name, _, _ in panels))
    for gid in genomes:
        for name in names:
            got = results[(name, gid)]
            table.append([name + (f' (n={len(got)})' if len(got) > 1 else ''), gid,
                          cell([a for a, _ in got])] +
                         [cell([c[k] for _, c in got]) for k in ('OK', 'WARN', 'FAIL')])
    widths = [max(len(r[i]) for r in table) for i in range(len(table[0]))]
    rule = '-' * (sum(widths) + 2 * (len(widths) - 1))
    print(rule)
    for i, r in enumerate(table):
        print('  '.join(c.ljust(w) if j < 2 else c.rjust(w) for j, (c, w) in enumerate(zip(r, widths))))
        if i == 0:
            print(rule)
    print(rule)


if __name__ == '__main__':
    main()
