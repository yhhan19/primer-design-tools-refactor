"""Mean +/- SD over seeds for score.py outputs, plus each Δ-PRO run's own dimer audit.

Usage: python3 benchmark/aggregate_seeds.py --scores 'benchmark/results/zika-obj/scores-s*.json' \
           --runs benchmark/runs/zika-obj --tools dpro-c3000 dpro-c2800 ...
"""
import argparse
import csv
import glob
import json
import re
import statistics
from pathlib import Path

METRICS = [
    ('Test k=0 joint coverage', lambda t: t['test_k0']['joint_amplicon_coverage']),
    ('Test k=1 joint coverage', lambda t: t['test_k1']['joint_amplicon_coverage']),
    ('Test k=2 joint coverage', lambda t: t['test_k2']['joint_amplicon_coverage']),
    ('Test k=0 worst amplicon', lambda t: t['test_k0']['worst_amplicon_coverage']),
    ('Test k=1 all amplicons bound', lambda t: t['test_k1']['sequences_all_amplicons_bound']),
    ('Train k=0 joint coverage', lambda t: t['train_k0']['joint_amplicon_coverage']),
    ('Worst dimer dG (scorer)', lambda t: t['dimers']['worst_dg_cal_per_mol']),
    ('Median per-site worst dG', lambda t: t['dimers']['median_site_worst_dg']),
    ('Sites below -3000', lambda t: t['dimers']['sites_below_-3000']),
    ('Runtime (s)', lambda t: t['runtime_seconds']),
]


def run_audit(run):
    """Affected primers at the run's own cutoff and accepted expansion rounds."""
    out = {}
    summary = run / 'dpro.dimer-summary.tsv'
    if summary.is_file():
        rows = list(csv.DictReader(summary.open(), delimiter='\t'))
        out['Affected primers at design cutoff'] = sum(int(r['affected_primers']) for r in rows)
        out['Design cutoff'] = float(rows[0]['cutoff_cal_per_mol'])
    rounds = run / 'dpro.expansion-rounds.tsv'
    if rounds.is_file():
        rows = [l for l in rounds.read_text().splitlines()[1:] if l and not l.startswith('#')]
        out['Accepted expansion rounds'] = sum(l.split('\t')[1] == 'accepted' for l in rows)
    return out


COUNTS = {'Sites below -3000', 'Affected primers at design cutoff', 'Accepted expansion rounds',
          'Design cutoff', 'Runtime (s)', 'Worst dimer dG (scorer)', 'Median per-site worst dG'}


def fmt(values, name):
    if not values:
        return '.'
    mean = statistics.mean(values)
    sd = statistics.stdev(values) if len(values) > 1 else 0.0
    digits = 1 if name in COUNTS else 4
    return f'{mean:.{digits}f} ± {sd:.{digits}f}'


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument('--scores', required=True, help='Glob of score.py JSON files, one per seed')
    parser.add_argument('--runs', help='Run directory with <tool>/seed<N>/ (adds dpro audit rows)')
    parser.add_argument('--tools', nargs='+', required=True)
    args = parser.parse_args()
    files = sorted(glob.glob(args.scores))
    if not files:
        raise SystemExit('No score files match ' + args.scores)
    values = {tool: {} for tool in args.tools}
    seeds = {tool: 0 for tool in args.tools}
    for path in files:
        report = json.load(open(path))
        # score.py does not record the seed; the harness names files scores-s<N>.json.
        match = re.search(r's(\d+)\.json$', path)
        seed = report.get('settings', {}).get('seed', int(match[1]) if match else None)
        for tool in args.tools:
            scores = report['tools'].get(tool)
            if scores is None:
                continue
            seeds[tool] += 1
            for name, get in METRICS:
                values[tool].setdefault(name, []).append(get(scores))
            if args.runs and seed is not None:
                for name, value in run_audit(Path(args.runs) / tool / f'seed{seed}').items():
                    values[tool].setdefault(name, []).append(value)
    names = [n for n, _ in METRICS] + ['Design cutoff', 'Affected primers at design cutoff',
                                       'Accepted expansion rounds']
    print('| Metric (mean ± SD over seeds) | ' + ' | '.join(args.tools) + ' |')
    print('|---|' + '---:|' * len(args.tools))
    print('| Seeds | ' + ' | '.join(str(seeds[t]) for t in args.tools) + ' |')
    for name in names:
        if any(name in values[t] for t in args.tools):
            print(f'| {name} | ' + ' | '.join(fmt(values[t].get(name, []), name) for t in args.tools) + ' |')


if __name__ == '__main__':
    main()
