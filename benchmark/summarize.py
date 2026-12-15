"""Print a markdown comparison table from score.py JSON output."""
import argparse
import json

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('scores')
parser.add_argument('--tools', nargs='+', default=['dpro', 'primalscheme', 'primalscheme3', 'olivar', 'varvamp'])
args = parser.parse_args()

report = json.load(open(args.scores))
tools = [t for t in args.tools if t in report['tools']]
r = report['tools']
lines = ['| Metric | ' + ' | '.join(tools) + ' |', '|---|' + '---:|' * len(tools)]


def row(label, value):
    lines.append(f'| {label} | ' + ' | '.join(str(value(r[t])) for t in tools) + ' |')


row('Amplicons', lambda e: e['amplicons'])
row('Oligos (expanded)', lambda e: e['oligos'])
row('Max oligos per site', lambda e: e['max_oligos_per_site'])
row('Insert coverage of reference (%)', lambda e: e['tiling']['insert_coverage_percent'])
row("Uncovered 5' / 3' end (bp)", lambda e: f"{e['tiling']['uncovered_5prime_end']} / {e['tiling']['uncovered_3prime_end']}")
row('Internal gaps', lambda e: e['tiling']['internal_gaps'])
for split in ('train', 'test'):
    for k in (0, 1, 2):
        key = f'{split}_k{k}'
        if key in r[tools[0]]:
            row(f'{split.capitalize()}: joint amplicon coverage, k={k}', lambda e: e[key]['joint_amplicon_coverage'])
            row(f'{split.capitalize()}: concentration-weighted coverage, k={k}',
                lambda e: e[key]['concentration_weighted_coverage'])
            row(f'{split.capitalize()}: concentration-weighted, per-site pooling, k={k}',
                lambda e: e[key]['concentration_weighted_coverage_per_site_pooling'])
    for k in (0, 1):
        key = f'{split}_k{k}'
        row(f'{split.capitalize()}: worst amplicon, k={k}', lambda e: e[key]['worst_amplicon_coverage'])
        row(f'{split.capitalize()}: sequences with all amplicons bound, k={k}',
            lambda e: e[key]['sequences_all_amplicons_bound'])
row('Worst dimer dG (cal/mol)', lambda e: e['dimers']['worst_dg_cal_per_mol'])
row('Median per-site worst dG (cal/mol)', lambda e: e['dimers']['median_site_worst_dg'])
for cutoff in report['settings']['dimer_cutoffs_cal_per_mol'][1:]:
    row(f'Sites below {cutoff} cal/mol', lambda e: f"{e['dimers'][f'sites_below_{cutoff}']}/{e['sites']}")
row('Runtime (s)', lambda e: e.get('runtime_seconds', '.'))
print('\n'.join(lines))
