#!/usr/bin/env python3
"""Coverage map: each method's amplicons on each lab genome, coloured by binding.

  python3 tools/wetlab/plot_coverage.py results/wetlab-v4 [--prefix PREFIX] [--threshold 0.1]

Reads denvN/denvN.bound.amplicons.tsv and denvN.bound.coverage.tsv (bound_eval.py) for
N = 1..4. One block per lab genome, one track per method (Δ-PRO, Olivar, Greedy,
Top-binding); each amplicon is a bar from its left to its right primer site (alternate
amplicons on two sub-rows, as the two pools tile). A bar is red if either primer breaks dpro's
mismatch rule on that genome (a mismatch in its 3'-terminal 5 nt, or more than --max-mismatches
mismatches in total), otherwise blue by the amplicon's joint
bound (min of the two primers; 0 to the largest in the data). An amplicon whose two best
sites do not give a product within --min/--max-product (a primer matches better elsewhere) is
red too, drawn at typical length from its better-matching primer.
Right: coverage of the target region at joint bound >= --threshold.
Writes PREFIX.png and PREFIX.svg (default <root>/eval-coverage).
"""
import argparse
import csv
from collections import defaultdict
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.fonttype'] = 'none'
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.colors import LinearSegmentedColormap, Normalize  # noqa: E402
from matplotlib.cm import ScalarMappable  # noqa: E402

METHODS = [('dpro', 'Δ-PRO'), ('olivar', 'Olivar'), ('greedy', 'Greedy'), ('top-binding', 'Top-binding')]
INK, INK2, GRID, FAILED = '#1f1f1f', '#6b6b6b', '#e6e6e6', '#cfcfcf'
RAMP = LinearSegmentedColormap.from_list('blue', ['#e3effc', '#84b9f3', '#257de0', '#123f7d'])
VIOLATION = '#d63b3b'
MARK_BP = 120  # drawn width of a primer mark (sites are ~20-25 bp)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('root')
    ap.add_argument('--prefix')
    ap.add_argument('--threshold', type=float, default=0.1)
    ap.add_argument('--min-product', type=int, default=350)
    ap.add_argument('--max-product', type=int, default=450)
    ap.add_argument('--max-mismatches', type=int, default=2,
                    help="red above this many mismatches in a primer (dpro's pair_max_mismatches)")
    a = ap.parse_args()
    lo, hi = a.min_product, a.max_product
    rule = f'bound>={a.threshold:g}'
    amps = defaultdict(list)   # (serotype, genome, method) -> [(start, end, joint)]
    region, cover = {}, {}
    order = []
    for s in (1, 2, 3, 4):
        root = Path(a.root) / f'denv{s}'
        with (root / f'denv{s}.bound.amplicons.tsv').open() as stream:
            for r in csv.DictReader(stream, delimiter='\t'):
                if r['draw'] == '.' and r['panel'] in dict(METHODS):
                    key = (s, r['genome'])
                    if key not in order:
                        order.append(key)
                    amps[key + (r['panel'],)].append(
                        (int(r['left_site_start']), int(r['insert_start']), int(r['insert_end']),
                         int(r['right_site_end']), float(r['left_bound']), int(r['left_3p_mm']),
                         float(r['right_bound']), int(r['right_3p_mm']), int(r['product']),
                         int(r['left_mm']), int(r['right_mm'])))
        with (root / f'denv{s}.bound.coverage.tsv').open() as stream:
            for r in csv.DictReader(stream, delimiter='\t'):
                if r['draw'] == '.' and r['rule'] == rule:
                    region[(s, r['genome'])] = (int(r['region_start']), int(r['region_end']))
                    cover[(s, r['genome'], r['panel'])] = float(r['coverage'])

    n_tracks = len(METHODS)
    fig, axes = plt.subplots(len(order), 1, figsize=(11, 1.25 * n_tracks * len(order) / 2.6), sharex=False)
    vmax = max(min(x[4], x[6]) for v in amps.values() for x in v)
    norm = Normalize(0, vmax)
    for ax, (s, gid) in zip(axes, order):
        rs, re_ = region[(s, gid)]
        for t, (key, label) in enumerate(METHODS):
            y0 = (n_tracks - 1 - t) * 1.0
            ax.axhspan(y0 + 0.08, y0 + 0.92, xmin=0, xmax=1, color='#f7f7f7', lw=0, zorder=0)
            rows = amps[(s, gid, key)]
            ok = sorted(x[8] for x in rows if lo <= x[8] <= hi)
            typical = ok[len(ok) // 2] if ok else 400
            # Order by the better-matching primer's position, as the tiling runs.
            def anchor(x):
                return x[0] if x[9] <= x[10] else x[3] - typical
            for k, x in enumerate(sorted(rows, key=anchor)):
                ls, st, en, re2, lb, l3, rb, r3, product, lmm, rmm = x
                sub = 0.52 if k % 2 == 0 else 0.14
                start, length = ls, re2 - ls
                site_lost = not lo <= product <= hi  # a primer's best site is elsewhere
                if site_lost:
                    start, length = anchor(x), typical
                violated = (l3 or r3 or lmm > a.max_mismatches or rmm > a.max_mismatches or site_lost)
                color = VIOLATION if violated else RAMP(norm(min(lb, rb)))
                ax.add_patch(plt.Rectangle((start, y0 + sub), length, 0.34, facecolor=color,
                                           edgecolor='white', lw=0.4, zorder=2))
            ax.text(-0.012, y0 + 0.5, label, transform=ax.get_yaxis_transform(), ha='right', va='center',
                    fontsize=8.5, color=INK)
            c = cover.get((s, gid, key))
            if c is not None:
                ax.text(1.008, y0 + 0.5, f'{100 * c:.0f}%', transform=ax.get_yaxis_transform(), ha='left',
                        va='center', fontsize=8.5, color=INK)
        ax.axvline(rs, color=INK2, lw=0.8, ls=(0, (3, 3)), zorder=1)
        ax.axvline(re_, color=INK2, lw=0.8, ls=(0, (3, 3)), zorder=1)
        ax.set_xlim(0, 10800)
        ax.set_ylim(0, n_tracks)
        ax.set_yticks([])
        ax.set_title(f'DENV{s}  {gid}', loc='left', fontsize=10, color=INK, pad=4)
        ax.tick_params(colors=INK2, labelsize=8, length=0)
        for side in ('top', 'right', 'left'):
            ax.spines[side].set_visible(False)
        ax.spines['bottom'].set_color('#bdbdbd')
        ax.grid(axis='x', color=GRID, lw=0.6, zorder=0)
    axes[-1].set_xlabel('Lab-genome position (bp); dashed: target region', fontsize=9, color=INK2)
    fig.text(1.0, 0.995, f'coverage at\njoint bound ≥ {a.threshold:g}', ha='right', va='top', fontsize=8,
             color=INK2)
    fig.tight_layout(rect=(0.03, 0.04, 0.97, 0.985), h_pad=1.2)
    cax = fig.add_axes([0.18, 0.012, 0.3, 0.008])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=RAMP), cax=cax, orientation='horizontal')
    cb.set_label('amplicon joint bound (min of its two primers)', fontsize=8, color=INK2)
    cb.ax.tick_params(labelsize=7.5, colors=INK2, length=0)
    cb.outline.set_visible(False)
    fig.patches.append(plt.Rectangle((0.55, 0.012), 0.015, 0.008, transform=fig.transFigure, color=VIOLATION))
    fig.text(0.57, 0.016, "a primer has a 3'-terminal mismatch or > 2 mismatches (dpro's rule), or no matching site", fontsize=8,
             color=INK2, va='center')
    prefix = a.prefix or str(Path(a.root) / 'eval-coverage')
    for ext in ('png', 'svg'):
        fig.savefig(f'{prefix}.{ext}', dpi=200, bbox_inches='tight')
        print(f'{prefix}.{ext}')


if __name__ == '__main__':
    main()
