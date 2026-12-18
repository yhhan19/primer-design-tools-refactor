#!/usr/bin/env python3
"""Distributions of dimer dG, dimer fraction bound and primer-template joint bound, per method.

  python3 tools/wetlab/plot_distributions.py results/wetlab-v3 [--prefix PREFIX]

Reads denvN/denvN.dimers.pairs.tsv (dimer_eval.py) and denvN/denvN.bound.amplicons.tsv
(bound_eval.py) for N = 1..4 and pools them per method (random: all draws).
Three figures, each as PNG and SVG (PREFIX = --prefix, default <root>/eval):
  PREFIX-dimer-dg.png     share of same-pool pairs with dimer dG <= x at 58 C (log y)
  PREFIX-dimer-bound.png  share of pairs with dimer fraction bound >= x (log-log)
  PREFIX-binding.png      share of amplicons with joint bound >= x on the lab genomes
"""
import argparse
import csv
from pathlib import Path

import matplotlib
matplotlib.use('Agg')
matplotlib.rcParams['svg.fonttype'] = 'none'  # keep text editable in SVGs
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

METHODS = [('dpro', 'Δ-PRO', '#257de0', '-'), ('olivar', 'Olivar', '#f47230', '-'),
           ('greedy', 'Greedy', '#00b894', '-'), ('random', 'Random (20 draws)', '#f2a600', '-'),
           ('top-binding', 'Top-binding (reference)', '#ee7fac', '--')]
INK, INK2, GRID = '#1f1f1f', '#6b6b6b', '#e6e6e6'


def load(root, name, cols):
    out = {m: {c: [] for c in cols} for m, *_ in METHODS}
    for s in (1, 2, 3, 4):
        path = Path(root) / f'denv{s}' / f'denv{s}.{name}'
        with path.open() as stream:
            for r in csv.DictReader(stream, delimiter='\t'):
                if r['panel'] in out:
                    for c in cols:
                        out[r['panel']][c].append(float(r[c]))
    return {m: {c: np.array(v) for c, v in d.items()} for m, d in out.items()}


def style(ax, title, xlabel, ylabel):
    ax.set_title(title, loc='left', fontsize=11, color=INK, pad=8)
    ax.set_xlabel(xlabel, fontsize=9.5, color=INK2)
    ax.set_ylabel(ylabel, fontsize=9.5, color=INK2)
    ax.tick_params(colors=INK2, labelsize=8.5, length=0)
    ax.grid(True, color=GRID, linewidth=0.8)
    ax.set_axisbelow(True)
    for side in ('top', 'right'):
        ax.spines[side].set_visible(False)
    for side in ('left', 'bottom'):
        ax.spines[side].set_color('#bdbdbd')


def finish(fig, ax, out, note):
    handles, labels = ax.get_legend_handles_labels()
    fig.legend(handles, labels, loc='upper center', ncol=3, frameon=False, fontsize=9,
               bbox_to_anchor=(0.5, 1.0), labelcolor=INK)
    fig.text(0.01, -0.06, note, fontsize=7.5, color=INK2, wrap=True)
    fig.tight_layout(rect=(0, 0, 1, 0.88))
    fig.savefig(out, dpi=200, bbox_inches='tight')
    svg = out[:-4] + '.svg'
    fig.savefig(svg, bbox_inches='tight')  # vector copy for papers and slides
    plt.close(fig)
    print(out)
    print(svg)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('root')
    ap.add_argument('--prefix', help='output prefix (default <root>/eval)')
    a = ap.parse_args()
    prefix = a.prefix or str(Path(a.root) / 'eval')
    dimers = load(a.root, 'dimers.pairs.tsv', ['dg_kcal', 'fraction_bound'])
    bound = load(a.root, 'bound.amplicons.tsv', ['joint_bound'])
    pooled = 'Pooled over the DENV1–4 panels; random over all 20 draws. '

    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    for key, label, color, ls in METHODS:
        dg = np.sort(dimers[key]['dg_kcal'])
        ax.step(dg, np.arange(1, len(dg) + 1) / len(dg), where='post', color=color, lw=1.8, ls=ls, label=label)
    style(ax, 'Dimer ΔG, strong tail', 'ΔG at 58 °C (kcal/mol)', 'Share of same-pool pairs with ΔG ≤ x')
    ax.set_xlim(-8.5, -2)
    ax.set_yscale('log')
    ax.axvline(-6.33, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.text(-6.25, 0.5, '0.01% bound\nat 6.67 nM', fontsize=8, color=INK2, va='top')
    finish(fig, ax, prefix + '-dimer-dg.png',
           pooled + 'All same-pool primer pairs incl. self, primer3-py (libthal).')

    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    xs = np.logspace(-9, -1, 400)
    for key, label, color, ls in METHODS:
        fb = np.sort(dimers[key]['fraction_bound'])
        share = 1 - np.searchsorted(fb, xs, side='left') / len(fb)
        ax.plot(xs, np.where(share > 0, share, np.nan), color=color, lw=1.8, ls=ls, label=label)
    style(ax, 'Dimer fraction bound, tail', 'Fraction bound at 58 °C', 'Share of same-pool pairs ≥ x')
    ax.set_xscale('log')
    ax.set_yscale('log')
    ax.set_xlim(1e-9, 1e-2)
    ax.axvline(1e-4, color=INK2, lw=1, ls=(0, (4, 3)))
    ax.text(1.2e-4, 0.5, '0.01%\ncutoff', fontsize=8, color=INK2, va='top')
    finish(fig, ax, prefix + '-dimer-bound.png',
           pooled + "Each panel's per-primer concentration: 200 nM per pool / primers per pool.")

    fig, ax = plt.subplots(figsize=(5.6, 4.2))
    xs2 = np.linspace(0.001, 1, 500)  # from 0.001: amplicons bound 0 drop out at once
    for key, label, color, ls in METHODS:
        jb = np.sort(bound[key]['joint_bound'])
        ax.plot(xs2, 1 - np.searchsorted(jb, xs2, side='left') / len(jb), color=color, lw=1.8, ls=ls, label=label)
    style(ax, 'Primer–template binding on lab genomes', 'Joint bound fraction (3′-aware)', 'Share of amplicons ≥ x')
    ax.set_xlim(0, 0.9)
    ax.set_ylim(0, 1)
    finish(fig, ax, prefix + '-binding.png',
           pooled + '7 lab genomes, 60 °C; 0 for a 3′-terminal mismatch or a product outside 350–450 bp.')


if __name__ == '__main__':
    main()
