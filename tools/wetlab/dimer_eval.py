#!/usr/bin/env python3
"""Primer-dimer evaluation of panels with one external tool (primer3-py), same rules for all.

  python3 tools/wetlab/dimer_eval.py --run-prefix RUN --args DPRO.args --out PREFIX
      [--panel NAME=BED ...] [--artic-panel NAME=BED ...] [--pool-nm 200] [--draws 20]

Every pair of primers in the same pool (self pairs included) is scored with primer3-py
(libthal), at the args file's salts and each panel's per-primer concentration
(pool-nm / primers per pool, as bound_eval.py):
  end_tm>47   3'-anchored duplex Tm (calc_end_stability, either primer's 3' end) above 47 C:
              Primer3's default PRIMER_MAX_SELF_END_TH / PRIMER_PAIR_MAX_COMPL_END_TH;
              extendable dimers
  any_tm>47   duplex Tm anywhere (calc_heterodimer) above 47 C: Primer3's default
              PRIMER_MAX_SELF_ANY_TH / PRIMER_PAIR_MAX_COMPL_ANY_TH
  affected    primers in any pair bound above --bound-cutoff (default 1e-4 = 0.01%) at
              --dimer-temp (default: the args file's dimer_min_temp, else 58 C), from the
              plain duplex dG (two-state, both strands at the panel's concentration); dpro's
              cutoff, without its topology weighting
  3'-3' rule  pairs breaking dpro's hard 3' rules: a perfect 3'-3' match of >= 3 nt, or a
              3'-3' overlap of >= 5 nt with at most 1 mismatch (dpro's own heuristic)
  worst_dg    most negative pair dG (kcal/mol) at --dimer-temp; max_end_tm: highest
              3'-anchored Tm
Panels as in bound_eval.py: --panel / --artic-panel BEDs (pools from column 5), plus
top-binding and random panels from RUN's final candidate sets (windows alternate pools).
Writes PREFIX.tsv (per panel/draw), PREFIX.pairs.tsv (per pair) and prints a summary.
"""
import argparse
import math
import random
import re
import statistics
import sys
from pathlib import Path

import primer3

sys.path.insert(0, str(Path(__file__).resolve().parent))
from baselines import revcomp, windows  # noqa: E402
from olivar_params import args_file  # noqa: E402


def bed_pools(path, artic):
    """[(pool, left_oligo, right_oligo)] per amplicon; oligos 5'->3' as ordered."""
    amps = {}
    for line in Path(path).read_text().splitlines():
        f = line.split('\t')
        if len(f) < 7 or line.startswith(('#', 'track')):
            continue
        m = re.search(r'_(\d+)_(LEFT|RIGHT)(?:_.*)?$', f[3])
        if not m:
            continue
        a = amps.setdefault(int(m.group(1)), {'pool': f[4].strip()})
        seq = f[6].strip().upper()
        if m.group(2) == 'RIGHT' and not artic:
            seq = revcomp(seq)  # dpro BEDs give right primers in template orientation
        a.setdefault(m.group(2), seq)
    return [(a['pool'], a['LEFT'], a['RIGHT']) for _, a in sorted(amps.items()) if 'LEFT' in a and 'RIGHT' in a]


def three_prime_rule(a, b, perfect=3, window=5):
    """dpro's Thal::dimer_forbidden_reason: True if the pair breaks a hard 3' rule."""
    shortest = min(len(a), len(b))
    for k in range(perfect, shortest + 1):
        if a[-k:] == revcomp(b[-k:]):
            return True
    for k in range(window, shortest + 1):
        mismatches = 0
        for t in range(k):
            x, y = a[len(a) - k + t], b[len(b) - 1 - t]
            mismatches += x == 'N' or revcomp(y) != x
            if mismatches > 1:
                break
        if mismatches <= 1:
            return True
    return False


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run-prefix', required=True)
    ap.add_argument('--args', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--panel', action='append', default=[], metavar='NAME=BED')
    ap.add_argument('--artic-panel', action='append', default=[], metavar='NAME=BED')
    ap.add_argument('--pool-nm', type=float, default=200.0)
    ap.add_argument('--bound-cutoff', type=float, default=1e-4)
    ap.add_argument('--dimer-temp', type=float)
    ap.add_argument('--tm-limit', type=float, default=47.0)
    ap.add_argument('--draws', type=int, default=20)
    ap.add_argument('--seed', type=int, default=1)
    a = ap.parse_args()
    v = args_file(a.args)
    mv, dv, dntp = float(v.get('mv', 50)), float(v.get('dv', 1.5)), float(v.get('dntp', 0.6))
    temp = a.dimer_temp if a.dimer_temp is not None else float(v.get('dimer_min_temp', 58))
    t_k = temp + 273.15

    panels = []
    for item in a.panel:
        name, _, path = item.partition('=')
        panels.append((name, '.', bed_pools(path, False)))
    for item in a.artic_panel:
        name, _, path = item.partition('=')
        panels.append((name, '.', bed_pools(path, True)))
    cands = windows(a.run_prefix)

    def from_windows(pairs):
        return [(str(k % 2 + 1), left, revcomp(right)) for k, (left, right) in enumerate(pairs)]
    panels.append(('top-binding', '.', from_windows([max(w, key=lambda p: p[2])[:2] for w in cands])))
    rng = random.Random(a.seed)
    for draw in range(1, a.draws + 1):
        panels.append(('random', str(draw), from_windows([rng.choice(w)[:2] for w in cands])))

    cache = {}

    def pair(x, y, conc):
        key = (min(x, y), max(x, y), conc)
        if key not in cache:
            kw = dict(mv_conc=mv, dv_conc=dv, dntp_conc=dntp, dna_conc=conc, temp_c=temp)
            h = primer3.bindings.calc_heterodimer(x, y, **kw)
            e = max(primer3.bindings.calc_end_stability(x, y, **kw).tm,
                    primer3.bindings.calc_end_stability(y, x, **kw).tm)
            if h.structure_found:
                dg = h.dh - t_k * h.ds
                c = conc * 1e-9
                if x == y:  # homodimer: Kd*x = (c - 2x)^2
                    kd = math.exp(dg / (1.98720 * t_k))
                    b = 4 * c + kd
                    xd = (b - math.sqrt(max(b * b - 16 * c * c, 0.0))) / 8
                    frac = 2 * xd / c
                else:  # heterodimer, both at c
                    kd = math.exp(dg / (1.98720 * t_k))
                    b = 2 * c + kd
                    frac = (b - math.sqrt(max(b * b - 4 * c * c, 0.0))) / 2 / c
                cache[key] = (dg / 1000, h.tm, e, frac, three_prime_rule(x, y))
            else:
                cache[key] = (0.0, -999.0, e, 0.0, three_prime_rule(x, y))
        return cache[key]

    rows = ['panel\tdraw\tprimers\tconc_nM\tpairs\tend_tm_over\tany_tm_over\taffected_primers\t'
            'three_prime_rule_pairs\tworst_dg_kcal\tmax_end_tm']
    results = {}
    pair_rows = ['panel\tdraw\tpool\tprimer_a\tprimer_b\tdg_kcal\tfraction_bound\tany_tm\tend_tm\tthree_prime_rule']
    for name, draw, amps in panels:
        conc = a.pool_nm / (len(amps) * 2 / 2)
        pools = {}
        for pool, left, right in amps:
            pools.setdefault(pool, []).extend([left, right])
        n_pairs = end_over = any_over = rule3 = 0
        affected = set()
        worst, max_end = 0.0, -999.0
        for pool, oligos in pools.items():
            for i in range(len(oligos)):
                for j in range(i, len(oligos)):
                    dg, tm, end_tm, frac, broke = pair(oligos[i], oligos[j], conc)
                    pair_rows.append(f'{name}\t{draw}\t{pool}\t{oligos[i]}\t{oligos[j]}\t{dg:.3f}\t{frac:.4g}\t'
                                     f'{tm:.1f}\t{end_tm:.1f}\t{int(broke)}')
                    n_pairs += 1
                    rule3 += broke
                    max_end = max(max_end, end_tm)
                    end_over += end_tm > a.tm_limit
                    any_over += tm > a.tm_limit
                    worst = min(worst, dg)
                    if frac > a.bound_cutoff:
                        affected.update({(pool, i), (pool, j)})
        stats = (2 * len(amps), conc, n_pairs, end_over, any_over, len(affected), worst, rule3, max_end)
        rows.append(f'{name}\t{draw}\t{stats[0]}\t{conc:.3f}\t{n_pairs}\t{end_over}\t{any_over}\t'
                    f'{len(affected)}\t{rule3}\t{worst:.2f}\t{max_end:.1f}')
        results.setdefault(name, []).append(stats)
    Path(a.out + '.tsv').write_text('\n'.join(rows) + '\n')
    Path(a.out + '.pairs.tsv').write_text('\n'.join(pair_rows) + '\n')

    def cell(vals, fmt):
        return fmt.format(vals[0]) if len(vals) == 1 else \
            fmt.format(statistics.mean(vals)) + ' [' + fmt.format(min(vals)) + ' to ' + fmt.format(max(vals)) + ']'
    table = [['Panel', 'Primers', 'nM each', f"3'-end Tm > {a.tm_limit:g} C", f'Any Tm > {a.tm_limit:g} C',
              f'Affected (> {a.bound_cutoff:g} bound)', "3'-3' rule pairs", 'Worst dG (kcal/mol)',
              "Max 3'-end Tm (C)"]]
    for name, got in results.items():
        table.append([name + (f' (n={len(got)})' if len(got) > 1 else ''), cell([g[0] for g in got], '{}'),
                      cell([g[1] for g in got], '{:.2f}'), cell([g[3] for g in got], '{}' if len(got) == 1 else '{:.1f}'),
                      cell([g[4] for g in got], '{}' if len(got) == 1 else '{:.1f}'),
                      cell([g[5] for g in got], '{}' if len(got) == 1 else '{:.1f}'),
                      cell([g[7] for g in got], '{}' if len(got) == 1 else '{:.1f}'),
                      cell([g[6] for g in got], '{:.1f}'), cell([g[8] for g in got], '{:.1f}')])
    widths = [max(len(r[i]) for r in table) for i in range(len(table[0]))]
    rule = '-' * (sum(widths) + 2 * (len(widths) - 1))
    print(f'Dimers (primer3-py libthal; same-pool pairs incl. self; dG and bound at {temp:g} C)')
    print(rule)
    for i, r in enumerate(table):
        print('  '.join(c.ljust(w) if j == 0 else c.rjust(w) for j, (c, w) in enumerate(zip(r, widths))))
        if i == 0:
            print(rule)
    print(rule)


if __name__ == '__main__':
    main()
