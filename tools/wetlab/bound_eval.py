#!/usr/bin/env python3
"""Evaluate panels on genomes by fraction bound (thermodynamics, same model for every panel).

  python3 tools/wetlab/bound_eval.py --run-prefix RUN --genomes LAB.fasta --args DPRO.args
      --out PREFIX [--panel NAME=BED ...] [--artic-panel NAME=BED ...] [--pool-nm 200]
      [--draws 20] [--seed 1]

Per primer and genome: the best-matching site (fewest mismatches, + strand; right primers
in template orientation, as in validate_panel.py), then the fraction of primer bound to that
site from bin/eval-binding (dpro's libthal model: Thal::compute_target_fraction_bound) at the
args file's binding temperature and salts. As in dpro's design, a site with more than
--max-3prime-mismatches (0) mismatches in the 3'-terminal --three-prime-window (5) nt binds 0
(no extension). Ambiguous genome bases count as mismatches. Concentration: each panel's
primers share --pool-nm per pool, so a primer gets pool-nm / (primers in the panel / 2) nM
(a panel with more primers has less of each); --dna fixes one value for all panels instead.
Per amplicon: joint bound = min(left, right); 0 if the two sites do not give a product
within [min - 30, max + 30] bp of the args file's amplicon length.
Panels: --panel (dpro BEDs), --artic-panel (ARTIC/Olivar BEDs), plus top-binding and --draws
random panels from RUN's final candidate sets (as baselines.py).
Writes PREFIX.amplicons.tsv (per amplicon) and PREFIX.tsv (per panel/draw and genome) and
prints a summary: mean and median joint bound, and amplicons below 0.1 and 0.01.

Coverage (PREFIX.coverage.tsv, printed): per panel and genome, the fraction of the target
region covered by the inserts [left site end, right site start) of the amplicons predicted to
amplify, for each rule:
  bound>=T    joint bound >= T (T in --taus)
  mm<=K       both primers clean in the 3'-terminal window and at most K mismatches in total
              (K in 0, 1, 2), product size in range
The target region, per genome, spans the inserts of all named panels' amplicons with a
product in range (the widest extent, the same for every panel). Also: number of gaps and the
longest gap (bp). Random: mean and range over the draws.
--model primer3 computes dG with primer3-py (calc_heterodimer at the binding temperature; the
same libthal tables as dpro, through a separate code path) instead of bin/eval-binding.
"""
import argparse
import math
import random
import statistics
import subprocess
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from baselines import bed_panel, revcomp, windows  # noqa: E402
from olivar_params import args_file  # noqa: E402
from validate_panel import best_site, records, three_prime_mm  # noqa: E402

MISMATCH = {'A': 'C', 'C': 'A', 'G': 'T', 'T': 'G'}


def target_for(genome, pos, primer_tmpl, right):
    """(primer 5'->3', target 5'->3', ambiguous bases) for a site in template orientation."""
    n = len(primer_tmpl)
    site = genome[pos:pos + n]
    primer = revcomp(primer_tmpl) if right else primer_tmpl
    target = site if right else revcomp(site)
    # target[j] pairs with primer[n - 1 - j]; an ambiguous base becomes a mismatch.
    fixed, ambiguous = [], 0
    for j, base in enumerate(target):
        if base in 'ACGT':
            fixed.append(base)
        else:
            ambiguous += 1
            fixed.append(MISMATCH[revcomp(primer[n - 1 - j])])
    return primer, ''.join(fixed), ambiguous


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--run-prefix', required=True)
    ap.add_argument('--genomes', required=True)
    ap.add_argument('--args', required=True, help='dpro args file (temperature, salts, amplicon length)')
    ap.add_argument('--out', required=True)
    ap.add_argument('--panel', action='append', default=[], metavar='NAME=BED')
    ap.add_argument('--artic-panel', action='append', default=[], metavar='NAME=BED')
    ap.add_argument('--pool-nm', type=float, default=200.0,
                    help='total primer concentration per pool (nM), split over its primers')
    ap.add_argument('--dna', type=float, help='fixed nM per primer for every panel (overrides --pool-nm)')
    ap.add_argument('--three-prime-window', type=int)
    ap.add_argument('--max-3prime-mismatches', type=int)
    ap.add_argument('--draws', type=int, default=20)
    ap.add_argument('--seed', type=int, default=1)
    ap.add_argument('--taus', default='0.01,0.05,0.1,0.3')
    ap.add_argument('--temp', type=float, help="binding temperature (C); default: the args file's binding_temp")
    ap.add_argument('--model', choices=('dpro', 'primer3'), default='dpro')
    ap.add_argument('--eval-binding', default=str(Path(__file__).resolve().parents[2] / 'bin/eval-binding'))
    a = ap.parse_args()
    v = args_file(a.args)
    temp = a.temp if a.temp is not None else float(v.get('binding_temp', 60))
    window = a.three_prime_window or int(v.get('pair_3prime_window', 5))
    max3 = a.max_3prime_mismatches if a.max_3prime_mismatches is not None else int(v.get('pair_max_3prime_mismatches', 0))
    lo = int(v.get('amplicon_min_length', 380)) - 30
    hi = int(v.get('amplicon_max_length', 420)) + 30

    panels = []
    for item in a.panel:
        name, _, path = item.partition('=')
        panels.append((name, '.', bed_panel(path)))
    for item in a.artic_panel:
        name, _, path = item.partition('=')
        panels.append((name, '.', bed_panel(path, artic=True)))
    cands = windows(a.run_prefix)
    panels.append(('top-binding', '.', [max(w, key=lambda p: p[2])[:2] for w in cands]))
    rng = random.Random(a.seed)
    for draw in range(1, a.draws + 1):
        panels.append(('random', str(draw), [rng.choice(w)[:2] for w in cands]))
    genomes = dict(records(a.genomes))

    def conc_of(panel):
        return a.dna if a.dna else a.pool_nm / (len(panel) * 2 / 2)

    # Sites for every primer and genome, then one eval-binding batch per concentration.
    sites, queries = {}, {}
    for _, _, panel in panels:
        conc = conc_of(panel)
        for left, right in panel:
            for gid, genome in genomes.items():
                for seq, is_right in ((left, False), (right, True)):
                    key = (gid, seq, is_right)
                    if key not in sites:
                        pos, mm = best_site(genome, seq)
                        primer, target, amb = target_for(genome, pos, seq, is_right)
                        # Ambiguous genome bases count as mismatches (validate_panel rule).
                        mm3 = three_prime_mm(genome, pos, seq, window, is_right)
                        sites[key] = (pos, mm, mm3, primer, target)
                    _, _, _, primer, target = sites[key]
                    queries.setdefault((primer, target, conc), None)
    by_conc = {}
    for q in queries:
        by_conc.setdefault(q[2], []).append(q)
    def primer3_binding(order, conc):
        import primer3
        out = []
        t_k = temp + 273.15
        c = conc * 1e-9
        for p, t, _ in order:
            r = primer3.bindings.calc_heterodimer(p, t, mv_conc=float(v.get('mv', 50)),
                                                  dv_conc=float(v.get('dv', 1.5)),
                                                  dntp_conc=float(v.get('dntp', 0.6)),
                                                  dna_conc=conc, temp_c=temp)
            if not r.structure_found:
                out.append((0.0, 0.0))
                continue
            dg = r.dh - t_k * r.ds
            # Two-state heterodimer, both strands at c (dpro's convention): Kd*x = (c-x)^2.
            kd = math.exp(dg / (1.98720 * t_k))
            b = 2 * c + kd
            x = (b - math.sqrt(max(b * b - 4 * c * c, 0.0))) / 2
            out.append((dg, x / c))
        return out

    for conc, order in by_conc.items():
        if a.model == 'primer3':
            for q, value in zip(order, primer3_binding(order, conc)):
                queries[q] = value
            continue
        run = subprocess.run([a.eval_binding, '--temp', str(temp), '--dna', str(conc),
                              '--mv', v.get('mv', '50'), '--dv', v.get('dv', '1.5'),
                              '--dntp', v.get('dntp', '0.6')],
                             input=''.join(f'{p}\t{t}\n' for p, t, _ in order), text=True,
                             capture_output=True, cwd=Path(__file__).resolve().parents[2])  # primer3 config path is repo-relative
        if run.returncode:
            sys.exit(run.stderr)
        for q, line in zip(order, run.stdout.splitlines()):
            dg, frac = line.split('\t')
            queries[q] = (float(dg), float(frac))

    rows = ['panel\tdraw\tgenome\tamplicon\tconc_nM\tleft_mm\tleft_3p_mm\tleft_bound\tright_mm\t'
            'right_3p_mm\tright_bound\tproduct\tjoint_bound\tinsert_start\tinsert_end\tleft_site_start\tright_site_end']
    summary = ['panel\tdraw\tgenome\tamplicons\tconc_nM\tmean_joint\tmedian_joint\tbelow_0.1\tbelow_0.01']
    results = {}
    records_cov = {}  # (name, draw, gid) -> [(insert_start, insert_end, joint, lmm, l3, rmm, r3, ok_product)]
    for name, draw, panel in panels:
        conc = conc_of(panel)
        for gid, genome in genomes.items():
            joints = []
            amps = records_cov.setdefault((name, draw, gid), [])
            for k, (left, right) in enumerate(panel, 1):
                lpos, lmm, l3, lp, lt = sites[(gid, left, False)]
                rpos, rmm, r3, rp, rt = sites[(gid, right, True)]
                fl = queries[(lp, lt, conc)][1] if l3 <= max3 else 0.0
                fr = queries[(rp, rt, conc)][1] if r3 <= max3 else 0.0
                product = rpos + len(right) - lpos
                ok_product = lo <= product <= hi
                joint = min(fl, fr) if ok_product else 0.0
                joints.append(joint)
                amps.append((lpos + len(left), rpos, joint, lmm, l3, rmm, r3, ok_product))
                if True:  # every panel and draw (plots pool the random draws)
                    rows.append(f'{name}\t{draw}\t{gid}\t{k}\t{conc:.3f}\t{lmm}\t{l3}\t{fl:.4f}\t{rmm}\t'
                                f'{r3}\t{fr:.4f}\t{product}\t{joint:.4f}\t{lpos + len(left)}\t{rpos}\t{lpos}\t{rpos + len(right)}')
            stats = (len(joints), statistics.mean(joints), statistics.median(joints),
                     sum(j < 0.1 for j in joints), sum(j < 0.01 for j in joints))
            summary.append(f'{name}\t{draw}\t{gid}\t{stats[0]}\t{conc:.3f}\t{stats[1]:.4f}\t{stats[2]:.4f}\t'
                           f'{stats[3]}\t{stats[4]}')
            results.setdefault((name, gid), []).append(stats)
    Path(a.out + '.amplicons.tsv').write_text('\n'.join(rows) + '\n')

    # ---- Coverage of the target region by inserts of amplicons predicted to amplify.
    taus = [float(x) for x in a.taus.split(',')]
    rules = [(f'bound>={t:g}', (lambda t: lambda r: r[2] >= t)(t)) for t in taus] + \
            [(f'mm<={k}', (lambda k: lambda r: r[7] and r[4] <= max3 and r[6] <= max3
                           and r[3] <= k and r[5] <= k)(k)) for k in (0, 1, 2)]
    named = [n for n, d, _ in panels if d == '.' and n not in ('top-binding',)]
    region = {}
    for gid in genomes:
        spans = [(s_, e_) for n in named for s_, e_, *_rest in records_cov[(n, '.', gid)]
                 if _rest[-1] and e_ > s_]
        region[gid] = (min(s_ for s_, _ in spans), max(e_ for _, e_ in spans))

    def coverage(amps, rule, gid):
        rs, re_ = region[gid]
        ivs = sorted((max(s_, rs), min(e_, re_)) for s_, e_, *rest in amps
                     if rule((s_, e_, *rest)) and min(e_, re_) > max(s_, rs))
        covered, gaps, longest, cur = 0, 0, 0, rs
        for s_, e_ in ivs:
            if s_ > cur:
                gaps += 1
                longest = max(longest, s_ - cur)
            if e_ > cur:
                covered += e_ - max(s_, cur)
                cur = e_
        if cur < re_:
            gaps += 1
            longest = max(longest, re_ - cur)
        return covered / (re_ - rs), gaps, longest

    cov_rows = ['panel\tdraw\tgenome\tmodel\trule\tregion_start\tregion_end\tcoverage\tgaps\tlongest_gap_bp']
    cov = {}
    for (name, draw, gid), amps in records_cov.items():
        for label, rule in rules:
            c, g, lg = coverage(amps, rule, gid)
            cov_rows.append(f'{name}\t{draw}\t{gid}\t{a.model}\t{label}\t{region[gid][0]}\t{region[gid][1]}\t'
                            f'{c:.4f}\t{g}\t{lg}')
            cov.setdefault((name, gid, label), []).append((c, g, lg))
    Path(a.out + '.coverage.tsv').write_text('\n'.join(cov_rows) + '\n')
    Path(a.out + '.tsv').write_text('\n'.join(summary) + '\n')

    def cell(values, fmt):
        if len(values) == 1:
            return fmt.format(values[0])
        return fmt.format(statistics.mean(values)) + ' [' + fmt.format(min(values)) + '-' + fmt.format(max(values)) + ']'

    table = [['Panel', 'Genome', 'Amplicons', 'Mean joint bound', 'Median', '< 0.1', '< 0.01']]
    names = list(dict.fromkeys(n for n, _, _ in panels))
    for gid in genomes:
        for name in names:
            got = results[(name, gid)]
            table.append([name + (f' (n={len(got)})' if len(got) > 1 else ''), gid, cell([g[0] for g in got], '{}'),
                          cell([g[1] for g in got], '{:.3f}'), cell([g[2] for g in got], '{:.3f}'),
                          cell([g[3] for g in got], '{}' if len(got) == 1 else '{:.1f}'),
                          cell([g[4] for g in got], '{}' if len(got) == 1 else '{:.1f}')])
    widths = [max(len(r[i]) for r in table) for i in range(len(table[0]))]
    rule = '-' * (sum(widths) + 2 * (len(widths) - 1))
    concs = ', '.join(f'{n} {conc_of(p):.2f} nM' for n, d, p in panels if d in ('.', '1'))
    print(f'Fraction bound at {temp:g} C (dpro libthal model; 0 with > {max3} mismatches in the '
          f'3\'-terminal {window} nt); per primer: {concs}')
    print(rule)
    for i, r in enumerate(table):
        print('  '.join(c.ljust(w) if j < 2 else c.rjust(w) for j, (c, w) in enumerate(zip(r, widths))))
        if i == 0:
            print(rule)
    print(rule)

    labels = [lb for lb, _ in rules]
    names = list(dict.fromkeys(n for n, _, _ in panels))
    ctable = [['Panel', 'Genome'] + labels + ['Gaps / longest (bp) at bound>=0.1']]
    for gid in genomes:
        for name in names:
            cells = []
            for lb in labels:
                vals = [x[0] for x in cov[(name, gid, lb)]]
                cells.append(f'{100 * statistics.mean(vals):.1f}' + ('' if len(vals) == 1 else
                             f' [{100 * min(vals):.0f}-{100 * max(vals):.0f}]'))
            g = cov.get((name, gid, 'bound>=0.1'))
            gl = (f'{statistics.mean(x[1] for x in g):.1f} / {statistics.mean(x[2] for x in g):.0f}'
                  if g else '-')
            ctable.append([name + (' (mean)' if name == 'random' else ''), gid] + cells + [gl])
    widths = [max(len(r[i]) for r in ctable) for i in range(len(ctable[0]))]
    crule = '-' * (sum(widths) + 2 * (len(widths) - 1))
    print(f'\nPredicted coverage of the target region (%), model {a.model}')
    print(crule)
    for i, r in enumerate(ctable):
        print('  '.join(c.ljust(w) if j < 2 else c.rjust(w) for j, (c, w) in enumerate(zip(r, widths))))
        if i == 0:
            print(crule)
    print(crule)


if __name__ == '__main__':
    main()
