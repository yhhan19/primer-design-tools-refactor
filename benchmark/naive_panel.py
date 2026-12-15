#!/usr/bin/env python3
"""Naive (non-optimized) tiled-amplicon panel for benchmarking Δ-PRO.

Uses the same settings as a Δ-PRO run (its saved .args file, Δ-PRO defaults for
missing keys, CLI overrides last) but none of its optimization:

  1. Template = Δ-PRO's MSA consensus (most frequent non-gap base per column);
     all-gap columns are dropped.
  2. Layout, --layout greedy (default): walk along the template, taking Primer3's
     top pair at each step; each next left primer must end before the previous
     right primer starts, so inserts tile without gaps (see greedy_walk).
     --layout grid: fixed windows every (amplicon_max_length - 2*pdr_length -
     overlap) bases, last one flush with the end; a window with no pair is a gap.
     Pools alternate 1/2.
  3. Primer3 top pair only (PRIMER_NUM_RETURN=1), product size
     amplicon_min_length..amplicon_max_length, Δ-PRO's Primer3 and salt / dNTP /
     oligo settings. Primer3's own per-pair checks stay at their defaults.
     Only the consensus and Primer3's penalty are used: no variation, no binding
     filter, no dimer step.

Outputs (prefix -o):
  <prefix>.bed            primer BED, oligos 5'->3', MSA-column coordinates
  <prefix>.primers.tsv    per-primer details + binding on the design MSA
  <prefix>.failed.tsv     uncovered spans and Primer3's explain strings
  <prefix>.settings.json  every setting actually used
  <prefix>.panel.png/.svg layout figure (unless --no-plot)

Binding (reported, never used to pick primers) follows Δ-PRO's pair rule:
<= pair_max_mismatches mismatches and <= pair_max_3prime_mismatches in the
pair_3prime_window 3'-terminal bases; gaps inside the site count as mismatches;
sequences with N/ambiguity in the site or with the site in a terminal gap are
non-evaluable.

Run outside the repo root (the repo's primer3/ folder shadows primer3-py):
  cd /tmp && python3 /path/to/benchmark/naive_panel.py -i train.msa.fasta \
      --args runs/denv1/dpro-pb/seed1/dpro.args -o runs/denv1/naive/seed1/naive
"""
import argparse
import csv
import json
import sys
from pathlib import Path

import numpy as np

try:
    import primer3
    import primer3.bindings
except ImportError:  # pragma: no cover
    sys.exit('primer3-py is required (pip install primer3-py); run outside the repo root.')

# Δ-PRO defaults (src/utility.hpp, Args) for the keys this script uses.
DEFAULTS = {
    'input_file': '',
    'amplicon_min_length': 252,
    'amplicon_max_length': 420,
    'pdr_length': 40,
    'mv': 50.0, 'dv': 1.5, 'dntp': 0.6, 'dna': 200.0,
    'p3_opt_size': 20, 'p3_min_size': 18, 'p3_max_size': 25,
    'p3_opt_tm': 60.0, 'p3_min_tm': 57.0, 'p3_max_tm': 63.0,
    'p3_min_gc': 40.0, 'p3_max_gc': 60.0,
    'pair_max_mismatches': 2, 'pair_max_3prime_mismatches': 0, 'pair_3prime_window': 5,
}
# Legacy key names Δ-PRO still accepts (src/main.cpp), for the keys above.
LEGACY = {'len_amp': 'amplicon_max_length', 'len_amp_min': 'amplicon_min_length',
          'len_PDR': 'pdr_length', 'dna_conc': 'dna'}


def read_args_file(path):
    """Parse a Δ-PRO args file (`key = value`, # comments); keep only used keys."""
    out = {}
    for line in open(path):
        line = line.split('#', 1)[0].strip()
        if not line:
            continue
        key, eq, val = line.partition('=')
        if not eq:
            raise ValueError(f'Malformed args line: {line!r}')
        key = LEGACY.get(key.strip(), key.strip())
        if key in DEFAULTS:
            kind = type(DEFAULTS[key])
            out[key] = val.strip() if kind is str else kind(float(val)) if kind is int else float(val)
    return out


def read_fasta(path):
    names, seqs, buf = [], [], []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if buf:
                seqs.append(''.join(buf))
            names.append(line[1:].split()[0])
            buf = []
        elif line:
            buf.append(line.upper())
    if buf:
        seqs.append(''.join(buf))
    if len({len(s) for s in seqs}) != 1:
        raise ValueError(f'{path}: sequences differ in length (not an MSA)')
    return names, seqs


def consensus(msa):
    """Δ-PRO's msa_consensus: most frequent non-gap byte; '-' only if a column is all gaps.
    Ties go to the lowest byte value, as in the C++ loop."""
    cons = []
    for col in range(msa.shape[1]):
        column = msa[:, col]
        column = column[column != ord('-')]
        if column.size == 0:
            cons.append('-')
            continue
        counts = np.bincount(column, minlength=128)
        cons.append(chr(int(np.argmax(counts))))
    return ''.join(cons)


def layout(n, amp_len, window, overlap):
    step = amp_len - 2 * window - overlap
    if step <= 0:
        raise ValueError(f'step {step} <= 0: amplicon {amp_len}, window {window}, overlap {overlap}')
    if n < amp_len:
        raise ValueError(f'template ({n}) shorter than one amplicon ({amp_len})')
    starts = list(range(0, n - amp_len + 1, step))
    if starts[-1] + amp_len < n:
        starts.append(n - amp_len)
    return [{'amplicon': i + 1, 'pool': 1 + i % 2, 'start': s, 'end': s + amp_len,
             'left_window': (s, window), 'right_window': (s + amp_len - window, window)}
            for i, s in enumerate(starts)]


def primer3_settings(a):
    return {
        'PRIMER_TASK': 'generic',
        'PRIMER_PICK_LEFT_PRIMER': 1, 'PRIMER_PICK_RIGHT_PRIMER': 1, 'PRIMER_PICK_INTERNAL_OLIGO': 0,
        'PRIMER_NUM_RETURN': 1,
        'PRIMER_OPT_SIZE': a['p3_opt_size'], 'PRIMER_MIN_SIZE': a['p3_min_size'],
        'PRIMER_MAX_SIZE': a['p3_max_size'],
        'PRIMER_OPT_TM': a['p3_opt_tm'], 'PRIMER_MIN_TM': a['p3_min_tm'], 'PRIMER_MAX_TM': a['p3_max_tm'],
        'PRIMER_MIN_GC': a['p3_min_gc'], 'PRIMER_MAX_GC': a['p3_max_gc'],
        'PRIMER_SALT_MONOVALENT': a['mv'], 'PRIMER_SALT_DIVALENT': a['dv'],
        'PRIMER_DNTP_CONC': a['dntp'], 'PRIMER_DNA_CONC': a['dna'],
        'PRIMER_MAX_NS_ACCEPTED': 0,
        'PRIMER_PRODUCT_SIZE_RANGE': [[a['amplicon_min_length'], a['amplicon_max_length']]],
    }


def pick(template, amp, settings):
    (ls, lw), (rs, rw) = amp['left_window'], amp['right_window']
    seq_args = {'SEQUENCE_ID': f"amp{amp['amplicon']}", 'SEQUENCE_TEMPLATE': template,
                'SEQUENCE_PRIMER_PAIR_OK_REGION_LIST': [[ls, lw, rs, rw]]}
    try:
        res = primer3.bindings.design_primers(seq_args, settings)
    except (OSError, ValueError) as err:
        return None, {'error': str(err)}
    explain = {k: res.get(f'PRIMER_{k.upper()}_EXPLAIN', '') for k in ('left', 'right', 'pair')}
    if res.get('PRIMER_PAIR_NUM_RETURNED', 0) == 0:
        return None, explain
    l_start, l_len = res['PRIMER_LEFT_0']
    r_end3, r_len = res['PRIMER_RIGHT_0']  # Primer3 reports the right primer's 3' (leftmost) base.
    r_start = r_end3 - r_len + 1
    pair = {'product': res['PRIMER_PAIR_0_PRODUCT_SIZE'], 'penalty': res['PRIMER_PAIR_0_PENALTY']}
    for side, start, length in (('LEFT', l_start, l_len), ('RIGHT', r_start, r_len)):
        key = f'PRIMER_{side}_0'
        pair[side] = {'start': start, 'end': start + length, 'sequence': res[f'{key}_SEQUENCE'],
                      'tm': res[f'{key}_TM'], 'gc': res[f'{key}_GC_PERCENT'], 'penalty': res[f'{key}_PENALTY']}
    return pair, explain


def greedy_walk(template, a, settings):
    """Greedy walk along the template (PrimalScheme-v1 style), Primer3 top pair at each step.

    Amplicon 1: left primer in [0, W) (slid forward by W until Primer3 returns a pair).
    Amplicon i+1: left primer must end before amplicon i's right primer starts (no gap
    between inserts), must start after amplicon i-1 (same pool) ends and after amplicon
    i's left primer, and its right primer must start after amplicon i's (progress).
    Primer3 first searches the W-nt window ending at amplicon i's right primer, then the
    whole allowed span. If both fail, the gap is recorded and the search
    slides forward from there in W-nt steps. Stops once a right primer ends within W of
    the template end. W = pdr_length.
    """
    n, W = len(template), a['pdr_length']
    amin, amax, pmin = a['amplicon_min_length'], a['amplicon_max_length'], a['p3_min_size']
    entries, calls = [], 0

    def attempt(ls, lw, right_from):
        nonlocal calls
        ls, lw = max(0, ls), min(lw, n - max(0, ls))
        if lw < pmin or ls + amin > n or right_from >= n:
            return None, {'error': 'no room'}
        r_end = min(n, ls + lw + amax)
        calls += 1
        return pick(template, {'amplicon': len(entries) + 1, 'left_window': (ls, lw),
                               'right_window': (right_from, r_end - right_from)}, settings)

    def forward(from_pos):
        explain, ls = {}, from_pos
        while ls + amin <= n:
            pair, explain = attempt(ls, W, ls)
            if pair:
                return pair, explain
            ls += W
        return None, explain

    prev = prev2 = None
    k = 0
    while True:
        if prev is None:
            pair, explain = forward(0)
            gap_from = 0
        else:
            r = prev['RIGHT']['start']
            # Same-pool amplicons (i-1, i+1) must not overlap; nor may the new left primer
            # overlap the previous one.
            left_end = max(prev['LEFT']['end'], prev2['RIGHT']['end'] if prev2 else 0)
            ls = max(r - W, left_end)
            pair, explain = attempt(ls, r - ls, r + 1)
            if pair is None and r - left_end < pmin:
                explain = {'error': 'no room between same-pool neighbours'}
            elif pair is None and ls > left_end:
                pair, explain = attempt(left_end, r - left_end, r + 1)
            gap_from = r
            if pair is None:
                pair, explain = forward(r)
                end = pair['LEFT']['end'] if pair else n
                entries.append({'amplicon': None, 'pool': None, 'start': gap_from, 'end': end,
                                'pair': None, 'explain': explain, 'label': 'gap'})
        if pair is None:
            if prev is None:
                entries.append({'amplicon': None, 'pool': None, 'start': 0, 'end': n, 'pair': None,
                                'explain': explain, 'label': 'gap'})
            break
        k += 1
        entries.append({'amplicon': k, 'pool': 1 + (k - 1) % 2, 'start': pair['LEFT']['start'],
                        'end': pair['RIGHT']['end'], 'pair': pair, 'explain': explain, 'label': str(k)})
        prev2, prev = prev, pair
        if pair['RIGHT']['end'] >= n - W:
            break
    return entries, calls


def binding(msa, kept_cols, first, last, side, start, end, a):
    """Fraction of evaluable design sequences bound by a primer (Δ-PRO pair rule)."""
    cols = kept_cols[start:end]  # template -> MSA columns (all-gap columns are dropped)
    site = msa[:, cols]
    oligo = np.frombuffer(bytes(TEMPLATE[start:end], 'ascii'), dtype=np.uint8)
    acgt_gap = np.isin(site, np.frombuffer(b'ACGT-', dtype=np.uint8))
    evaluable = acgt_gap.all(axis=1) & (first <= cols[0]) & (last >= cols[-1])
    mism = site != oligo
    w = a['pair_3prime_window']
    three = mism[:, -w:] if side == 'LEFT' else mism[:, :w]  # template orientation
    ok = (mism.sum(1) <= a['pair_max_mismatches']) & (three.sum(1) <= a['pair_max_3prime_mismatches'])
    n = int(evaluable.sum())
    return (float((ok & evaluable).sum()) / n if n else float('nan')), n


def plot(prefix, entries, variability, primer_rows, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    from matplotlib.patches import Patch
    from matplotlib.lines import Line2D

    ink, ink2, grid = '#191919', '#666666', '#e5e5e5'
    pool_color = {1: '#257de0', 2: '#f47230'}  # categorical slots 1-2
    critical = '#dc3c3d'
    plt.rcParams.update({'font.size': 9, 'axes.edgecolor': ink2, 'axes.labelcolor': ink,
                         'xtick.color': ink2, 'ytick.color': ink2, 'axes.spines.top': False,
                         'axes.spines.right': False})
    fig, (ax_v, ax_p, ax_b) = plt.subplots(3, 1, figsize=(12, 5.6), sharex=True,
                                            gridspec_kw={'height_ratios': [1.1, 1.3, 1.4], 'hspace': 0.18})
    n = len(variability)

    # Max over 25-nt bins: per-column values are too dense to read at genome scale.
    b = 25
    nb = -(-n // b)
    padded = np.full(nb * b, np.nan)
    padded[:n] = variability
    binned = np.nanmax(padded.reshape(nb, b), axis=1)
    ax_v.fill_between(np.arange(nb) * b, binned, step='post', color='#9c9c9c', linewidth=0)
    ax_v.set_ylabel('max variable\nfraction / 25 nt')
    ax_v.set_ylim(0, max(0.05, float(np.nanmax(binned)) * 1.05))
    ax_v.grid(axis='y', color=grid, linewidth=0.6)
    ax_v.set_title(title, loc='left', color=ink, fontsize=10)

    for amp in entries:
        pair = amp['pair']
        if pair is None:  # uncovered span: drawn across both pool rows
            ax_p.add_patch(plt.Rectangle((amp['start'], -0.3), max(amp['end'] - amp['start'], 20), 1.6,
                                         facecolor='none', edgecolor=critical, hatch='////', linewidth=1))
            ax_p.text((amp['start'] + amp['end']) / 2, 1.38, amp['label'],
                      ha='center', va='bottom', color=critical, fontsize=7)
            continue
        y = 2 - amp['pool']  # pool 1 on top
        c = pool_color[amp['pool']]
        ax_p.plot([pair['LEFT']['start'], pair['RIGHT']['end']], [y, y], color=c, linewidth=2,
                  solid_capstyle='round')
        for side in ('LEFT', 'RIGHT'):
            p = pair[side]
            ax_p.plot([p['start'], p['end']], [y, y], color=ink, linewidth=5, solid_capstyle='butt')
    ax_p.set_ylim(-1.4, 1.9)
    ax_p.set_yticks([1, 0], ['pool 1', 'pool 2'])
    ax_p.tick_params(axis='y', length=0)
    ax_p.spines['left'].set_visible(False)
    ax_p.legend(handles=[Line2D([], [], color=pool_color[1], lw=2, label='pool 1 amplicon'),
                         Line2D([], [], color=pool_color[2], lw=2, label='pool 2 amplicon'),
                         Line2D([], [], color=ink, lw=5, label='primer'),
                         Patch(facecolor='none', edgecolor=critical, hatch='////', label='not covered')],
                loc='lower center', ncol=4, frameon=False, fontsize=8)

    for r in primer_rows:
        if r['bound_fraction'] != r['bound_fraction']:  # NaN
            continue
        mid = (r['tmpl_start'] + r['tmpl_end']) / 2
        ax_b.plot(mid, r['bound_fraction'], marker='>' if r['side'] == 'LEFT' else '<', markersize=7,
                  linestyle='none', color=pool_color[int(r['pool'])], markeredgecolor='white',
                  markeredgewidth=1)
    ax_b.set_ylim(-0.03, 1.05)
    ax_b.set_ylabel('design seqs\nbound')
    ax_b.grid(axis='y', color=grid, linewidth=0.6)
    ax_b.set_xlabel('consensus position (nt)')
    ax_b.set_xlim(0, n)
    ax_b.legend(handles=[Line2D([], [], marker='>', ls='none', color=ink2, label='left primer'),
                         Line2D([], [], marker='<', ls='none', color=ink2, label='right primer')],
                loc='lower left', frameon=False, fontsize=8)

    for ext in ('png', 'svg'):
        fig.savefig(f'{prefix}.panel.{ext}', dpi=200, bbox_inches='tight')
    plt.close(fig)


TEMPLATE = ''


def main():
    global TEMPLATE
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('-i', '--input', help='Design MSA (default: input_file from --args)')
    ap.add_argument('--args', help='Δ-PRO args file (e.g. a run\'s dpro.args)')
    ap.add_argument('-o', '--output', required=True, help='Output prefix')
    ap.add_argument('--amplicon-min-length', type=int)
    ap.add_argument('--amplicon-max-length', type=int)
    ap.add_argument('--pdr-length', type=int)
    ap.add_argument('--layout', choices=['greedy', 'grid'], default='greedy',
                    help='greedy: walk along the genome (default); grid: fixed windows, gaps left as is')
    ap.add_argument('--overlap', type=int, default=0,
                    help='grid layout only: extra overlap between neighbouring amplicons beyond back-to-back '
                         'primer windows (default 0: inserts tile with no gaps)')
    ap.add_argument('--name', default='naive', help='Primer name prefix')
    ap.add_argument('--no-plot', action='store_true')
    opt = ap.parse_args()

    a = dict(DEFAULTS)
    if opt.args:
        a.update(read_args_file(opt.args))
    for key in ('amplicon_min_length', 'amplicon_max_length', 'pdr_length'):
        if getattr(opt, key) is not None:
            a[key] = getattr(opt, key)
    if opt.input:
        a['input_file'] = opt.input
    if not a['input_file']:
        ap.error('no MSA: give -i or an args file with input_file')

    names, seqs = read_fasta(a['input_file'])
    msa = np.frombuffer(''.join(seqs).encode('ascii'), dtype=np.uint8).reshape(len(seqs), -1)
    cons = consensus(msa)
    kept_cols = np.array([c for c, ch in enumerate(cons) if ch != '-'])
    TEMPLATE = ''.join(cons[c] for c in kept_cols)
    n = len(TEMPLATE)

    nongap = msa != ord('-')
    first = np.where(nongap.any(1), nongap.argmax(1), msa.shape[1])
    last = np.where(nongap.any(1), msa.shape[1] - 1 - nongap[:, ::-1].argmax(1), -1)

    settings = primer3_settings(a)
    if opt.layout == 'grid':
        entries = []
        for amp in layout(n, a['amplicon_max_length'], a['pdr_length'], opt.overlap):
            pair, explain = pick(TEMPLATE, amp, settings)
            entries.append({**amp, 'pair': pair, 'explain': explain,
                            'label': f"{amp['amplicon']}: no pair"})
        calls = len(entries)
    else:
        entries, calls = greedy_walk(TEMPLATE, a, settings)
    prefix = Path(opt.output)
    prefix.parent.mkdir(parents=True, exist_ok=True)
    chrom = Path(a['input_file']).name.split('.fasta')[0]

    primer_rows, failed = [], []
    for amp in entries:
        pair = amp['pair']
        if pair is None:
            failed.append({'label': amp['label'], 'pool': amp['pool'], 'tmpl_start': amp['start'],
                           'tmpl_end': amp['end'], 'uncovered_nt': amp['end'] - amp['start'],
                           **{f'{k}_explain': v for k, v in amp['explain'].items()}})
            continue
        for side in ('LEFT', 'RIGHT'):
            p = pair[side]
            frac, n_eval = binding(msa, kept_cols, first, last, side, p['start'], p['end'], a)
            primer_rows.append({
                'name': f"{opt.name}_{amp['amplicon']}_{side}", 'amplicon': amp['amplicon'],
                'pool': amp['pool'], 'side': side, 'sequence': p['sequence'],
                'tmpl_start': p['start'], 'tmpl_end': p['end'],
                'msa_start': int(kept_cols[p['start']]), 'msa_end': int(kept_cols[p['end'] - 1]) + 1,
                'length': p['end'] - p['start'], 'tm': round(p['tm'], 2), 'gc': round(p['gc'], 1),
                'primer_penalty': round(p['penalty'], 3), 'pair_penalty': round(pair['penalty'], 3),
                'product': pair['product'], 'bound_fraction': round(frac, 4), 'n_evaluable': n_eval})
    n_amp = sum(e['pair'] is not None for e in entries)
    pairs = [e['pair'] for e in entries if e['pair'] is not None]
    # Insert coverage: bases between a left primer's 3' end and its right primer's start.
    covered = np.zeros(n, bool)
    for p in pairs:
        covered[p['LEFT']['end']:p['RIGHT']['start']] = True
    span = (pairs[0]['LEFT']['end'], pairs[-1]['RIGHT']['start']) if pairs else (0, 0)
    inner_gaps = int((~covered[span[0]:span[1]]).sum())

    with open(f'{prefix}.bed', 'w') as f:
        f.write(f'# naive panel ({opt.layout}): {n_amp} amplicons, {len(failed)} uncovered spans; '
                f'coordinates are MSA columns; sequences 5\'->3\' as ordered\n')
        for r in primer_rows:
            f.write('\t'.join(map(str, (chrom, r['msa_start'], r['msa_end'], r['name'], r['pool'],
                                        '+' if r['side'] == 'LEFT' else '-', r['sequence']))) + '\n')
    for path, rows in ((f'{prefix}.primers.tsv', primer_rows), (f'{prefix}.failed.tsv', failed)):
        cols = list(rows[0]) if rows else ['amplicon']
        with open(path, 'w', newline='') as f:
            w = csv.DictWriter(f, cols, delimiter='\t')
            w.writeheader()
            w.writerows(rows)
    Path(f'{prefix}.settings.json').write_text(json.dumps({
        'msa': str(Path(a['input_file']).resolve()), 'n_sequences': len(seqs), 'msa_columns': msa.shape[1],
        'template_length': n, 'args_file': opt.args, 'settings': a, 'layout': opt.layout,
        'overlap': opt.overlap if opt.layout == 'grid' else None, 'primer3_calls': calls,
        'insert_span': list(span), 'uncovered_inside_span_nt': inner_gaps,
        'primer3_global_args': settings,
        'primer3_py': getattr(primer3, '__version__', 'unknown')}, indent=2) + '\n')

    # Fraction of evaluable sequences differing from the consensus, per template column.
    sub = msa[:, kept_cols]
    tmpl = np.frombuffer(TEMPLATE.encode('ascii'), dtype=np.uint8)
    inside = (first[:, None] <= kept_cols[None, :]) & (last[:, None] >= kept_cols[None, :])
    evaluable = inside & np.isin(sub, np.frombuffer(b'ACGT-', dtype=np.uint8))
    variability = ((sub != tmpl) & evaluable).sum(0) / np.maximum(evaluable.sum(0), 1)

    if not opt.no_plot:
        title = (f"Naive panel ({opt.layout}) - {chrom}: {n_amp} amplicons, {len(failed)} uncovered spans, "
                 f"{a['amplicon_min_length']}-{a['amplicon_max_length']} nt, window {a['pdr_length']} nt")
        plot(prefix, entries, variability, primer_rows, title)

    bound = [r['bound_fraction'] for r in primer_rows if r['bound_fraction'] == r['bound_fraction']]
    print(f'{chrom} ({opt.layout}): template {n} nt, {n_amp} amplicons, {len(failed)} uncovered spans, '
          f'inserts cover {span[0]}-{span[1]} with {inner_gaps} nt missing; {calls} Primer3 calls; '
          f'min/median bound fraction '
          f'{min(bound):.3f}/{float(np.median(bound)):.3f}' if bound else 'no primers')


if __name__ == '__main__':
    main()
