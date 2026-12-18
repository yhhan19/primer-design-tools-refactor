#!/usr/bin/env python3
"""Primer order sheet from a panel BED.

  python3 tools/wetlab/order_sheet.py --bed PANEL.bed --name DENV1 --out SHEET.tsv

One row per primer: name, pool, physical 5'->3' sequence (right primers are reverse-
complemented from the BED's template orientation), length, GC%, amplicon and its
template coordinates. Tm is added when primer3-py is installed (Primer3 defaults).
"""
import argparse
from pathlib import Path

COMP = str.maketrans('ACGTacgt', 'TGCAtgca')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bed', required=True)
    ap.add_argument('--name', required=True, help='Panel prefix for primer names, e.g. DENV1')
    ap.add_argument('--out', required=True)
    args = ap.parse_args()
    try:
        import primer3
        tm = lambda s: f'{primer3.calc_tm(s):.1f}'
    except Exception:
        tm = None
    header = ['name', 'pool', 'sequence', 'length', 'gc_percent'] + (['tm_c'] if tm else []) + \
             ['amplicon', 'template_start', 'template_end']
    rows = []
    for line in Path(args.bed).read_text().splitlines():
        f = line.split('\t')
        if len(f) < 7:
            continue
        parts = f[3].rsplit('_', 3)
        amp, side = int(parts[1]), parts[2]
        seq = f[6].upper() if side == 'LEFT' else f[6].upper().translate(COMP)[::-1]
        gc = 100 * sum(c in 'GC' for c in seq) / len(seq)
        row = [f'{args.name}_{amp}_{side}', f[4], seq, str(len(seq)), f'{gc:.1f}'] + \
              ([tm(seq)] if tm else []) + [str(amp), f[1], f[2]]
        rows.append((amp, side != 'LEFT', row))
    rows.sort()
    Path(args.out).write_text('\t'.join(header) + '\n' + '\n'.join('\t'.join(r) for _, _, r in rows) + '\n')
    print(f'{len(rows)} primers written to {args.out}')


if __name__ == '__main__':
    main()
