#!/usr/bin/env python3
"""Remove the wet-lab genomes from the design corpus (held-out design).

  python3 tools/wetlab/make_heldout.py --corpus DIR --lab DIR --out DIR [--serotypes 1 2 3 4]

For each serotype N, reads <corpus>/denvN.trim.fasta (aligned) and <lab>/denvN.fasta,
drops every corpus record whose header contains a lab accession (version stripped),
and writes <out>/denvN.trim.fasta plus <out>/excluded.tsv. The alignment columns are
kept as they are.
"""
import argparse
from pathlib import Path


def records(path):
    header, seq = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if header is not None:
                yield header, seq
            header, seq = line[1:], []
        elif header is not None:
            seq.append(line)
    if header is not None:
        yield header, seq


def accession(header):
    return header.split()[0].split('|')[0].split('.')[0]


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--corpus', required=True)
    ap.add_argument('--lab', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--serotypes', nargs='+', default=['1', '2', '3', '4'])
    args = ap.parse_args()
    out = Path(args.out)
    out.mkdir(parents=True, exist_ok=True)
    log = ['serotype\tlab_accession\tin_corpus\tcorpus_header']
    for s in args.serotypes:
        lab = {accession(h) for h, _ in records(Path(args.lab) / f'denv{s}.fasta')}
        kept, dropped = [], {}
        for h, seq in records(Path(args.corpus) / f'denv{s}.trim.fasta'):
            hit = next((a for a in lab if a in h), None)
            if hit:
                dropped[hit] = h
            else:
                kept.append((h, seq))
        with open(out / f'denv{s}.trim.fasta', 'w') as f:
            for h, seq in kept:
                f.write('>' + h + '\n' + '\n'.join(seq) + '\n')
        for a in sorted(lab):
            log.append(f'denv{s}\t{a}\t{int(a in dropped)}\t{dropped.get(a, ".")}')
        print(f'denv{s}: kept {len(kept)}, excluded {len(dropped)} of {len(lab)} lab genomes')
    (out / 'excluded.tsv').write_text('\n'.join(log) + '\n')


if __name__ == '__main__':
    main()
