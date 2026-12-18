#!/usr/bin/env python3
"""Check a designed panel against unaligned genomes (e.g. the held-out wet-lab genomes).

  python3 tools/wetlab/validate_panel.py --bed PANEL.bed --genomes LAB.fasta --out PREFIX
      [--min-product 380 --max-product 420] [--max-mismatches 2] [--three-prime 5]

For each primer and genome, finds the best-matching site (fewest mismatches; IUPAC or
N bases in the genome count as mismatches) on the genome's + strand. Right primers are
given in template orientation in the BED, so their 3' end is the first bases of that
sequence. Per amplicon and genome it reports both sites, mismatches (total and in the
3'-terminal window) and the product size, and a status:
  FAIL  3'-terminal mismatch, more than --max-mismatches, or product size outside
        [min - 30, max + 30] (site probably not the intended one)
  WARN  1..--max-mismatches mismatches outside the 3' window
  OK    perfect match
Writes PREFIX.amplicons.tsv and PREFIX.summary.tsv and prints the summary.
Sequence matching only: it does not model binding thermodynamics.
"""
import argparse
from pathlib import Path


def records(path):
    header, seq = None, []
    for line in Path(path).read_text().splitlines():
        if line.startswith('>'):
            if header is not None:
                yield header, ''.join(seq).upper()
            header, seq = line[1:].split()[0], []
        elif header is not None:
            seq.append(line.strip())
    if header is not None:
        yield header, ''.join(seq).upper()


def best_site(genome, primer):
    n, best = len(primer), (None, len(primer) + 1)
    for i in range(len(genome) - n + 1):
        mm = 0
        for a, b in zip(genome[i:i + n], primer):
            if a != b:
                mm += 1
                if mm >= best[1]:
                    break
        if mm < best[1]:
            best = (i, mm)
            if mm == 0:
                break
    return best


def three_prime_mm(genome, start, primer, window, right):
    site = genome[start:start + len(primer)]
    pairs = list(zip(site, primer))
    end = pairs[:window] if right else pairs[-window:]
    return sum(a != b for a, b in end)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--bed', required=True)
    ap.add_argument('--genomes', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--min-product', type=int, default=380)
    ap.add_argument('--max-product', type=int, default=420)
    ap.add_argument('--max-mismatches', type=int, default=2)
    ap.add_argument('--three-prime', type=int, default=5)
    args = ap.parse_args()

    amplicons = {}
    for line in Path(args.bed).read_text().splitlines():
        f = line.split('\t')
        if len(f) < 7:
            continue
        name, pool, seq = f[3], f[4], f[6].upper()
        parts = name.rsplit('_', 3)  # <target>_<amp>_<LEFT|RIGHT>_<n>
        amp, side = int(parts[1]), parts[2]
        amplicons.setdefault(amp, {'pool': pool})[side] = (seq, int(f[1]))

    rows = ['genome\tamplicon\tpool\tleft_pos\tleft_mm\tleft_3p_mm\tright_pos\tright_mm\t'
            'right_3p_mm\tproduct\tstatus']
    summary = ['genome\tamplicons\tok\twarn\tfail\tfailed_amplicons']
    lo, hi = args.min_product - 30, args.max_product + 30
    for gid, genome in records(args.genomes):
        counts = {'OK': 0, 'WARN': 0, 'FAIL': 0}
        failed = []
        for amp in sorted(amplicons):
            a = amplicons[amp]
            (lseq, _), (rseq, _) = a['LEFT'], a['RIGHT']
            lpos, lmm = best_site(genome, lseq)
            rpos, rmm = best_site(genome, rseq)
            l3 = three_prime_mm(genome, lpos, lseq, args.three_prime, False)
            r3 = three_prime_mm(genome, rpos, rseq, args.three_prime, True)
            product = rpos + len(rseq) - lpos
            if l3 or r3 or lmm > args.max_mismatches or rmm > args.max_mismatches or not lo <= product <= hi:
                status = 'FAIL'
                failed.append(str(amp))
            elif lmm or rmm:
                status = 'WARN'
            else:
                status = 'OK'
            counts[status] += 1
            rows.append(f'{gid}\t{amp}\t{a["pool"]}\t{lpos}\t{lmm}\t{l3}\t{rpos}\t{rmm}\t{r3}\t{product}\t{status}')
        summary.append(f'{gid}\t{len(amplicons)}\t{counts["OK"]}\t{counts["WARN"]}\t{counts["FAIL"]}\t'
                       f'{",".join(failed) or "."}')
    Path(args.out + '.amplicons.tsv').write_text('\n'.join(rows) + '\n')
    Path(args.out + '.summary.tsv').write_text('\n'.join(summary) + '\n')
    print('\n'.join(summary))


if __name__ == '__main__':
    main()
