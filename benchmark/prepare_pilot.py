"""Build the Zika pilot benchmark dataset (shared input for every tool).

Asian/American-lineage sequences (<=5% p-distance to the alignment medoid) are
sampled at random, split into design (train) and held-out (test) sets, and the
train medoid is placed first as the coordinate reference. All-gap columns are
dropped from the train MSA; test sequences are written ungapped (test.fasta) and
aligned to the same columns with the reference first (test.msa.fasta).
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--msa', default='scripts/ZIKA.msa.fasta.filtered.fasta')
parser.add_argument('--out', default='benchmark/data/zika-pilot')
parser.add_argument('--max-dist', type=float, default=0.05)
parser.add_argument('--train', type=int, default=40)
parser.add_argument('--test', type=int, default=20)
parser.add_argument('--seed', type=int, default=1)
args = parser.parse_args()


def read_fasta(path):
    names, seqs, cur = [], [], []
    for line in open(path):
        line = line.strip()
        if line.startswith('>'):
            if names:
                seqs.append(''.join(cur).upper())
            names.append(line[1:])
            cur = []
        elif line:
            cur.append(line)
    seqs.append(''.join(cur).upper())
    return names, seqs


def pdist_matrix(seqs):
    a = np.frombuffer(''.join(seqs).encode(), dtype=np.uint8).reshape(len(seqs), -1)
    valid = np.isin(a, np.frombuffer(b'ACGT', dtype=np.uint8))
    d = np.zeros((len(seqs), len(seqs)))
    for i in range(len(seqs)):
        both = valid & valid[i]
        d[i] = ((a != a[i]) & both).sum(1) / np.maximum(both.sum(1), 1)
    return d


def write_fasta(path, records):
    with open(path, 'w') as out:
        for name, seq in records:
            out.write(f'>{name}\n')
            for i in range(0, len(seq), 80):
                out.write(seq[i:i + 80] + '\n')


names, seqs = read_fasta(args.msa)
dist = pdist_matrix(seqs)
medoid = int(dist.sum(1).argmin())
eligible = np.flatnonzero(dist[medoid] <= args.max_dist)
rng = np.random.default_rng(args.seed)
chosen = rng.choice(eligible, args.train + args.test, replace=False)
train, test = list(chosen[:args.train]), list(chosen[args.train:])

# Reference = medoid of the training set, placed first (PrimalScheme v1 uses
# the first record as the coordinate system).
sub = dist[np.ix_(train, train)]
reference = train[int(sub.sum(1).argmin())]
train.remove(reference)
train.insert(0, reference)

columns = [j for j in range(len(seqs[0])) if any(seqs[i][j] != '-' for i in train)]
out = Path(args.out)
out.mkdir(parents=True, exist_ok=True)
write_fasta(out / 'train.msa.fasta', [(names[i].split()[0], ''.join(seqs[i][j] for j in columns)) for i in train])
write_fasta(out / 'test.fasta', [(names[i].split()[0], seqs[i].replace('-', '')) for i in test])
# Held-out sequences in the same alignment columns as train.msa.fasta, reference first,
# so primer sites can be scored column by column and missing ends told apart from mismatches.
write_fasta(out / 'test.msa.fasta', [(names[i].split()[0], ''.join(seqs[i][j] for j in columns))
                                     for i in [reference] + test])
write_fasta(out / 'reference.fasta', [(names[reference].split()[0], seqs[reference].replace('-', ''))])

train_d = dist[np.ix_(train, train)][np.triu_indices(len(train), 1)]
manifest = {
    'source_msa': args.msa,
    'parameters': vars(args),
    'reference': names[reference],
    'train': [names[i] for i in train],
    'test': [names[i] for i in test],
    'train_pdist_median': float(np.median(train_d)),
    'train_pdist_max': float(train_d.max()),
    'test_min_pdist_to_train': [float(dist[i, train].min()) for i in test],
    'sha256': {p.name: hashlib.sha256(p.read_bytes()).hexdigest()
               for p in sorted(out.glob('*.fasta'))},
}
(out / 'manifest.json').write_text(json.dumps(manifest, indent=2) + '\n')
print(f"reference {names[reference]}; train {len(train)}, test {len(test)}; "
      f"train p-dist median {manifest['train_pdist_median']:.4f}, max {manifest['train_pdist_max']:.4f}; "
      f"MSA columns {len(columns)}")
