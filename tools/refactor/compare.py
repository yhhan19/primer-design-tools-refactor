#!/usr/bin/env python3
"""Compare two golden captures from tools/refactor/golden.sh.

  python3 tools/refactor/compare.py <baseline-dir> <candidate-dir>

Logs, args files, console output and the dimer cache are skipped (they hold
paths and timings). Every other file must exist in both captures and match
byte for byte after normalisation: paths through the capture directory
(".../<parent>/<capture>/...", however the drive is mounted) become <CAPTURE>,
and TSV columns whose header ends in "_ms" or "_seconds" are masked.
Exit status 0 means identical.
"""
import re
import sys
from pathlib import Path

SKIP_SUFFIX = ('.log', '.args', 'stdout.txt')
SKIP_PART = ('.dpro-dimer-cache',)


def files(root):
    out = {}
    for p in root.rglob('*'):
        if not p.is_file():
            continue
        rel = p.relative_to(root)
        if any(part in SKIP_PART for part in rel.parts) or p.name.endswith(SKIP_SUFFIX):
            continue
        out[str(rel)] = p
    return out


TIMING_SUFFIX = ('_ms', '_seconds')


def text(path, root):
    data = path.read_bytes()
    root = root.resolve()
    marker = f'/{root.parent.name}/{root.name}'.encode()
    parts = data.split(marker)
    for i in range(len(parts) - 1):
        head = parts[i]
        cut = max(head.rfind(d, max(0, len(head) - 512)) for d in (b' ', b'\t', b'\n', b'"', b"'", b'>', b'='))
        if cut < 0:
            cut = max(-1, len(head) - 513)  # no delimiter nearby: keep everything older
        parts[i] = head[:cut + 1] + b'<CAPTURE>'
    data = b''.join(parts)
    if path.suffix == '.offt':
        # write_results() keeps the first hit per (primer, position) across contigs
        # (group_by_label) and the scan threads deliver hits in arbitrary order, so
        # which contig - and its sequence and dG - is reported varies between runs.
        # Compare each primer's hit positions only: primer, position, flag.
        blocks, out = data.split(b'\n>'), []
        for block in blocks:
            head, *hits = block.split(b'\n')
            keys = []
            for h in hits:
                c = h.split(b'\t')
                if len(c) >= 6:
                    keys.append(b'\t'.join([c[0], c[3], c[4]]))
            out.append(b'\n'.join([head, *sorted(keys)]))
        data = b'\n>'.join(out)
    if path.suffix == '.tsv':
        lines = data.split(b'\n')
        masked, header = [], None
        for line in lines:
            cells = line.split(b'\t')
            if header is None and not line.startswith(b'#') and line:
                header = [i for i, c in enumerate(cells) if c.decode(errors='replace').endswith(TIMING_SUFFIX)]
            elif header and len(cells) > max(header):
                for i in header:
                    cells[i] = b'<TIME>'
            masked.append(b'\t'.join(cells))
        data = b'\n'.join(masked)
    return data


def first_diff(a, b):
    la, lb = a.splitlines(), b.splitlines()
    for i, (x, y) in enumerate(zip(la, lb), 1):
        if x != y:
            return f'line {i}:\n    - {x[:160]!r}\n    + {y[:160]!r}'
    return f'length differs ({len(la)} vs {len(lb)} lines)'


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    base, cand = Path(sys.argv[1]), Path(sys.argv[2])
    fa, fb = files(base), files(cand)
    missing = sorted(set(fa) - set(fb))
    extra = sorted(set(fb) - set(fa))
    differ = []
    for rel in sorted(set(fa) & set(fb)):
        a, b = text(fa[rel], base), text(fb[rel], cand)
        if a != b:
            differ.append((rel, first_diff(a, b)))
    for rel in missing:
        print(f'MISSING  {rel}')
    for rel in extra:
        print(f'EXTRA    {rel}')
    for rel, why in differ:
        print(f'DIFF     {rel}  {why}')
    n = len(set(fa) & set(fb))
    print(f'\n{n} compared, {len(differ)} differ, {len(missing)} missing, {len(extra)} extra')
    sys.exit(1 if differ or missing or extra else 0)


if __name__ == '__main__':
    main()
