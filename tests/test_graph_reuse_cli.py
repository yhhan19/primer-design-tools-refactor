"""Landscape -> final -> expansion reuses energies across fresh processes."""
from pathlib import Path
import re
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
root = Path(__file__).resolve().parents[1]
source = root / 'scripts/aligned_sequences/segment_10.aligned.fasta'
pattern = r'Dimer cache: reused (\d+), computed (\d+) of (\d+) interactions'
with tempfile.TemporaryDirectory() as directory:
    tmp = Path(directory)
    base = [binary, '--experimental', '-i', str(source), '--dimer-iterations', '5', '--dimer-restarts', '2', '--console-mode', 'plain']

    def run(name, flags=()):
        prefix = tmp / name
        result = subprocess.run(base + ['-o', str(prefix)] + list(flags), cwd=root,
                                text=True, capture_output=True)
        assert result.returncode == 0, result.stderr
        counts = [tuple(map(int, match)) for match in re.findall(pattern, result.stdout)]
        assert counts and all(reused + computed == total for reused, computed, total in counts)
        return prefix, counts, result

    _, landscape, _ = run('landscape', ['--dimer-landscape-only', '--dimer-landscape-points', '2',
                                      '--dimer-landscape-restarts', '2', '--dimer-landscape-iterations', '5'])
    assert sum(row[1] for row in landscape) > 0
    selected, final, _ = run('selected', ['--no-pdr-expansion'])
    assert all(computed == 0 and reused == total for reused, computed, total in final)
    # Changing cutoff doesn't invalidate sequence-interaction energies.
    _, changed, _ = run('changed-cutoff', ['--no-pdr-expansion', '--dimer-dg-cutoff', '-1500'])
    assert all(computed == 0 for _, computed, _ in changed)
    expanded, expansion, _ = run('expanded', ['--dimer-dg-cutoff', '-1500'])
    assert len(expansion) == 4 and all(computed == 0 for _, computed, _ in expansion[:2])
    assert all(reused > 0 for reused, _, _ in expansion[2:])
    assert sum(computed for _, computed, _ in expansion[2:]) > 0
    uncached, _, _ = run('uncached', ['--dimer-cache', 'off'])
    baseline, _, _ = run('baseline')
    assert Path(str(uncached) + '.bed').read_bytes() == Path(str(baseline) + '.bed').read_bytes()
    for pool in (1, 2):
        suffix = f'.pool{pool}.kpartite.edges.tsv'
        assert Path(str(uncached) + suffix).read_bytes() == Path(str(baseline) + suffix).read_bytes()
    # Different temperatures and salts must compute fresh energies.
    _, temperatures, _ = run('temperatures', ['--no-pdr-expansion', '--dimer-min-temp', '59'])
    assert sum(computed for _, computed, _ in temperatures) > 0
    _, salts, _ = run('salts', ['--no-pdr-expansion', '--mv', '55'])
    assert sum(computed for _, computed, _ in salts) > 0
    # An explicit shared directory works across separate output directories.
    (tmp / 'other').mkdir()
    _, shared, _ = run('other/shared', ['--no-pdr-expansion', '--dimer-cache', str(tmp / '.dpro-dimer-cache')])
    assert all(computed == 0 for _, computed, _ in shared)
print('PASS: cross-process landscape/final reuse, incremental expansion, invalidation and uncached equivalence')
