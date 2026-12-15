"""Binding search after PDR expansion: option handling, audits and search invariants."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
root = Path(__file__).resolve().parents[1]


def rows(path):
    with Path(path).open() as stream:
        return list(csv.DictReader((line for line in stream if not line.startswith('#')),
                                   delimiter='\t'))


def footer(path):
    values = {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('# '):
            key, _, value = line[2:].partition('\t')
            values[key] = value
    return values


with tempfile.TemporaryDirectory(prefix='binding search ') as directory:
    tmp = Path(directory)

    # Option validation, CLI and args file.
    missing = [binary, '-i', str(tmp/'missing.fa'), '-o', str(tmp/'config')]
    for value in ('0', '1', '-0.1', 'nan'):
        result = subprocess.run(missing + ['--pdr-expansion-binding-resolution', value],
                                text=True, capture_output=True)
        assert result.returncode == 2 and '--pdr-expansion-binding-resolution' in result.stderr, \
            (value, result.stderr)
    result = subprocess.run(missing + ['--pdr-expansion-binding-resolution', '0.1'],
                            text=True, capture_output=True)
    assert 'Args saved to:' in result.stdout, result.stderr
    assert 'pdr_expansion_binding_resolution = 0.1' in (tmp/'config.args').read_text()
    result = subprocess.run(missing + ['--args', str(tmp/'config.args')],
                            text=True, capture_output=True)
    assert 'Args saved to:' in result.stdout, result.stderr

    # Short aligned slice, as in test_pdr_expansion_rounds_cli.
    source = tmp/'aligned-slice.fasta'
    records = []
    for line in (root/'data/sequence.fasta').read_text().splitlines():
        if line.startswith('>'):
            records.append([line, ''])
        else:
            records[-1][1] += line.strip()
    source.write_text(''.join(h + '\n' + s[:2400] + '\n' for h, s in records))
    base = [binary, '-i', str(source), '--dimer-iterations', '5', '--dimer-restarts', '40',
            '--console-mode', 'plain', '--dimer-cache', 'off']

    def run(name, *extra):
        prefix = tmp/name
        result = subprocess.run(base + ['-o', str(prefix), *extra], cwd=root, text=True,
                                capture_output=True)
        assert result.returncode == 0, result.stderr[-3000:]
        return prefix, result.stdout

    # Off by default: no search audit.
    off, _ = run('off')
    assert not Path(str(off)+'.binding-search.tsv').exists()

    # A loose cutoff leaves headroom, so the search runs from a clean panel.
    tau0, resolution = 0.5, 0.1
    on, stdout = run('on', '--dimer-dg-cutoff', '-9000', '--pdr-expansion-binding-rounds', '2',
                     '--pdr-expansion-binding-resolution', str(resolution),
                     '--pair-min-relative-bound', str(tau0))
    search_path = Path(str(on)+'.binding-search.tsv')
    assert search_path.exists()
    probes, info = rows(search_path), footer(search_path)
    assert float(info['tau0']) == tau0 and float(info['resolution']) == resolution
    tau_best = float(info['tau_best'])
    assert tau0 <= tau_best <= 1
    assert 'Binding search: tau' in stdout
    # Inner runs go to the details log; the console keeps one line per search.
    details = Path(str(on)+'.expansion-details.log')
    assert details.exists() and details.stat().st_size > 0
    assert stdout.count('Binding search 0 (') >= 1
    # The bundle holds the final figures only; rounds are summarized in the changes figure.
    bundle = Path(str(on)+'.svg').read_text()
    assert '.round1.' not in bundle and '.binding-' not in bundle
    if 'expansion-changes.svg' in bundle:
        assert 'Expansion rounds' in bundle and 'Binding search: tau' in bundle
    assert info['stop_reason'] != 'binding_skipped_dimer_cutoff_not_met'
    assert footer(str(on)+'.expansion-rounds.tsv')['binding_tau'] == info['tau_best']

    searches = {}
    for probe in probes:
        tau = float(probe['tau'])
        assert tau0 < tau <= 1
        assert probe['clean'] in ('0', '1') and probe['probe'] in ('search', 'blocking')
        if probe['clean'] == '1':
            assert probe['affected'] == '0' and probe['forbidden'] == '0'
        if probe['probe'] == 'search':
            searches.setdefault(probe['search'], []).append((tau, probe['clean'] == '1'))
    assert '0' in searches
    for taus in searches.values():
        # Bisection: at most ceil(log2((1 - tau0) / resolution)) probes, and every
        # probe lies strictly inside the bracket left by the previous one.
        assert len(taus) <= 3
        lo, hi = tau0, 1.0
        for tau, clean in taus:
            assert lo < tau < hi
            lo, hi = (tau, hi) if clean else (lo, tau)
        assert hi - lo <= resolution + 1e-12
    # tau_best is the best clean search probe, or tau0 if none gained.
    best_clean = max((t for taus in searches.values() for t, c in taus if c), default=tau0)
    if info['stop_reason'] != 'binding_nonmonotone_probe':
        assert abs(tau_best - best_clean) < 1e-9 or tau_best == tau0

print('binding search CLI ok')
