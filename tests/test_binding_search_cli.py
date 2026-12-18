"""Binding search (progressive filling) after dimer repair: options, audits and invariants."""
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
    off, _ = run('off', '--pdr-expansion-binding-rounds', '0')
    assert not Path(str(off)+'.binding-search.tsv').exists()

    # A loose cutoff leaves headroom, so the search runs from a clean panel.
    resolution = 0.1
    on, stdout = run('on', '--dimer-dg-cutoff', '-9000', '--pdr-expansion-binding-rounds', '2',
                     '--pdr-expansion-binding-resolution', str(resolution))
    search_path = Path(str(on)+'.binding-search.tsv')
    assert search_path.exists()
    probes, info = rows(search_path), footer(search_path)
    assert float(info['resolution']) == resolution
    assert info['stop_reason'] != 'binding_skipped_dimer_cutoff_not_met'
    floor_start, floor_final = float(info['floor_start']), float(info['floor_final'])
    assert 0 <= floor_start <= floor_final <= 1
    assert int(info['widenings']) <= 2
    assert 'Binding search (progressive filling)' in stdout
    assert 'Binding moves (progressive filling of per-PDR floors): pair binding min/mean' in stdout
    # Inner runs go to the details log; the console keeps one line per probe and search.
    details = Path(str(on)+'.expansion-details.log')
    assert details.exists() and details.stat().st_size > 0
    assert 'Bind mean' in stdout and 'Binding floors by window' in stdout  # probe and outcome tables
    # The bundle holds the final figures only; rounds are summarized in the changes figure.
    bundle = Path(str(on)+'.svg').read_text()
    assert '.round1.' not in bundle and '.binding-' not in bundle
    if 'expansion-changes.svg' in bundle:
        assert 'Expansion rounds' in bundle and 'Binding search: floor' in bundle
    assert 'binding' in footer(str(on)+'.expansion-rounds.tsv')

    searches = {}
    for probe in probes:
        level = float(probe['floor'])
        assert 0 <= level <= 1
        assert probe['clean'] in ('0', '1')
        assert probe['probe'] in ('search', 'blocking', 'recheck', 'final')
        if probe['clean'] == '1':
            assert probe['affected'] == '0' and probe['forbidden'] == '0'
        if probe['probe'] == 'search':
            searches.setdefault(probe['search'], []).append((level, probe['clean'] == '1'))
    for levels in searches.values():
        # Bisection on [level, max best] <= [0, 1]: at most ceil(log2(1 / resolution))
        # probes, each strictly above the previous clean level and below the last failure.
        assert len(levels) <= 4
        lo, hi = -1.0, 2.0
        for level, clean in levels:
            assert lo < level < hi
            lo, hi = (level, hi) if clean else (lo, level)
    # Floors never decrease below the start, never exceed a window's best pair, and the
    # selected pair meets its window's floor.
    floors = rows(str(on)+'.binding-floors.tsv')
    assert floors
    for row in floors:
        best, floor, selected = (float(row[k]) for k in ('best_bound', 'floor', 'selected_bound'))
        assert floor <= best + 1e-9
        assert selected + 1e-9 >= floor
        assert row['status'] in ('active', 'at window best', 'blocked; widening did not help',
                                 'blocked; no wider candidates', 'blocked; widening budget used',
                                 'no clean panel above level')

print('binding search CLI ok')
