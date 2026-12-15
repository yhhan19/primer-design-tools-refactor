"""Expansion round limits, cumulative windows, incumbent preservation and reports."""
import csv
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
root = Path(__file__).resolve().parents[1]

def rows(path):
    with Path(path).open() as stream:
        return list(csv.DictReader((line for line in stream if not line.startswith('#')), delimiter='\t'))

with tempfile.TemporaryDirectory(prefix='expansion rounds ') as directory:
    tmp = Path(directory)
    missing = [binary, '-i', str(tmp/'missing.fa'), '-o', str(tmp/'config')]
    for value in ('0', '6', '-1', '2.5'):
        result = subprocess.run(missing + ['--pdr-expansion-rounds', value], text=True, capture_output=True)
        assert result.returncode == 2 and '--pdr-expansion-rounds' in result.stderr
    for value in ('1', '5'):
        result = subprocess.run(missing + ['--pdr-expansion-rounds', value], text=True, capture_output=True)
        assert 'Args saved to:' in result.stdout, result.stderr
        assert f'--pdr-expansion-rounds {value}' in result.stdout
        assert f'pdr_expansion_rounds = {value}' in (tmp/'config.args').read_text()
        result = subprocess.run(missing + ['--args', str(tmp/'config.args')], text=True, capture_output=True)
        assert 'Args saved to:' in result.stdout, result.stderr
    for value in ('0', '6', '-1', '2.5'):
        (tmp/'invalid.args').write_text(f'pdr_expansion_rounds = {value}\n')
        result = subprocess.run(missing + ['--args', str(tmp/'invalid.args')], text=True, capture_output=True)
        assert result.returncode == 2 and 'pdr_expansion_rounds' in result.stderr.replace('-', '_')

    # A short aligned slice keeps the multi-pass regression bounded while
    # retaining enough targets to leave risk after the first accepted pass.
    source = tmp/'aligned-slice.fasta'
    records = []
    for line in (root/'data/sequence.fasta').read_text().splitlines():
        if line.startswith('>'):
            records.append([line, ''])
        else:
            records[-1][1] += line.strip()
    source.write_text(''.join(header + '\n' + sequence[:2400] + '\n' for header, sequence in records))
    base = [binary, '-i', str(source), '--dimer-iterations', '5', '--dimer-restarts', '40',
            '--dimer-dg-cutoff', '-1500', '--console-mode', 'plain']
    def run(name, limit):
        prefix = tmp/name
        result = subprocess.run(base + ['-o', str(prefix), '--pdr-expansion-rounds', str(limit)],
                                cwd=root, text=True, capture_output=True)
        assert result.returncode == 0, result.stderr
        return prefix, rows(str(prefix)+'.expansion-rounds.tsv')

    one, single = run('one', 1)
    five, rounds = run('five', 5)
    assert len(single) == 1 and 1 <= len(rounds) <= 5
    assert rounds[0]['pool1_before'] == single[0]['pool1_before']
    assert rounds[0]['pool2_before'] == single[0]['pool2_before']
    assert rounds[0]['pool1_after'] == single[0]['pool1_after']
    assert rounds[0]['pool2_after'] == single[0]['pool2_after']
    # Quality filtering can legitimately eliminate the old fixture's improving
    # alternatives. A non-improving first pass must stop and retain its panel;
    # multi-round candidate-set growth is checked in test_relative_bound_filter.
    if len(rounds)==1:
        assert rounds[0]['status']!='accepted' or (
            int(rounds[0]['pool1_after'])+int(rounds[0]['pool2_after'])==0)
        assert '# stop_reason\t'+(rounds[0]['status'] if rounds[0]['status']!='accepted'
            else 'no_affected_primers') in Path(str(five)+'.expansion-rounds.tsv').read_text()
    previous_windows = None
    accepted_rounds = []
    for index, row in enumerate(rounds, 1):
        assert int(row['round']) == index
        for pool in (1, 2):
            assert int(row[f'pool{pool}_after']) <= int(row[f'pool{pool}_before'])
        if index > 1:
            for pool in (1, 2):
                assert row[f'pool{pool}_before'] == rounds[index-2][f'pool{pool}_after']
        trial_windows = rows(row['prefix']+'.expanded.pdr-windows.tsv')
        if previous_windows is not None:
            for before, trial in zip(previous_windows, trial_windows):
                for side in ('left', 'right'):
                    assert int(before[side+'_start']) - 20 <= int(trial[side+'_start']) <= int(before[side+'_start'])
                    assert int(before[side+'_end']) <= int(trial[side+'_end']) <= int(before[side+'_end']) + 20
        if row['status'] != 'accepted':
            assert index == len(rounds)
            continue
        accepted_rounds.append(row)
        windows = rows(row['prefix']+'.pdr-windows.tsv')
        assert len(windows) == len(Path(str(five)+'.bed').read_text().splitlines())//2
        if previous_windows is not None:
            for before, after in zip(previous_windows, windows):
                for side in ('left', 'right'):
                    assert int(after[side+'_start']) <= int(before[side+'_start'])
                    assert int(after[side+'_end']) >= int(before[side+'_end'])
        previous_windows = windows
    if accepted_rounds:
        last = accepted_rounds[-1]
        assert Path(last['prefix']+'.bed').read_bytes() == Path(str(five)+'.bed').read_bytes()
        assert rows(str(five)+'.pdr-windows.tsv') == rows(last['prefix']+'.pdr-windows.tsv')
    else:
        assert Path(str(five)+'.before-expansion.bed').read_bytes()==Path(str(five)+'.bed').read_bytes()
        assert Path(rounds[-1]['prefix']+'.bed').read_bytes()==Path(str(five)+'.bed').read_bytes()
    assert rows(str(five)+'.before-expansion.dimer-summary.tsv') == rows(str(one)+'.before-expansion.dimer-summary.tsv')
    # The current comparison plot still works with initial baseline / final trial.
    subprocess.run([sys.executable, str(root/'scripts/plot_pdr_expansion.py'), str(five), '--no-links'],
                   cwd=root, check=True, capture_output=True)
    # A zero-risk first pass stops rather than performing five identical passes.
    clear = tmp/'clear'
    result = subprocess.run(base + ['-o', str(clear), '--dimer-dg-cutoff', '-10000', '--pdr-expansion-rounds', '5'],
                            cwd=root, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr
    assert len(rows(str(clear)+'.expansion-rounds.tsv')) == 1
    assert '# stop_reason\tno_affected_primers' in Path(str(clear)+'.expansion-rounds.tsv').read_text()
print('PASS: round limits, cumulative windows, consistent promotion, comparison plot and early stop')
