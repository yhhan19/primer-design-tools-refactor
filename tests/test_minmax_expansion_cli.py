"""Synthetic min-max expansion: cutoff-independent targeting and round acceptance."""
import csv
from pathlib import Path
import random
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[1]
binary = str(Path(sys.argv[1]).resolve())

def rows(path):
    return list(csv.DictReader((line for line in Path(path).read_text().splitlines()
                                if line and not line.startswith('#')), delimiter='\t'))

with tempfile.TemporaryDirectory(prefix='dpro minmax ') as directory:
    directory = Path(directory)
    rng = random.Random(2718)
    source = directory/'synthetic.fasta'
    source.write_text('>synthetic\n' + ''.join(rng.choices('ACGT', k=1600)) + '\n')
    prefix = directory/'panel'
    command = [binary, '--experimental', '-i', str(source), '-o', str(prefix), '--dimer-iterations', '5',
               '--dimer-restarts', '3', '--dimer-objectives', 'min-max',
               '--dimer-min-temp', '85', '--dimer-max-temp', '85',
               '--pdr-expansion-rounds', '3', '--console-mode', 'plain']
    result = subprocess.run(command, cwd=root, text=True, capture_output=True)
    assert result.returncode == 0, result.stderr + result.stdout[-4000:]
    audit_path = Path(str(prefix)+'.expansion-rounds.tsv')
    rounds = rows(audit_path)
    assert 1 <= len(rounds) <= 3
    # At this temperature the synthetic panel has no interactions below the
    # display cutoff. Min-max must still find and expand its worst endpoints.
    assert int(rounds[0]['pool1_before']) + int(rounds[0]['pool2_before']) == 0
    assert '# stop_reason\tno_affected_primers' not in audit_path.read_text()
    for index, row in enumerate(rounds):
        assert row['expansion_objective'] == 'min-max'
        gains = []
        for pool in (1, 2):
            before = float(row[f'pool{pool}_worst_dg_before'])
            after = float(row[f'pool{pool}_worst_dg_after'])
            assert after >= before
            gains.append(after > before)
            if index:
                assert before == float(rounds[index-1][f'pool{pool}_worst_dg_after'])
        if row['status'] == 'accepted':
            assert any(gains)
            if index + 1 < 3:
                assert index + 1 < len(rounds)  # Zero affected count is not a stop.
        else:
            assert not any(gains) and index + 1 == len(rounds)
        report = Path(row['prefix']+'.expansion.tsv').read_text()
        assert '# expansion_objective\tmin-max' in report
        targets = [line for line in report.splitlines() if line.startswith('# bottleneck_target\t')]
        assert targets
        # A real generation/reselection pass must have happened despite zero
        # cutoff-affected primers, rather than immediately declaring no targets.
        assert '# status\tno_new_compatible_pairs' not in report
    accepted = [row for row in rounds if row['status'] == 'accepted']
    retained = accepted[-1]['prefix'] if accepted else str(prefix)+'.before-expansion'
    assert Path(retained+'.bed').read_bytes() == Path(str(prefix)+'.bed').read_bytes()
print('PASS: min-max targets bottlenecks with zero affected primers and keeps objective monotonic')
