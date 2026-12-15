"""Method defaults, explicit compatibility, saved settings and argument ordering."""
from pathlib import Path
import subprocess, sys, tempfile
binary = str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as tmp:
    tmp = Path(tmp)
    out = tmp / 'result'
    saved = Path(str(out) + '.args')
    config = tmp / 'settings.args'
    base = [binary, '--experimental', '-i', str(tmp/'missing.fa'), '-o', str(out)]
    def run(flags):
        return subprocess.run(base + flags, text=True, capture_output=True)
    def settings(flags):
        r = run(flags)
        assert 'Args saved to:' in r.stdout, r.stderr
        return {
            k.strip(): v.strip() for k, v in
            (line.split('=', 1) for line in saved.read_text().splitlines() if '=' in line)}
    for methods in ['', ',sum', 'sum,', 'sum,,min-max', 'sum,sum', 'wrong',
                    'min-affected-primers,sum']:
        r = run(['--dimer-objectives', methods])
        assert r.returncode == 2 and '--dimer-objectives' in r.stderr, r.stderr
    r = run(['--dimer-objectives', 'sum,min-max', '--dimer-final-objective', 'top-k-bound'])
    assert r.returncode == 2 and '--dimer-final-objective' in r.stderr
    for methods in ['sum', 'min-max', 'top-k-bound', 'sum,min-max,top-k-bound',
                    'min-below-cutoff', 'min-affected-amplicons', 'min-affected-primers']:
        values = settings(['--dimer-objectives', methods])
        assert values['dimer_objectives'] == methods
        assert values['dimer_final_objective'] == methods.split(',')[0]
        config.write_text(saved.read_text())
        assert settings(['--args', str(config)]) == values
    values = settings([])
    assert values['dimer_objectives'] == values['dimer_final_objective'] == 'min-affected-primers'
    assert values['dimer_bound_cutoff'] == '0.0001' and 'dimer_dg_cutoff' not in values
    r = run([])
    assert 'fraction bound > 0.0001 (= dG < -4089.7' in r.stdout, r.stdout
    # Fraction and dG cutoffs: later one wins, only the source is saved.
    values = settings(['--dimer-bound-cutoff', '0.01', '--dimer-dg-cutoff', '-4500'])
    assert values['dimer_dg_cutoff'] == '-4500' and 'dimer_bound_cutoff' not in values
    values = settings(['--dimer-dg-cutoff', '-4500', '--dimer-bound-cutoff', '0.01'])
    assert values['dimer_bound_cutoff'] == '0.01' and 'dimer_dg_cutoff' not in values
    config.write_text(saved.read_text())
    assert settings(['--args', str(config)]) == values
    for bad in ['0', '1', '-0.1', '1.5', 'nan']:
        r = run(['--dimer-bound-cutoff', bad])
        assert r.returncode == 2 and '--dimer-bound-cutoff' in r.stderr, (bad, r.stderr)
    r = run(['--dimer-objectives', 'sum', '--dimer-bound-cutoff', '0.01'])
    assert r.returncode == 2 and 'incompatible' in r.stderr, r.stderr
    config.write_text('dimer_objectives = sum,min-max,top-k-bound\n')
    assert settings(['--args', str(config)])['dimer_final_objective'] == 'sum'
    assert settings(['--args', str(config), '--dimer-final-objective', 'min-max'])['dimer_final_objective'] == 'min-max'
    # Methods, selection and cutoff each follow positional CLI/config ordering.
    config.write_text('dimer_objectives = min-max\ndimer_final_objective = min-max\n')
    assert settings(['--dimer-objectives', 'sum', '--args', str(config)])['dimer_objectives'] == 'min-max'
    assert settings(['--args', str(config), '--dimer-objectives', 'sum', '--dimer-final-objective', 'sum'])['dimer_objectives'] == 'sum'
    config.write_text('dimer_final_objective = min-max\n')
    methods = ['--dimer-objectives', 'sum,min-max']
    assert settings(methods + ['--dimer-final-objective', 'sum', '--args', str(config)])['dimer_final_objective'] == 'min-max'
    assert settings(methods + ['--args', str(config), '--dimer-final-objective', 'sum'])['dimer_final_objective'] == 'sum'
    config.write_text('dimer_dg_cutoff = -4000\n')
    assert settings(['--dimer-dg-cutoff', '-3500', '--args', str(config)])['dimer_dg_cutoff'] == '-4000'
    assert settings(['--args', str(config), '--dimer-dg-cutoff', '-3500'])['dimer_dg_cutoff'] == '-3500'
    for flags in [['--dimer-objectives', 'sum', '--dimer-dg-cutoff', '-4000'],
                  ['--dimer-dg-cutoff', '-4000', '--dimer-objectives', 'sum'],
                  ['--args', str(config), '--dimer-objectives', 'sum']]:
        r = run(flags)
        assert r.returncode == 2 and 'incompatible' in r.stderr, r.stderr
    config.write_text('dimer_objectives = sum\ndimer_dg_cutoff = -4000\n')
    r = run(['--args', str(config)])
    assert r.returncode == 2 and 'incompatible' in r.stderr
print('PASS: method selection, defaults, cutoff compatibility and positional precedence')
