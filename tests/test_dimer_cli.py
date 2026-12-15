from pathlib import Path
import subprocess
import tempfile
import sys

binary = str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory(prefix='dimer-cli-') as tmp:
    out = Path(tmp)/'result'
    base = [binary, '-i', str(Path(tmp)/'missing.fa'), '-o', str(out)]
    def run(extra):
        return subprocess.run(base+extra, text=True, capture_output=True)
    for flags in [
        ['--dimer-min-temp', '62', '--dimer-max-temp', '58'],
        ['--dimer-min-temp', 'nan', '--dimer-max-temp', '62'],
        ['--dimer-min-temp', '58', '--dimer-max-temp', 'inf'],
        ['--dimer-min-temp', '-273.15', '--dimer-max-temp', '62'],
    ]:
        r = run(flags)
        assert r.returncode != 0
        assert 'Dimer temperatures' in r.stderr or 'Specify both' in r.stderr, r.stderr
        assert not Path(str(out)+'.args').exists()
    r = run(['--dimer-min-temp', '58', '--dimer-max-temp', '62'])
    args_path = Path(str(out)+'.args')
    saved = args_path.read_text()
    assert 'dimer_min_temp = 58' in saved and 'dimer_max_temp = 62' in saved
    assert '58 to 62 (minimum dG, cal/mol)' in r.stdout
    r = run(['--args', str(args_path)])
    assert '58 to 62 (minimum dG, cal/mol)' in r.stdout
    r = run(['--off-target-temp', '60'])
    assert '58 to 62 (minimum dG, cal/mol)' in r.stdout
    r = run([])
    assert '58 to 62 (minimum dG, cal/mol)' in r.stdout
    r = run(['--dimer-min-temp', '59'])
    assert '59 to 62 (minimum dG, cal/mol)' in r.stdout
    r = run(['--dimer-max-temp', '61'])
    assert '58 to 61 (minimum dG, cal/mol)' in r.stdout
    r = run(['--dimer-min-temp', '60', '--dimer-max-temp', '60'])
    assert '60 to 60 (minimum dG, cal/mol)' in r.stdout
print('PASS: CLI validation, config round trip, explicit range, singleton and default overrides')
