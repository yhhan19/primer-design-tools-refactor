"""Experimental settings are rejected unless --experimental is given, from the CLI or saved args."""
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())

with tempfile.TemporaryDirectory(prefix='dpro experimental ') as tmp:
    tmp = Path(tmp)
    out = tmp / 'out'
    args_file = Path(str(out) + '.args')
    base = [binary, '-i', str(tmp / 'missing.fa'), '-o', str(out)]

    def run(flags):
        args_file.unlink(missing_ok=True)
        return subprocess.run(base + flags, text=True, capture_output=True)

    def saved():
        return {k.strip(): v.strip() for k, v in
                (line.split('=', 1) for line in args_file.read_text().splitlines() if '=' in line)}

    ERROR = 'Experimental settings require --experimental ('

    def rejected(result, setting):
        message = result.stdout + result.stderr
        return (result.returncode != 0 and not args_file.exists()
                and ERROR in message and setting in message)

    # Standard settings: accepted (the run then stops on the missing input), mode reported off.
    result = run([])
    assert 'Experimental    : off' in result.stdout and saved()['experimental'] == '0'
    for flags in (['--pdr-objective', 'pair-binding'], ['--pdr-objective', 'binding'],
                  ['--pdr-objective', 'coverage'],
                  ['--dimer-objectives', 'min-affected-primers'],
                  ['--dimer-final-objective', 'min-affected-primers'], ['--dimer-landscape-points', '0']):
        result = run(flags)
        assert args_file.exists() and ERROR not in result.stdout + result.stderr, flags

    # Experimental settings: rejected before anything is saved, naming the setting.
    for flags, setting in ((['--dimer-objectives', 'sum'], '--dimer-objectives sum'),
                           (['--pdr-search', 'fixed'], '--pdr-search fixed'),
                           (['--pdr-objective', 'primer-binding'], '--pdr-objective primer-binding'),
                           (['--pdr-objective', 'site'], '--pdr-objective site-variation'),
                           (['--pdr-objective', 'site-variation'], '--pdr-objective site-variation'),
                           (['--off-target-max-adjacent-mismatches', '1'], '--off-target-max-adjacent-mismatches'),
                           (['-k', '6'], '--off-target-seed-length'),
                           (['--off-target-mode', 'single'], '--off-target-mode single'),
                           (['--dimer-bad-percent', '2'], '--dimer-bad-percent'),
                           (['--dimer-landscape-points', '5'], '--dimer-landscape-*')):
        assert rejected(run(flags), setting), flags

    # With the switch (in any position): accepted, reported and saved.
    result = run(['--dimer-objectives', 'sum', '--experimental'])
    assert 'Experimental    : ON -- --dimer-objectives sum' in result.stdout
    values = saved()
    assert values['experimental'] == '1' and values['dimer_objectives'] == 'sum'
    result = run(['--experimental'])
    assert 'Experimental    : allowed (none used)' in result.stdout

    # Saved configs: rerun as saved; without the key they need the CLI switch.
    run(['--experimental', '--pdr-search', 'fixed'])
    config = tmp / 'config.args'
    config.write_text(args_file.read_text())
    assert args_file.exists()
    result = run(['--args', str(config)])
    assert args_file.exists() and 'ON -- --pdr-search fixed' in result.stdout
    config.write_text(config.read_text().replace('experimental = 1', 'experimental = 0'))
    assert rejected(run(['--args', str(config)]), '--pdr-search fixed')
    result = run(['--args', str(config), '--experimental'])
    assert args_file.exists() and saved()['experimental'] == '1'
    config.write_text(config.read_text().replace('experimental = 0', 'experimental = yes'))
    assert run(['--args', str(config)]).returncode != 0 and not args_file.exists()

    # Help: the switch is documented; experimental flags are listed in --help-all only.
    common = subprocess.run([binary, '--help'], text=True, capture_output=True).stderr
    complete = subprocess.run([binary, '--help-all'], text=True, capture_output=True).stderr
    assert '--experimental' in common and '--dimer-landscape-points' not in common
    assert 'Experimental settings (rejected unless --experimental is given)' in complete
    assert '--dimer-landscape-points' in complete

print('PASS: experimental settings gated on the CLI and in saved args; standard settings unaffected')
