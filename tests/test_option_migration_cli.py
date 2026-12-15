"""Compatibility aliases, deprecated config migration and expansion defaults."""
from pathlib import Path
import subprocess
import sys
import tempfile

binary = str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as directory:
    tmp = Path(directory)
    prefix = tmp / 'result'
    config = tmp / 'legacy.args'
    base = [binary, '--experimental', '-i', str(tmp / 'missing.fa'), '-o', str(prefix)]

    def run(flags):
        return subprocess.run(base + flags, text=True, capture_output=True)

    def settings(flags):
        result = run(flags)
        assert 'Args saved to:' in result.stdout, result.stderr
        values = {k.strip(): v.strip() for k, v in
                  (line.split('=', 1) for line in Path(str(prefix) + '.args').read_text().splitlines()
                   if '=' in line)}
        return result, values

    config.write_text('p3_weighted_keep_percent = 20\nnum_return = 7\n')
    result, values = settings(['--args', str(config)])
    assert 'deprecated config key' in result.stderr
    assert 'p3_weighted_keep_percent' not in values and values['candidate_min_return'] == '7'
    assert 'num_return' not in values
    result = run(['--p3-weighted-keep-percent', '20'])
    assert result.returncode == 2 and 'Unknown option' in result.stderr
    result, values = settings(['--p3-num-return', '6'])
    assert 'deprecated' in result.stderr and values['candidate_min_return'] == '6'
    _, values = settings(['--candidate-min-return', '8'])
    assert values['candidate_min_return'] == '8'
    for flags, deprecated in (
            (['--amplicon-min-length', '260', '--amplicon-max-length', '410', '--pdr-length', '30'], False),
            (['--amplicon-min', '260', '--amplicon-max', '410', '-Lp', '30'], True),
            (['-Lx', '260', '-Ln', '410', '-Lp', '30'], True)):
        result, values = settings(flags)
        assert (values['amplicon_min_length'], values['amplicon_max_length'],
                values['pdr_length']) == ('260', '410', '30')
        assert ('is deprecated; use --amplicon-min-length' in result.stderr) == deprecated

    # Renamed CLI options: old spellings warn and set the same saved key.
    for old, new, value, key in (
            ('-Ux', '--pdr-max-score', '9000', 'pdr_max_score'),
            ('--pair-bound-relative-min', '--pair-min-relative-bound', '0.25', 'pair_min_relative_bound'),
            ('--off-target-amp-max', '--off-target-max-product', '900', 'off_target_max_product'),
            ('--temp', '--off-target-temp', '40', 'off_target_temp'),
            ('--dimer-methods', '--dimer-objectives', 'min-max', 'dimer_objectives'),
            ('--dimer-landscape-min', '--dimer-landscape-min-cutoff', '-4500', 'dimer_landscape_min_cutoff')):
        result, legacy = settings([old, value])
        assert f'{old} is deprecated; use {new}' in result.stderr, result.stderr
        result, current = settings([new, value])
        assert 'deprecated' not in result.stderr and legacy[key] == current[key] == value
    for short, long, value, key in (('-t', '--threads', '2', 'threads'),
                                    ('-S', '--seed', '7', 'seed'),
                                    ('-G', '--off-target-dg-cutoff', '-12000', 'off_target_dg_cutoff')):
        result, values = settings([short, value])
        assert 'deprecated' not in result.stderr and values[key] == value
        assert settings([long, value])[1][key] == value

    # Main dimer budget: --dimer-iterations is proposals per restart; legacy -I N meant 5N.
    _, values = settings([])
    assert values['dimer_iterations'] == '5000' and 'iter' not in values
    _, values = settings(['--dimer-iterations', '7'])
    assert values['dimer_iterations'] == '7'
    result, values = settings(['-I', '2'])
    assert '-I is deprecated' in result.stderr and values['dimer_iterations'] == '10'

    # Saved configurations written with the old keys still load.
    config.write_text('len_amp = 410\nlen_amp_min = 260\nlen_PDR = 30\nu_max = 9000\n'
                      'iter = 3\nthreshold = 1\nthreshold_mode = adjacent\nkmer_len = 6\n'
                      'dg_thres = -12000\ntemp = 40\ndna_conc = 250\nnthreads = 2\n'
                      'dimer_methods = min-max\ndimer_select = min-max\n'
                      'dimer_temp_min = 59\ndimer_temp_max = 61\n'
                      'dimer_landscape_min = -4500\ndimer_landscape_max = -2500\n')
    _, values = settings(['--args', str(config)])
    expected = {'amplicon_max_length': '410', 'amplicon_min_length': '260', 'pdr_length': '30',
                'pdr_max_score': '9000', 'dimer_iterations': '15',
                'off_target_max_adjacent_mismatches': '1', 'off_target_seed_length': '6',
                'off_target_dg_cutoff': '-12000', 'off_target_temp': '40', 'dna': '250',
                'threads': '2', 'dimer_objectives': 'min-max', 'dimer_final_objective': 'min-max',
                'dimer_min_temp': '59', 'dimer_max_temp': '61',
                'dimer_landscape_min_cutoff': '-4500', 'dimer_landscape_max_cutoff': '-2500'}
    assert all(values[k] == v for k, v in expected.items()), values
    for old in ('len_amp', 'iter', 'threshold', 'threshold_mode', 'dg_thres', 'temp', 'dimer_methods'):
        assert old not in values, old
    _, values = settings([])
    assert values['pdr_expansion'] == '1'
    assert values['dimer_cache'] == 'auto'
    _, values = settings(['--dimer-cache', 'off'])
    assert values['dimer_cache'] == 'off'
    config.write_text('dimer_cache = cache-from-config\n')
    _, values = settings(['--dimer-cache', 'off', '--args', str(config)])
    assert values['dimer_cache'] == 'cache-from-config'
    _, values = settings(['--args', str(config), '--dimer-cache', 'off'])
    assert values['dimer_cache'] == 'off'
    _, values = settings(['--no-pdr-expansion'])
    assert values['pdr_expansion'] == '0'
    result, values = settings(['--no-expand-affected-pdrs'])
    assert 'deprecated' in result.stderr and values['pdr_expansion'] == '0'
    modes = [['--pdr-search', 'fixed'], ['-a', 'risk.txt'],
             ['--dimer-landscape-only', '--dimer-landscape-points', '2']]
    for mode in modes:
        _, values = settings(mode)
        assert values['pdr_expansion'] == '0'
        for flags in (mode + ['--pdr-expansion'], ['--pdr-expansion'] + mode):
            result = run(flags)
            assert result.returncode == 2 and '--pdr-expansion requires' in result.stderr
    config.write_text('expand_affected_pdrs = 0\n')
    assert settings(['--pdr-expansion', '--args', str(config)])[1]['pdr_expansion'] == '0'
    assert settings(['--args', str(config), '--pdr-expansion'])[1]['pdr_expansion'] == '1'
    config.write_text('pdr_expansion = 1\n')
    assert run(['--args', str(config), '--pdr-search', 'fixed']).returncode == 2
    standard = subprocess.run([binary, '--help'], text=True, capture_output=True)
    complete = subprocess.run([binary, '--help-all'], text=True, capture_output=True)
    assert standard.returncode == complete.returncode == 0
    assert '--candidate-min-return' not in standard.stderr
    assert '--candidate-min-return' in complete.stderr and '--dimer-start-prefix' in complete.stderr
    assert '--p3-weighted-keep-percent' not in complete.stderr
    for key in ('unknown_setting', 'panel_repair'):
        config.write_text(key + ' = 1\n')
        assert run(['--args', str(config)]).returncode == 2
print('PASS: aliases, migration warnings, expansion mode defaults, ordering and help')
