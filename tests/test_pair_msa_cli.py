from pathlib import Path
import subprocess,sys,tempfile
binary=str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as tmp:
    out=Path(tmp)/'result';args_path=Path(str(out)+'.args')
    base=[binary,'-i',str(Path(tmp)/'missing.fa'),'-o',str(out)]
    def run(flags):return subprocess.run(base+flags,text=True,capture_output=True)
    for flags in [['--pair-min-relative-bound','-0.1'],['--pair-min-relative-bound','1.1'],['--pair-min-relative-bound','nan'],['--pair-min-relative-bound','inf'],['--pair-max-return','-1'],['--pair-3prime-window','0'],['--pair-max-3prime-mismatches','6'],['--pair-max-mismatches','-1']]:
        r=run(flags);assert r.returncode and '--pair-' in r.stderr,r.stderr
        assert not args_path.exists()
    r=run([])
    saved=args_path.read_text()
    for text in ['pair_min_relative_bound = 0.5','pair_max_return = 0','pair_max_mismatches = 2','pair_max_3prime_mismatches = 0','pair_3prime_window = 5']:
        assert text in saved,text
    assert 'joint bound fraction desc' in r.stdout
    for flags in [['--dna','0'],['--dna','-1'],['--dna','nan'],['--off-target-temp','-273.15'],['--off-target-temp','nan']]:
        rejected=run(flags)
        assert rejected.returncode and flags[0] in rejected.stderr,rejected.stderr
    r=run(['--pair-min-relative-bound','0.8','--pair-max-return','300','--pair-max-mismatches','3','--pair-max-3prime-mismatches','1','--pair-3prime-window','4'])
    expected=args_path.read_text().splitlines()[1:]
    r=run(['--args',str(args_path)])
    assert args_path.read_text().splitlines()[1:]==expected
    assert 'Relative bound  : 0.8 times best pair' in r.stdout
    assert 'Pair cap        : 300 per PDR' in r.stdout
    assert 'Max mismatches  : 3 per primer' in r.stdout
    assert 'Max 3-prime mm  : 1 per primer' in r.stdout
    assert '3-prime window  : 4 bases' in r.stdout
    for invalid in ['pair_min_relative_bound = 0.5garbage','pair_min_relative_bound = -0.1','pair_min_relative_bound = 1.1','pair_min_relative_bound = nan','pair_max_return = 20garbage','pair_max_return = -1','pair_max_return = 2.5','pair_max_mismatches = -1']:
        args_path.write_text(invalid+'\n')
        r=run(['--args',str(args_path)])
        assert r.returncode and '--pair-' in r.stderr,r.stderr
    # Retired keys and flags load with a warning and change nothing.
    args_path.write_text('pair_keep_percent = 20\npair_min_return = 5\n')
    r=run(['--args',str(args_path)])
    assert 'pair_keep_percent is ignored' in r.stderr and 'pair_min_return is ignored' in r.stderr,r.stderr
    assert 'Pair cap        : none' in r.stdout
    r=run(['--pair-keep-percent','50','--pair-min-return','10'])
    assert '--pair-keep-percent is retired and ignored' in r.stderr,r.stderr
    assert 'pair_keep_percent' not in args_path.read_text()
print('PASS: pair MSA parameter defaults, validation, logging, configuration replay and retired retention keys')
