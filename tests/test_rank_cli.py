from pathlib import Path
import subprocess,sys,tempfile
binary=str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory(prefix='rank-cli-') as tmp:
    out=Path(tmp)/'result'
    base=[binary,'--experimental','-i',str(Path(tmp)/'missing.fa'),'-o',str(out)]
    def run(flags): return subprocess.run(base+flags,text=True,capture_output=True)
    for value in ['-1','100','101','nan','inf','1abc']:
        result=run(['--dimer-bad-percent',value])
        assert result.returncode!=0 and '--dimer-bad-percent' in result.stderr,result.stderr
        assert not Path(str(out)+'.args').exists()
    for value in ['0','0.5','1','99.9']:
        result=run(['--dimer-bad-percent',value])
        assert 'Dimer bad %     : '+value in result.stdout,result.stdout
        args=Path(str(out)+'.args')
        assert 'dimer_bad_percent = '+value in args.read_text()
        result=run(['--args',str(args)])
        assert 'Dimer bad %     : '+value in result.stdout,result.stdout
    result=run([])
    assert 'Dimer bad %     : 1\n' in result.stdout
    args=Path(str(out)+'.args')
    for value in ['-1','100','nan','inf','2garbage']:
        args.write_text('dimer_bad_percent = '+value+'\n')
        result=run(['--args',str(args)])
        assert result.returncode!=0 and '--dimer-bad-percent' in result.stderr,result.stderr
    args.write_text('dimer_bad_percent = 0.5\n')
    result=run(['--args',str(args),'--dimer-bad-percent','2'])
    assert 'Dimer bad %     : 2\n' in result.stdout
    help_result=subprocess.run([binary,'--help-all'],text=True,capture_output=True)
    assert '--dimer-bad-percent' in help_result.stderr
print('PASS: rank percentage defaults, validation, config round trip and CLI override')
