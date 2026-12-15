"""Experimental PDR objectives are opt-in and configuration-safe."""
from pathlib import Path
import subprocess,sys,tempfile
binary=str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as directory:
    tmp=Path(directory);prefix=tmp/'output'
    base=[binary,'--experimental','-i',str(tmp/'missing.fa'),'-o',str(prefix)]
    def run(flags):return subprocess.run(base+flags,text=True,capture_output=True)
    result=run([])
    config=Path(str(prefix)+'.args')
    assert 'pdr_objective = pair-binding\n' in config.read_text()
    assert 'pdr_top_primers = 5\n' in config.read_text()
    for mode in ['site-variation','primer-coverage','primer-binding','pair-binding','coverage']:
        result=run(['--pdr-objective',mode,'--pdr-top-primers','3','--pdr-top-pairs','7'])
        assert 'pdr_objective = '+mode+'\n' in config.read_text()
        assert 'pdr_top_primers = 3\n' in config.read_text()
        assert 'pdr_top_pairs = 7\n' in config.read_text()
        assert 'PDR objective   : '+mode in result.stdout
        replay=run(['--args',str(config)])
        assert 'pdr_objective = '+mode+'\n' in config.read_text()
    for flags in [['--pdr-objective','bad'],['--pdr-objective','pair-coverage'],['--pdr-top-primers','0'],['--pdr-top-primers','-1'],
                  ['--pdr-top-primers','2.5'],['--pdr-top-pairs','0'],['--pdr-top-pairs','-1'],['--pdr-top-pairs','2.5'],
                  ['--pdr-objective','pair-binding','-a','risk.txt'],['--pdr-objective','primer-coverage','-a','risk.txt']]:
        result=run(flags)
        assert result.returncode==2 and '--pdr-' in result.stderr,result.stderr
    config.write_text('pdr_objective = pair-coverage\n')
    result=run(['--args',str(config)])
    assert result.returncode==2 and 'retired' in result.stderr and 'coverage' in result.stderr
    # Short names map to the canonical names saved in .args files.
    for alias,canonical in [('site','site-variation'),('binding','pair-binding'),('coverage','coverage')]:
        result=run(['--pdr-objective',alias])
        assert 'pdr_objective = '+canonical+'\n' in config.read_text(),(alias,result.stderr)
    for bad in ['0','-1','2.5']:
        config.write_text('pdr_top_pairs = '+bad+'\n')
        result=run(['--args',str(config)])
        assert result.returncode==2 and '--pdr-top-pairs' in result.stderr,result.stderr
        config.write_text('pdr_top_primers = '+bad+'\n')
        result=run(['--args',str(config)])
        assert result.returncode==2 and '--pdr-top-primers' in result.stderr,result.stderr
print('PASS: default objective pair-binding, experimental options, saved args/replay, invalid controls and site-risk conflict')
