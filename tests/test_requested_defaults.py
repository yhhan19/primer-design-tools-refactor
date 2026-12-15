from pathlib import Path
import subprocess,sys,tempfile
binary=str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory() as tmp:
    output=Path(tmp)/'result'
    base=[binary,'--experimental','-i',str(Path(tmp)/'missing.fa'),'-o',str(output)]
    expected={'pdr_search':'midpoint','candidate_min_return':'5','dimer_min_temp':'58','dimer_max_temp':'62','dimer_objectives':'min-affected-primers','dimer_bound_cutoff':'0.0001','dimer_bad_percent':'1','dimer_final_objective':'min-affected-primers','dimer_restarts':'400','pdr_expansion':'1'}
    def run(flags):
        result=subprocess.run(base+flags,text=True,capture_output=True)
        assert 'Error parsing arguments' not in result.stderr,result.stderr
        return {key.strip():value.strip() for key,value in (line.split('=',1) for line in Path(str(output)+'.args').read_text().splitlines() if '=' in line)}
    defaults=run([])
    assert all(defaults[k]==v for k,v in expected.items())
    restored=run(['--args',str(output)+'.args'])
    assert all(restored[k]==v for k,v in expected.items())
    overrides=run(['--pdr-search','fixed','--dimer-objectives','sum','--dimer-min-temp','60','--dimer-max-temp','60'])
    assert overrides['pdr_search']=='fixed'
    assert overrides['dimer_final_objective']=='sum' and overrides['dimer_min_temp']=='60'
print('PASS: requested defaults, saved configuration, round trip and explicit overrides')
