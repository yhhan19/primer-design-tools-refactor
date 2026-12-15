from pathlib import Path
import subprocess,sys,tempfile,re
binary=str(Path(sys.argv[1]).resolve())
source=Path(sys.argv[2])
help_result=subprocess.run([binary,'--help-all'],capture_output=True,text=True)
assert help_result.returncode==0
help_text=help_result.stderr
parser=source.read_text().split('static Args parse_args(int argc')[1]
# Every spelling the parser accepts (preferred, alias or deprecated) must be documented.
calls=re.findall(r'(?:is_flag|match_option)\(cur, ([^)]*\}?)\)',parser)
flags={flag for call in calls for flag in re.findall(r'"(-[^"]+)"',call)}
assert '--dimer-iterations' in flags and '-Lx' in flags,flags
for flag in flags:
    assert re.search(re.escape(flag)+r'(?=\s|,)',help_text),flag
assert 'default -15000' in help_text
assert 'default 20' in help_text and 'default midpoint' in help_text
assert '--dimer-restarts' in help_text and '--dimer-iterations' in help_text and '5 * -I' not in help_text
assert subprocess.run([binary],capture_output=True).returncode==2
with tempfile.TemporaryDirectory() as tmp:
    out=Path(tmp)/'out'
    base=[binary,'--experimental','-i',str(Path(tmp)/'missing.fa'),'-o',str(out)]
    def run(extra): return subprocess.run(base+extra,capture_output=True,text=True)
    def saved(): return {k.strip():v.strip() for k,v in (line.split('=',1) for line in Path(str(out)+'.args').read_text().splitlines() if '=' in line)}
    result=run(['-a','risk.txt','--off-target-max-adjacent-mismatches','3','-G','-12345','--dimer-iterations','10','--mv','55','--dv','2','--dntp','0.7','--dna','250','--off-target-temp','40','--dimer-bad-percent','0.5'])
    for text in ['Rate file (-a)  : risk.txt','Pipeline mode   : PDR only','Mismatch mode   : adjacent','Encoded threshold: 7','SA restarts     : 400','SA proposals    : 10','SA initial temp : 1','Forward limit   : 80','Reverse limit   : 80','Monovalent (mM) : 55','Divalent (mM)   : 2','dNTP (mM)       : 0.7','DNA conc (nM)   : 250','Off-target temp (C): 40','Off-target dG cutoff (cal/mol): -12345']:
        assert text in result.stdout,text
    assert '--dimer-bad-percent 0.5' in result.stdout
    values=saved()
    assert values['rate_file']=='risk.txt' and values['off_target_max_adjacent_mismatches']=='3' and 'off_target_max_mismatches' not in values
    result=run(['--args',str(out)+'.args'])
    assert 'Mismatch mode   : adjacent' in result.stdout and 'Rate file (-a)  : risk.txt' in result.stdout
    assert saved()==values
    result=run(['-H','1'])
    assert 'Mismatch mode   : standard' in result.stdout and saved()['off_target_max_mismatches']=='1'
    # Ensure every persisted setting appears in a corresponding log section.
    for section in ['Program Parameters','PDR Parameters','Primer3 Parameters','Off-target Search Parameters','Dimer Parameters','Thermo parameters']:
        assert section in result.stdout
    for flag in ['--dimer-iterations','-I','--threads','-t','-H','--p3-min-size']:
        result=run([flag,'-1'])
        assert result.returncode==2 and 'must be nonnegative' in result.stderr
print('PASS: every CLI flag documented; complete parameter log; rate/mismatch round trip; safe no-argument invocation')
