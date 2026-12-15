"""PDR feasibility uses Primer3 counts; downstream variation settings do not gate it."""
from pathlib import Path
import random
import subprocess
import sys
import tempfile

binary=str(Path(sys.argv[1]).resolve())
with tempfile.TemporaryDirectory(prefix='removed pdr precheck ') as directory:
    tmp=Path(directory)
    missing=[binary,'--experimental','-i',str(tmp/'missing.fa'),'-o',str(tmp/'config')]
    help_result=subprocess.run([binary,'--help-all'],text=True,capture_output=True)
    assert '--pdr-coverage-deficit' not in help_result.stdout+help_result.stderr
    rejected=subprocess.run(missing+['--pdr-coverage-deficit','5'],text=True,capture_output=True)
    assert rejected.returncode==2 and 'Unknown option: --pdr-coverage-deficit' in rejected.stderr
    legacy=tmp/'legacy.args'
    legacy.write_text('pdr_coverage_deficit = 5\npdr_min_candidates = 1\n')
    result=subprocess.run(missing+['--args',str(legacy)],text=True,capture_output=True)
    assert 'removed config key pdr_coverage_deficit is ignored' in result.stderr
    saved=(tmp/'config.args').read_text()
    assert 'pdr_coverage_deficit' not in saved and 'pdr_min_candidates = 1' in saved

    rng=random.Random(517)
    reference=''.join(rng.choice('ACGT') for _ in range(1200))
    variants=[reference]*4
    for i in [2,3]:
        seq=list(reference)
        for pos in range(300,900,3):seq[pos]=next(b for b in 'ACGT' if b!=seq[pos])
        variants[i]=''.join(seq)
    fasta=tmp/'synthetic.fa'
    fasta.write_text(''.join(f'>sample{i}\n{s}\n' for i,s in enumerate(variants)))
    rates=tmp/'risk.txt';rates.write_text('0\n'*1200)
    panels=[]
    for name,mismatches,terminal in [('strict',0,0),('lenient',100,5)]:
        prefix=tmp/name
        result=subprocess.run([binary,'--experimental','-i',str(fasta),'-o',str(prefix),'-a',str(rates),
            '--pdr-min-candidates','1','--pair-max-mismatches',str(mismatches),
            '--pair-max-3prime-mismatches',str(terminal),'--console-mode','plain'],
            text=True,capture_output=True,timeout=60)
        assert result.returncode==0,result.stdout+result.stderr
        assert 'Primer3 accepted' in result.stdout
        assert 'Local PDR coverage' not in result.stdout and 'Tiling-aware local coverage' not in result.stdout
        assert not list(tmp.glob(name+'.segment*.pdr-precheck.tsv'))
        panels.append(Path(str(prefix)+'.pdr').read_text())
    assert panels[0]==panels[1]
print('PASS: removed PDR variation option/audits, legacy args replay, Primer3-only feasibility and unchanged PDR placements across mismatch settings')
