"""Landscape-only mode, adaptive progress, combined SVG, and configurable budgets."""
import csv
from pathlib import Path
import re
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

binary=str(Path(sys.argv[1]).resolve())
root=Path(__file__).resolve().parents[1]
source=root/'scripts/aligned_sequences/segment_10.aligned.fasta'
with tempfile.TemporaryDirectory() as tmp:
    prefix=str(Path(tmp)/'landscape')
    # Pinned to site-variation: the dimer-landscape counts below were tuned to the panel
    # that objective produces, and it is no longer the default.
    base=[binary,'--experimental','--separate-svgs','-i',str(source),'-o',prefix,'--pdr-objective','site',
          '--dimer-objectives','min-affected-primers','--dimer-iterations','5',
          # Keep the selection cutoff inside the default landscape range [-5000,-2000].
          '--dimer-dg-cutoff','-3000']
    flags=['--dimer-landscape-only','--dimer-landscape-points','6','--dimer-landscape-adaptive',
           '--dimer-landscape-restarts','3','--dimer-landscape-iterations','20']
    run=subprocess.run(base+flags,cwd=root,text=True,capture_output=True)
    assert run.returncode==0,run.stderr
    log=run.stdout
    assert log.count('SA Search')==12,log
    assert log.count('Landscape search ')==12
    assert log.count('Landscape result:')==12
    assert 'lower range endpoint' in log and 'upper range endpoint' in log
    assert 'configured panel-selection cutoff' in log
    assert 'largest remaining interval priority' in log
    assert 'no selected primer panel was produced' in log
    assert 'method comparison' not in log
    for suffix in ('.bed','.coverage.svg','.bad-dimers.tsv','.dimer-summary.tsv',
                   '.pool1.min-affected-primers.primers.tsv','.pool1.dimer-methods.tsv',
                   '.pool1.landscape.primers.tsv','.pool1.landscape.svg'):
        assert not Path(prefix+suffix).exists(),suffix
    for cutoff, reason in re.findall(r'Landscape search \d+/\d+: cutoff = ([\d.-]+).*?\n  Next cutoff reason: ([^\n]+)',log):
        if reason.startswith('midpoint'):
            match=re.search(r'\[([\d.-]+), ([\d.-]+)\].*counts (\d+) -> (\d+); priority = ([\d.]+) \* \(1 \+ (\d+)\) = ([\d.]+)',reason)
            assert match,reason
            lo,hi,a,b,width,delta,priority=map(float,match.groups())
            assert float(cutoff)==(lo+hi)/2
            assert hi-lo==width and b-a==delta and priority==width*(1+delta)
    svg=ET.parse(prefix+'.landscape.svg').getroot()
    curves=[n for n in svg.iter() if n.get('class','').endswith('-curve')]
    assert len(curves)==2 and len({n.get('stroke') for n in curves})==2
    assert all(n.get('stroke-dasharray') for n in curves)
    assert len([n for n in svg.iter() if n.tag.endswith('line')])>=24
    for pool in (1,2):
        with open(prefix+f'.pool{pool}.landscape.tsv') as stream:
            rows=list(csv.DictReader(stream,delimiter='\t'))
        dots=[n for n in svg.iter() if n.get('class')==f'pool{pool}-point']
        assert len(dots)==len(rows)==6
        for dot,row in zip(dots,rows):
            title=''.join(dot.itertext())
            assert f'affected primers {row["raw_affected_primers"]}/{row["primers"]}' in title
    # Main-budget overrides are used by production selection and persisted.
    normal=str(Path(tmp)/'normal')
    run=subprocess.run(base+['-o',normal,'--dimer-restarts','2'],cwd=root,text=True,capture_output=True)
    assert run.returncode==0,run.stderr
    assert run.stdout.count('restarts=2, max_iter=5')==2
    assert 'dimer_restarts = 2' in Path(normal+'.args').read_text()
    for invalid in (['--dimer-restarts','0'],['--dimer-restarts','-1'],
                    ['--dimer-landscape-only'],flags+['--pdr-expansion']):
        bad=subprocess.run(base+invalid,cwd=root,text=True,capture_output=True)
        assert bad.returncode==2
print('PASS: landscape-only searches, adaptive decisions/results, two-pool dashed SVG, no selected panels and configurable main restarts')
