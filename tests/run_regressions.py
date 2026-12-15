"""Run the existing regression suites from Linux/WSL; retain per-test logs."""
import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import subprocess
import sys
import time

parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--binary',default='bin/dpro')
parser.add_argument('--cpp',action='store_true',help='Also compile and run C++ regression programs')
parser.add_argument('--jobs',type=int,default=2)
parser.add_argument('--timeout',type=int,default=300,help='Timeout per test command, in seconds')
parser.add_argument('--out-dir',default='build/software-tests')
parser.add_argument('--only',nargs='+',help='Run only the named tests (without .py/.cpp suffixes)')
args=parser.parse_args()
if args.jobs<1 or args.timeout<1: parser.error('jobs and timeout must be positive')
root=Path(__file__).resolve().parents[1]
def resolved(path):
    p=Path(path)
    return p.resolve() if p.is_absolute() else (root/p).resolve()
binary=resolved(args.binary)
if not binary.is_file(): parser.error('Build first with make -j8')
out=resolved(args.out_dir);out.mkdir(parents=True,exist_ok=True)
cases=[]
for script in sorted((root/'tests').glob('test_*.py')):
    command=[sys.executable,str(script)]
    if script.stem!='test_panel_inspection': command.append(str(binary))
    if script.stem=='test_parameter_audit': command.append(str(root/'src/main.cpp'))
    cases.append((script.stem,[],command))
if args.cpp:
    objects=[root/'build'/f'{p.stem}.o' for p in sorted((root/'src').glob('*.cpp')) if p.stem!='main']
    p3=['libprimer3','thal_primer','dpal_primer','oligotm','p3_seq_lib','read_boulder','print_boulder','format_output','masker','amplicontm']
    objects += [root/'primer3/src'/f'{name}.o' for name in p3]
    if any(not p.is_file() for p in objects): parser.error('Build Primer3 and dpro before --cpp')
    config=str(root/'primer3/src/primer3_config')
    for source in sorted((root/'tests').glob('test_*.cpp')):
        directory=out/source.stem;directory.mkdir(exist_ok=True)
        executable=directory/source.stem
        fixture=str(directory/'fixture')
        if source.stem in ('test_dimer_orientation','test_dimer_range','test_candidate_pairs','test_duplex_binding','test_pair_msa','test_pair_binding','test_primer_quality','test_minmax_expansion','test_pair_objectives','test_fraction_bound_vs_primer3'):
            extra=[config]
        elif source.stem in ('test_dimer_labels','test_amplicon_search'):
            extra=[config,fixture]
        elif source.stem in ('test_expansion_layout','test_rank_bottleneck'):
            extra=[]
        else:
            extra=[fixture]
        compile_command=['g++','-O2','-std=c++17','-pthread','-I.','-Isrc','-Iprimer3/src',
                         str(source),*[str(p) for p in objects],'-lm','-o',str(executable)]
        cases.append((source.stem,compile_command,[str(executable),*extra]))
if args.only:
    unknown=set(args.only)-{case[0] for case in cases}
    if unknown: parser.error('Unknown tests (C++ cases require --cpp): '+', '.join(sorted(unknown)))
    cases=[case for case in cases if case[0] in args.only]

def run(case):
    name,compile_command,command=case
    start=time.monotonic();status='PASS';detail=''
    path=out/(name+'.log')
    try:
        with path.open('w') as log:
            for step in (compile_command,command):
                if not step: continue
                log.write(json.dumps(step)+'\n');log.flush()
                result=subprocess.run(step,cwd=root,stdout=log,stderr=subprocess.STDOUT,timeout=args.timeout)
                if result.returncode:
                    status='FAIL';detail=f'exit {result.returncode}';break
    except subprocess.TimeoutExpired:
        status='FAIL';detail='timeout'
    except OSError as error:
        status='FAIL';detail=str(error)
    return dict(test=name,status=status,seconds=round(time.monotonic()-start,2),detail=detail,log=str(path))

results=[]
with ThreadPoolExecutor(max_workers=args.jobs) as executor:
    for future in as_completed([executor.submit(run,case) for case in cases]):
        result=future.result();results.append(result)
        print(f'[{result["status"]}] {result["test"]} ({result["seconds"]:.1f} s) {result["detail"]}',flush=True)
results.sort(key=lambda r:r['test'])
failed=[r for r in results if r['status']=='FAIL']
report=dict(passed=len(results)-len(failed),failed=len(failed),tests=results)
(out/'summary.json').write_text(json.dumps(report,indent=2)+'\n')
print(f'{report["passed"]}/{len(results)} passed. Report: {out/"summary.json"}')
for result in failed: print(f'FAIL {result["test"]}: {result["log"]}')
sys.exit(bool(failed))
