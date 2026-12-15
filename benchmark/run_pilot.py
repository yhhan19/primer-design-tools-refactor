"""Run every design tool on one benchmark dataset with matched settings.

Each run gets its own working directory; the command, wall time, peak RSS and
exit status are written to run.json beside the tool's own outputs.
Tool environments are found under $BENCH_ENVS (one venv per tool).
"""
import argparse
import json
import os
import resource
import shlex
import subprocess
import time
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--data', default='benchmark/data/zika-pilot')
parser.add_argument('--out', required=True, help='Directory for run outputs')
parser.add_argument('--tools', nargs='+', default=['dpro', 'primalscheme', 'primalscheme3', 'olivar', 'varvamp'])
parser.add_argument('--seed', type=int, default=1)
parser.add_argument('--dpro', default='bin/dpro')
parser.add_argument('--dpro-label', default='dpro',
                    help='Run-directory name for this Δ-PRO configuration (must start with "dpro")')
parser.add_argument('--dpro-args', default='', help='Extra Δ-PRO flags, e.g. "--pdr-objective pair-binding"')
parser.add_argument('--threads', type=int, default=2)
parser.add_argument('--timeout', type=int, default=6 * 3600)
args = parser.parse_args()

root = Path.cwd()
envs = Path(os.environ.get('BENCH_ENVS', Path.home() / 'bench-envs'))
data = (root / args.data).resolve()
msa = data / 'train.msa.fasta'
AMP_MIN, AMP_MAX, AMP_TARGET = 380, 420, 400


def commands(tool, work):
    if tool == 'dpro':
        return [[str((root / args.dpro).resolve()), '-i', str(msa), '-o', str(work / 'dpro'),
                 '--amplicon-min-length', str(AMP_MIN), '--amplicon-max-length', str(AMP_MAX),
                 '-S', str(args.seed), '-t', str(args.threads), '--dimer-cache', 'off',
                 *shlex.split(args.dpro_args)]]
    if tool == 'primalscheme':
        return [[str(envs / 'ps1/bin/primalscheme'), 'multiplex', str(msa),
                 '-a', str(AMP_MIN), '-a', str(AMP_MAX), '-o', str(work / 'out'), '-n', 'ps1', '--force']]
    if tool == 'primalscheme3':
        return [[str(envs / 'ps3/bin/primalscheme3'), 'scheme-create', '--msa', str(msa),
                 '--output', str(work / 'out'), '--amplicon-size', str(AMP_TARGET), '--n-pools', '2',
                 '--ncores', str(args.threads), '--offline-plots',
                 # PrimalScheme3 refuses a pre-existing --output directory, so a
                 # retry after any failure needs this or a manual rm -rf.
                 '--force']]
    if tool == 'olivar':
        olivar = str(envs / 'olivar/bin/olivar')
        return [[olivar, 'build', '--msa', str(msa), '-o', str(work / 'ref'), '-t', 'zika', '-p', str(args.threads)],
                [olivar, 'tiling', str(work / 'ref' / 'zika.olvr'), '-o', str(work / 'out'),
                 '--min-amp-len', str(AMP_MIN), '--max-amp-len', str(AMP_MAX),
                 '--seed', str(args.seed), '-p', str(args.threads)]]
    if tool == 'varvamp':
        # varVAMP requires options before the positional alignment/output arguments.
        return [[str(envs / 'varvamp/bin/varvamp'), 'tiled',
                 '--opt-length', str(AMP_TARGET), '--max-length', str(AMP_MAX), '-th', str(args.threads),
                 str(msa), str(work / 'out')]]
    raise ValueError(tool)


if not args.dpro_label.startswith('dpro'):
    parser.error('--dpro-label must start with "dpro"')
for tool in args.tools:
    label = args.dpro_label if tool == 'dpro' else tool
    work = (Path(args.out) / label / f'seed{args.seed}').resolve()
    work.mkdir(parents=True, exist_ok=True)
    record = {'tool': label, 'seed': args.seed, 'data': str(data), 'steps': []}
    start = time.time()
    status = 0
    for cmd in commands(tool, work):
        t0 = time.time()
        with open(work / 'stdout.log', 'a') as so, open(work / 'stderr.log', 'a') as se:
            so.write(f'$ {shlex.join(cmd)}\n')
            so.flush()
            try:
                status = subprocess.run(cmd, cwd=root, stdout=so, stderr=se, timeout=args.timeout).returncode
            except subprocess.TimeoutExpired:
                status = 'timeout'
        record['steps'].append({'command': shlex.join(cmd), 'seconds': round(time.time() - t0, 2), 'status': status})
        if status != 0:
            break
    record['seconds'] = round(time.time() - start, 2)
    record['status'] = status
    # Peak RSS over all children run so far (KiB on Linux); per-tool when tools run in separate invocations.
    record['max_rss_mib_children'] = round(resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss / 1024, 1)
    (work / 'run.json').write_text(json.dumps(record, indent=2) + '\n')
    print(f"{label}: status {status}, {record['seconds']} s", flush=True)
