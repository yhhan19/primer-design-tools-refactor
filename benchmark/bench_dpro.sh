#!/usr/bin/env bash
# Run one Δ-PRO configuration on a benchmark dataset, then score it next to other
# Δ-PRO runs. Usage (from the repo root, after `make`):
#
#   bash benchmark/bench_dpro.sh <label> "<extra dpro flags>" [compare-label ...]
#
#   bash benchmark/bench_dpro.sh dpro-pb60 \
#     "--pdr-objective pair-binding --pdr-top-pairs 10 --binding-temp 60" dpro-pair-binding
#
# Labels must start with "dpro". Environment overrides: DATA, RUNS, RESULTS, SEED,
# THREADS, SCORE_PY (a Python with primer3-py and numpy).
set -euo pipefail

if [[ $# -lt 2 ]]; then
    sed -n '2,11p' "$0"
    exit 2
fi
label=$1
flags=$2
shift 2
compare=("$@")

DATA=${DATA:-benchmark/data/zika-pilot}
RUNS=${RUNS:-benchmark/runs/zika-pilot}
RESULTS=${RESULTS:-benchmark/results/zika-pilot}
SEED=${SEED:-1}
THREADS=${THREADS:-4}
SCORE_PY=${SCORE_PY:-$HOME/bench-envs/score/bin/python}

[[ -x bin/dpro ]] || { echo "bin/dpro not found; run make first" >&2; exit 1; }
[[ -x $SCORE_PY ]] || { echo "Scoring Python $SCORE_PY not found; set SCORE_PY" >&2; exit 1; }
mkdir -p "$RESULTS"

python3 benchmark/run_pilot.py --data "$DATA" --out "$RUNS" --tools dpro --seed "$SEED" \
    --threads "$THREADS" --dpro-label "$label" --dpro-args "$flags"

tools=("${compare[@]}" "$label")
tag=$(IFS=-; echo "${tools[*]}")
python3 benchmark/normalize.py --runs "$RUNS" --reference "$DATA/reference.fasta" --seed "$SEED" \
    --tools "${tools[@]}" --out "$RESULTS/panels-$tag.tsv"
"$SCORE_PY" benchmark/score.py --panels "$RESULTS/panels-$tag.tsv" --seed "$SEED" \
    --train "$DATA/train.msa.fasta" --test "$DATA/test.msa.fasta" \
    --runs "$RUNS" --out "$RESULTS/scores-$tag.json"
python3 benchmark/summarize.py "$RESULTS/scores-$tag.json" --tools "${tools[@]}" \
    | tee "$RESULTS/summary-$tag.md"
