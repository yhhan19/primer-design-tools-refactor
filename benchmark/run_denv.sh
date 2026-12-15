#!/usr/bin/env bash
# Per-serotype DENV benchmark: align the Nextstrain corpora, then run every
# design tool on each serotype and score them with one scorer.
#
#   BENCH_ENVS=$HOME/bench-envs bash benchmark/run_denv.sh            # all four
#   BENCH_ENVS=$HOME/bench-envs bash benchmark/run_denv.sh denv4      # one
#
# Needs: mafft on PATH, bin/dpro built, benchmark/setup_envs.sh already run.
# Start with denv4 (121 seqs) to calibrate runtime before launching denv2 (382).
set -euo pipefail

E=${BENCH_ENVS:-$HOME/bench-envs}
CORPUS=data/denv/corpus
THREADS=${THREADS:-8}
TRAIN=${TRAIN:-40}          # genomes used for design
TEST=${TEST:-20}            # held out for scoring
SEROTYPES=${*:-"denv1 denv2 denv3 denv4"}

for S in $SEROTYPES; do
  echo "=== $S"

  # 1. Align. --auto, not --localpair: L-INS-i will not finish at n=300+.
  if [ ! -s "$CORPUS/$S.aln.fasta" ]; then
    mafft --auto --thread -1 "$CORPUS/$S.withref.fasta" > "$CORPUS/$S.aln.fasta"
  fi

  # 2. Variation score, for the record and for siting sanity checks.
  python3 "Claude outputs/qc_alignment.py" "$CORPUS/$S.aln.fasta" \
      --conservation 0.99 --tsv "$CORPUS/qc" | tee "$CORPUS/$S.qc.txt"
  python3 "Claude outputs/plot_variation.py" "$CORPUS/$S.aln.fasta" \
      -o data/denv/plots --conservation 0.99

  # 3. Train/test split. NOTE: this split is random within the corpus. Near
  #    neighbours can land on both sides, which inflates held-out coverage.
  #    See the genotype-blocked alternative in the reply that shipped this file.
  python3 benchmark/prepare_pilot.py --msa "$CORPUS/$S.aln.fasta" \
      --out "benchmark/data/$S" --train "$TRAIN" --test "$TEST" --max-dist 1.0

  # 4. Design runs, one tool at a time so the timings stay comparable.
  for T in varvamp primalscheme3 primalscheme; do
    BENCH_ENVS=$E python3 benchmark/run_pilot.py --data "benchmark/data/$S" \
        --out "benchmark/runs/$S" --tools $T --threads "$THREADS"
  done
  for CFG in "site-variation dpro-site" "pair-binding dpro-pb"; do
    set -- $CFG
    BENCH_ENVS=$E python3 benchmark/run_pilot.py --data "benchmark/data/$S" \
        --out "benchmark/runs/$S" --tools dpro --dpro-label "$2" \
        --dpro-args "--pdr-objective $1" --threads "$THREADS"
  done

  # 5. Common primer table, scores, summary. Drop any tool whose run failed.
  TOOLS=""
  for T in dpro-site dpro-pb primalscheme primalscheme3 varvamp olivar; do
    [ -d "benchmark/runs/$S/$T/seed1" ] && TOOLS="$TOOLS $T"
  done
  mkdir -p "benchmark/results/$S"
  python3 benchmark/normalize.py --runs "benchmark/runs/$S" \
      --reference "benchmark/data/$S/reference.fasta" --tools $TOOLS \
      --out "benchmark/results/$S/panels.tsv"
  "$E/score/bin/python" benchmark/score.py \
      --panels "benchmark/results/$S/panels.tsv" \
      --train "benchmark/data/$S/train.msa.fasta" \
      --test "benchmark/data/$S/test.msa.fasta" \
      --runs "benchmark/runs/$S" --out "benchmark/results/$S/scores.json"
  python3 benchmark/summarize.py "benchmark/results/$S/scores.json" --tools $TOOLS \
      > "benchmark/results/$S/summary.md"

  # 6. Second opinion: same panels, independent evaluator, against the lab panel.
  python3 "Claude outputs/eval_panel.py" "benchmark/results/$S/panels.tsv" \
      "benchmark/data/$S/test.msa.fasta" > "benchmark/results/$S/eval_heldout.txt" || true

  echo "--- $S done: benchmark/results/$S/summary.md"
done
