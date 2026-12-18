#!/usr/bin/env bash
# Capture a fixed set of dpro runs for refactor regression checks.
#
#   tools/refactor/golden.sh <dpro-binary> <out-dir> <data-root> [jobs]
#
# <data-root> is a checkout that holds the (git-ignored) inputs:
#   <data-root>/scripts/aligned_sequences/      BTV segments
#   <data-root>/data/denv/corpus/denv{1,2}.trim.fasta
# The off-target cases screen DENV1 against DENV2 (-r) so screening has hits.
# Non-binding cases pin --pdr-expansion-binding-rounds 0 (default 3 since the
# binding search became part of the pipeline) so they stay comparable to main.
# Budgets are reduced for speed; determinism under a fixed seed is what is checked.
# Compare two captures with tools/refactor/compare.py.
set -euo pipefail
bin=$(realpath "$1"); out=$(realpath -m "$2"); data=$(realpath "$3"); jobs=${4:-2}
root=$(cd "$(dirname "$0")/../.." && pwd)
btv="$data/scripts/aligned_sequences"
denv1="$data/data/denv/corpus/denv1.trim.fasta"
denv2="$data/data/denv/corpus/denv2.trim.fasta"
budget=(--dimer-restarts 40 --dimer-iterations 1000 --console-mode plain --seed 42)
mkdir -p "$out"

cases=(
  "denv1-r0|$root/examples/denv1.args|$denv1|--no-pdr-expansion --pdr-expansion-binding-rounds 0"
  "denv1-r1|$root/examples/denv1.args|$denv1|--pdr-expansion-rounds 1 --pdr-expansion-binding-rounds 0"
  "denv1-r5|$root/examples/denv1.args|$denv1|--pdr-expansion-rounds 5 --pdr-expansion-binding-rounds 0"
  "denv1-bind|$root/examples/denv1.args|$denv1|--pdr-expansion-rounds 5 --pdr-expansion-binding-rounds 3"
  "denv1-landscape|$root/examples/denv1.args|$denv1|--experimental --no-pdr-expansion --dimer-landscape-only --dimer-landscape-points 4 --pdr-expansion-binding-rounds 0"
  "denv2-r1|$root/examples/denv2.args|$denv2|--pdr-expansion-rounds 1 --pdr-expansion-binding-rounds 0"
  "denv1-offt-r1|$root/examples/denv1.args|$denv1|--pdr-expansion-rounds 1 -r $denv2 --pdr-expansion-binding-rounds 0"
  "denv1-offt-single|$root/examples/denv1.args|$denv1|--experimental --off-target-mode single --pdr-expansion-rounds 1 -r $denv2 --pdr-expansion-binding-rounds 0"
  "btv-greedy|$root/examples/btv-expand.args|$btv|--no-pdr-expansion --baseline greedy --pdr-expansion-binding-rounds 0"
)

run_case() {
  IFS='|' read -r name args input extra <<<"$1"
  mkdir -p "$out/$name"
  # shellcheck disable=SC2086
  if "$bin" --args "$args" -i "$input" -o "$out/$name/run" "${budget[@]}" $extra \
       >"$out/$name/stdout.txt" 2>&1; then
    echo "ok    $name"
  else
    echo "FAIL  $name (see $out/$name/stdout.txt)"
  fi
}
export -f run_case; export bin out
export budget_str="${budget[*]}"
for c in "${cases[@]}"; do printf '%s\0' "$c"; done |
  xargs -0 -P "$jobs" -I{} bash -c 'budget=($budget_str); run_case "$@"' _ {}
