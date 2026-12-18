#!/usr/bin/env bash
# Baselines for the wet-lab panels made by design_panels.sh, on the same held-out
# corpora and the same lab-genome check.
#
#   tools/wetlab/baselines.sh <data-root> <out-dir> [serotype ...]
#
# <out-dir> is the design_panels.sh output (needs heldout/ and denvN/denvN.*). Per serotype:
# a greedy panel (dpro --baseline greedy: Primer3 top pair per step on the consensus),
# then tools/wetlab/baselines.py compares the design, greedy, the best-binding pair per
# final window and 20 random draws from the final candidate sets.
set -euo pipefail
data=$(realpath "$1"); out=$(realpath "$2"); shift 2
serotypes=${*:-1 2 3 4}
root=$(cd "$(dirname "$0")/../.." && pwd)
bin="$root/bin/dpro"
dna=${DNA_NM:-6.67}  # same per-primer concentration as design_panels.sh

for s in $serotypes; do
  run="$out/denv$s/denv$s"
  [[ -f "$run.bed" ]] || { echo "DENV$s: no design at $run.bed; run design_panels.sh first"; continue; }
  mkdir -p "$out/denv$s/greedy"
  echo "== DENV$s: greedy baseline"
  "$bin" --args "$root/examples/denv$s.args" -i "$out/heldout/denv$s.trim.fasta" \
    -o "$out/denv$s/greedy/denv$s" --baseline greedy --console-mode plain --dna "$dna" \
    > "$out/denv$s/greedy/stdout.txt" 2>&1 || { echo "DENV$s greedy failed; see $out/denv$s/greedy/stdout.txt"; continue; }
  echo "== DENV$s: lab-genome check of the design and baselines"
  python3 "$root/tools/wetlab/baselines.py" --run-prefix "$run" \
    --genomes "$data/data/denv/multiplex-lab/denv$s.fasta" --out "$run.baselines" \
    --panel "dpro=$run.bed" --panel "greedy=$out/denv$s/greedy/denv$s.bed"
done
