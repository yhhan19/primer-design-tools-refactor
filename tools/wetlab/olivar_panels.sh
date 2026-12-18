#!/usr/bin/env bash
# Olivar panels on the same held-out corpora as the wet-lab design, with settings matched to
# dpro as far as Olivar allows, then the same lab-genome check next to the design and the
# other baselines.
#
#   tools/wetlab/olivar_panels.sh <data-root> <out-dir> [serotype ...]
#
# Needs `olivar` on PATH (Bioconda: conda create -n olivar -c conda-forge -c bioconda olivar).
# <out-dir> is the design_panels.sh output. Matched options come from
# tools/wetlab/olivar_params.py (amplicon length, annealing temperature, salt, primer dG from
# the per-primer concentration DNA_NM, GC window, max primer length), plus --check-var (no
# variation within 5 nt of the 3' end, as dpro's 3' rule); if tiling fails with --check-var it
# is rerun without it and that is recorded. No BLAST database (dpro had no background).
# Extra options: OLIVAR_TILING. Threads: THREADS (default 8).
set -euo pipefail
data=$(realpath "$1"); out=$(realpath "$2"); shift 2
serotypes=${*:-1 2 3 4}
root=$(cd "$(dirname "$0")/../.." && pwd)
threads=${THREADS:-8}
dna=${DNA_NM:-6.67}  # same per-primer concentration as design_panels.sh
command -v olivar >/dev/null || { echo "olivar not on PATH (conda activate olivar)"; exit 1; }
olivar --version > "$out/olivar-version.txt" 2>&1 || true

for s in $serotypes; do
  run="$out/denv$s/denv$s"; dir="$out/denv$s/olivar"
  [[ -f "$run.bed" ]] || { echo "DENV$s: no design at $run.bed; run design_panels.sh first"; continue; }
  mkdir -p "$dir"
  matched=$(python3 "$root/tools/wetlab/olivar_params.py" "$root/examples/denv$s.args" --dna "$dna")
  echo "== DENV$s: olivar build"
  olivar build -m "$out/heldout/denv$s.trim.fasta" -o "$dir" -t "denv$s" -p "$threads" \
    > "$dir/build.log" 2>&1 || { echo "olivar build failed; see $dir/build.log"; continue; }
  ref=$(ls "$dir"/*.olvr | head -1)
  echo "== DENV$s: olivar tiling ($matched --check-var)"
  # shellcheck disable=SC2086
  if olivar tiling "$ref" -o "$dir" -t "denv$s-olivar" $matched --check-var --seed 1 -p "$threads" \
       ${OLIVAR_TILING:-} > "$dir/tiling.log" 2>&1; then
    echo "$matched --check-var --seed 1 ${OLIVAR_TILING:-}" > "$dir/tiling-options.txt"
  else
    echo "   --check-var failed (see $dir/tiling.check-var.log); rerunning without it"
    mv "$dir/tiling.log" "$dir/tiling.check-var.log"
    # shellcheck disable=SC2086
    olivar tiling "$ref" -o "$dir" -t "denv$s-olivar" $matched --seed 1 -p "$threads" \
      ${OLIVAR_TILING:-} > "$dir/tiling.log" 2>&1 || { echo "olivar tiling failed; see $dir/tiling.log"; continue; }
    echo "$matched --seed 1 ${OLIVAR_TILING:-} (without --check-var: it failed)" > "$dir/tiling-options.txt"
  fi
  bed=$(ls "$dir"/*.primer.bed | head -1)
  echo "== DENV$s: lab-genome check (dpro, greedy, olivar, baselines)"
  panels=(--panel "dpro=$run.bed" --artic-panel "olivar=$bed")
  [[ -f "$out/denv$s/greedy/denv$s.bed" ]] && panels+=(--panel "greedy=$out/denv$s/greedy/denv$s.bed")
  python3 "$root/tools/wetlab/baselines.py" --run-prefix "$run" \
    --genomes "$data/data/denv/multiplex-lab/denv$s.fasta" --out "$run.compare" "${panels[@]}"
done
