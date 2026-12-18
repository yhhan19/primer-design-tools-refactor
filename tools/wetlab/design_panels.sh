#!/usr/bin/env bash
# Design the wet-lab panels on held-out corpora and check them against the lab genomes.
#
#   tools/wetlab/design_panels.sh <data-root> <out-dir> [serotype ...]
#
# <data-root> holds data/denv/corpus (aligned design corpus) and data/denv/multiplex-lab
# (wet-lab genomes, one FASTA per serotype). Defaults: serotypes 1 2 3 4. Per serotype:
# held-out design (lab genomes removed), full budget, binding search on (default),
# up to 5 repair rounds; then the lab-genome check and the order sheet.
# Provenance (code state, binary hash, source snapshot) goes to <out-dir>.
# DNA_NM: per-primer concentration (nM) for Tm, template binding and the dimer cutoff;
# default 200 nM total over ~30 primers per pool = 6.67 nM.
set -euo pipefail
data=$(realpath "$1"); out=$(realpath -m "$2"); shift 2
serotypes=${*:-1 2 3 4}
root=$(cd "$(dirname "$0")/../.." && pwd)
bin="$root/bin/dpro"
dna=${DNA_NM:-6.67}
mkdir -p "$out"

python3 "$root/tools/wetlab/make_heldout.py" --corpus "$data/data/denv/corpus" \
  --lab "$data/data/denv/multiplex-lab" --out "$out/heldout" --serotypes $serotypes

{
  echo "date: $(date -Iseconds)"
  echo "git: $(git -C "$root" rev-parse HEAD 2>/dev/null || echo none)"
  echo "uncommitted changes:"; git -C "$root" status --short 2>/dev/null | grep -v '^??' || true
  echo "binary: $(sha256sum "$bin")"
  echo "per-primer concentration (--dna): $dna nM"
} > "$out/provenance.txt"
tar -czf "$out/source-snapshot.tar.gz" -C "$root" src Makefile examples tools/wetlab

for s in $serotypes; do
  mkdir -p "$out/denv$s"
  echo "== DENV$s: design"
  "$bin" --args "$root/examples/denv$s.args" -i "$out/heldout/denv$s.trim.fasta" \
    -o "$out/denv$s/denv$s" --pdr-expansion-rounds 5 --console-mode plain --dna "$dna" \
    > "$out/denv$s/stdout.txt" 2>&1 || { echo "DENV$s design failed; see $out/denv$s/stdout.txt"; continue; }
  echo "== DENV$s: lab-genome check"
  python3 "$root/tools/wetlab/validate_panel.py" --bed "$out/denv$s/denv$s.bed" \
    --genomes "$data/data/denv/multiplex-lab/denv$s.fasta" --out "$out/denv$s/denv$s.lab"
  python3 "$root/tools/wetlab/order_sheet.py" --bed "$out/denv$s/denv$s.bed" \
    --name "DENV$s" --out "$out/denv$s/DENV$s.order.tsv"
done
echo "Done: $out (provenance.txt, source-snapshot.tar.gz, denvN/{denvN.bed,denvN.lab.summary.tsv,DENVN.order.tsv})"
