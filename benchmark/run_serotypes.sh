#!/usr/bin/env bash
# Design one panel per DENV serotype and compare the methods across all four.
#
#   BENCH_ENVS=$HOME/bench-envs bash benchmark/run_serotypes.sh
#   BENCH_ENVS=$HOME/bench-envs bash benchmark/run_serotypes.sh denv4 denv3
#
# Input is the per-serotype Nextstrain corpus alignment (RefSeq as record 1).
# run_dataset.sh trims low-occupancy columns before design: untrimmed, DENV-1
# carries ~570 columns that exist in one or two genomes, and the PDR layout
# tiles into them and fails with zero joint bound fraction.
#
# Runs smallest corpus first so a runtime estimate arrives early:
#   denv4 121 seqs, denv3 175, denv1 304, denv2 382.
set -uo pipefail

SEROTYPES=${*:-"denv4 denv3 denv1 denv2"}
E=${BENCH_ENVS:-$HOME/bench-envs}

for S in $SEROTYPES; do
  ALN=data/denv/corpus/$S.aln.fasta
  [ -s "$ALN" ] || { echo "!! missing $ALN - run mafft first"; continue; }
  echo "################ $S  ($(grep -c '>' "$ALN") records)"
  BENCH_ENVS=$E bash benchmark/run_dataset.sh "$S" "$ALN"
done

# --- Combined view across serotypes -----------------------------------------
python3 - $SEROTYPES <<'PY'
import json, os, sys

sero = sys.argv[1:]
METRICS = [
    ("Amplicons",            lambda e: e["amplicons"]),
    ("Insert coverage %",    lambda e: e["tiling"]["insert_coverage_percent"]),
    ("Max oligos/site",      lambda e: e["max_oligos_per_site"]),
    ("Joint cov k=0",        lambda e: e["train_k0"]["joint_amplicon_coverage"]),
    ("Joint cov k=1",        lambda e: e["train_k1"]["joint_amplicon_coverage"]),
    ("Joint cov k=2",        lambda e: e["train_k2"]["joint_amplicon_coverage"]),
    ("Worst amplicon k=0",   lambda e: e["train_k0"]["worst_amplicon_coverage"]),
    ("Genomes fully bound",  lambda e: e["train_k0"]["sequences_all_amplicons_bound"]),
    ("Sites < -3000",        lambda e: e["dimers"]["sites_below"]["-3000"]
                                        if "sites_below" in e["dimers"] else ""),
    ("Worst dimer dG",       lambda e: e["dimers"]["worst_dg_cal_per_mol"]),
]

loaded = {}
for s in sero:
    p = f"benchmark/results/{s}/scores.json"
    if os.path.exists(p):
        loaded[s] = json.load(open(p))["tools"]
if not loaded:
    sys.exit("no scores.json found yet")

tools = sorted({t for d in loaded.values() for t in d})
out = ["# DENV per-serotype comparison", ""]
for label, fn in METRICS:
    out += [f"## {label}", "",
            "| serotype | " + " | ".join(tools) + " |",
            "|---|" + "---:|" * len(tools)]
    for s in sero:
        if s not in loaded:
            continue
        cells = []
        for t in tools:
            try:
                cells.append(str(fn(loaded[s][t])))
            except (KeyError, TypeError):
                cells.append("-")      # tool produced no panel for this serotype
        out.append(f"| {s} | " + " | ".join(cells) + " |")
    out.append("")

os.makedirs("benchmark/results/denv-compare", exist_ok=True)
path = "benchmark/results/denv-compare/by_serotype.md"
open(path, "w").write("\n".join(out))
print("\n".join(out[:14]))
print(f"\n-> {path}")
PY
