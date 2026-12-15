#!/usr/bin/env bash
# Run every tiled-amplicon design method on one dataset and score them together.
#
#   BENCH_ENVS=$HOME/bench-envs bash benchmark/run_dataset.sh <name> <input.fasta>
#
# <input.fasta> may be aligned or unaligned; it is aligned with MAFFT if it has
# no gap characters. Everything is derived under benchmark/{data,runs,results}/<name>.
#
# Options via environment:
#   THREADS=8          cores per tool
#   TRIM=0.5           drop alignment columns below this occupancy (0 disables)
#   TOOL_TIMEOUT=3600  per-tool wall limit, seconds (Olivar can hang; see below)
#   TOOLS="..."        override the tool list
#   SPLIT=0            1 = make a train/test split with prepare_pilot.py
#
# Prerequisites: bin/dpro built, mafft on PATH, benchmark/setup_envs.sh already
# run (it creates ~/bench-envs; the venvs are NOT part of the repo).
set -uo pipefail

NAME=${1:?usage: run_dataset.sh <name> <input.fasta>}
INPUT=${2:?usage: run_dataset.sh <name> <input.fasta>}
E=${BENCH_ENVS:-$HOME/bench-envs}
THREADS=${THREADS:-8}
TRIM=${TRIM:-0.5}
TOOL_TIMEOUT=${TOOL_TIMEOUT:-3600}
SPLIT=${SPLIT:-0}
TOOLS=${TOOLS:-"varvamp primalscheme3 primalscheme olivar"}
DPRO_CFGS=${DPRO_CFGS:-"site-variation:dpro-site pair-binding:dpro-pb"}

DATA=benchmark/data/$NAME
RUNS=benchmark/runs/$NAME
RES=benchmark/results/$NAME
mkdir -p "$DATA" "$RUNS" "$RES"

[ -x bin/dpro ] || { echo "bin/dpro missing - run make -j2"; exit 1; }
[ -d "$E/score" ] || { echo "no envs at $E - run benchmark/setup_envs.sh"; exit 1; }

# --- 1. Align, if the input is not already an alignment ----------------------
ALN=$DATA/aligned.fasta
if [ ! -s "$ALN" ]; then
  if grep -qm1 -- '-' <(grep -v '^>' "$INPUT" | head -200); then
    cp "$INPUT" "$ALN"
    echo "[1/6] input already aligned"
  else
    echo "[1/6] mafft --auto ($(grep -c '>' "$INPUT") records)"
    mafft --auto --thread -1 "$INPUT" > "$ALN"
  fi
fi

# --- 2. Trim low-occupancy columns ------------------------------------------
# A corpus accumulates columns present in one or two members. The consensus
# template still spans them, so the PDR layout tiles into regions where no
# genome has data and every candidate scores zero joint bound fraction.
TRIMMED=$DATA/trimmed.fasta
if [ "$TRIM" != "0" ] && [ ! -s "$TRIMMED" ]; then
  echo "[2/6] trimming columns below $TRIM occupancy"
  python3 "Claude outputs/trim_alignment.py" "$ALN" -o "$TRIMMED" --min-occupancy "$TRIM"
else
  [ -s "$TRIMMED" ] || cp "$ALN" "$TRIMMED"
fi

# --- 3. ASCII headers + reference.fasta --------------------------------------
# PrimalScheme3 rejects non-ASCII FASTA names ("Reunion" in a country field is
# enough to abort the run). score.py requires the reference to be record 1.
echo "[3/6] normalising headers, writing reference.fasta"
python3 - "$TRIMMED" "$DATA" <<'PY'
import re, sys, unicodedata
src, data = sys.argv[1], sys.argv[2]
def ascii_hdr(h):
    h = unicodedata.normalize("NFKD", h).encode("ascii", "ignore").decode()
    return re.sub(r"[^A-Za-z0-9._|-]+", "_", h).strip("_") or "seq"
labels, seqs, cur = [], [], []
for line in open(src, encoding="utf-8", errors="replace"):
    line = line.rstrip("\n")
    if line.startswith(">"):
        if cur: seqs.append("".join(cur)); cur = []
        labels.append(ascii_hdr(line[1:].strip()))
    elif line.strip():
        cur.append(line.strip())
if cur: seqs.append("".join(cur))
for name in ("train.msa.fasta", "test.msa.fasta"):
    with open(f"{data}/{name}", "w") as fh:
        for l, s in zip(labels, seqs):
            fh.write(f">{l}\n")
            for i in range(0, len(s), 70): fh.write(s[i:i+70] + "\n")
ref = seqs[0].replace("-", "").upper()
with open(f"{data}/reference.fasta", "w") as fh:
    fh.write(f">{labels[0]}\n")
    for i in range(0, len(ref), 70): fh.write(ref[i:i+70] + "\n")
print(f"  {len(labels)} records, {len(seqs[0])} columns; reference {labels[0]} ({len(ref)} nt)")
PY

# Optional held-out split. NOTE: prepare_pilot.py splits at random, which leaks
# across near-identical outbreak genomes. Prefer a genotype-blocked split when
# the manifest has clade labels.
if [ "$SPLIT" = "1" ]; then
  python3 benchmark/prepare_pilot.py --msa "$DATA/trimmed.fasta" --out "$DATA" \
      --train "${TRAIN:-40}" --test "${TEST:-20}" --max-dist 1.0
fi

# --- 4. Design runs ----------------------------------------------------------
echo "[4/6] design runs (timeout ${TOOL_TIMEOUT}s each)"
for T in $TOOLS; do
  # Olivar has hung on high-SNP-density input (27 s for iteration 1 of 12771);
  # the timeout keeps one tool from stalling the whole dataset.
  BENCH_ENVS=$E timeout "$TOOL_TIMEOUT" python3 benchmark/run_pilot.py --data "$DATA" \
      --out "$RUNS" --tools "$T" --threads "$THREADS" \
      || echo "  !! $T failed or timed out"
done
for CFG in $DPRO_CFGS; do
  OBJ=${CFG%%:*}; LABEL=${CFG##*:}
  BENCH_ENVS=$E timeout "$TOOL_TIMEOUT" python3 benchmark/run_pilot.py --data "$DATA" \
      --out "$RUNS" --tools dpro --dpro-label "$LABEL" \
      --dpro-args "--pdr-objective $OBJ" --threads "$THREADS" \
      || echo "  !! $LABEL failed or timed out"
done

# --- 5. Keep only tools that produced a panel --------------------------------
OK=""
for T in dpro-site dpro-pb primalscheme primalscheme3 olivar varvamp; do
  D=$RUNS/$T/seed1
  [ -d "$D" ] || continue
  # Test each pattern separately: `ls a b c` fails if ANY pattern misses, so a
  # combined test excludes tools that produced output in only one format.
  FOUND=0
  [ -s "$D/dpro.bed" ] && FOUND=1
  for PAT in "$D/out"/*.bed "$D/out"/*.tsv "$D/out"/*.csv; do
    [ -e "$PAT" ] && FOUND=1
  done
  if [ "$FOUND" = "1" ]; then
    OK="$OK $T"
  else
    echo "  (no panel from $T - excluded from scoring)"
  fi
done
[ -n "$OK" ] || { echo "no tool produced a panel"; exit 1; }
echo "[5/6] scoring:$OK"

# --- 6. Common table, scores, summary, independent cross-check ---------------
python3 benchmark/normalize.py --runs "$RUNS" --reference "$DATA/reference.fasta" \
    --tools $OK --out "$RES/panels.tsv" || exit 1
"$E/score/bin/python" benchmark/score.py --panels "$RES/panels.tsv" \
    --train "$DATA/train.msa.fasta" --test "$DATA/test.msa.fasta" \
    --runs "$RUNS" --out "$RES/scores.json" || exit 1
python3 benchmark/summarize.py "$RES/scores.json" --tools $OK > "$RES/summary.md"

# Second opinion with an independent implementation of the binding rules.
python3 "Claude outputs/eval_panel.py" "$RES/panels.tsv" "$DATA/test.msa.fasta" \
    > "$RES/eval_panel.txt" 2>&1 || true
# Tool-free: what the alignment itself allows, regardless of design method.
python3 "Claude outputs/qc_alignment.py" "$DATA/train.msa.fasta" --conservation 0.99 \
    > "$RES/alignment_qc.txt" 2>&1 || true

echo "[6/6] done"
echo "  $RES/summary.md        cross-method table (score.py)"
echo "  $RES/eval_panel.txt    independent re-scoring"
echo "  $RES/alignment_qc.txt  conserved sites available at all"
