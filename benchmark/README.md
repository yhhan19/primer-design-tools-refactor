# Primer-panel benchmark

Run Δ-PRO and other tiled-amplicon design tools on one frozen dataset with
matched settings, then score every panel with the same rules.

## Pipeline

```bash
# 1. Tool environments (pinned versions; writes $BENCH_ENVS/versions.tsv)
BENCH_ENVS=$HOME/bench-envs bash benchmark/setup_envs.sh

# 2. Dataset (Zika pilot: 40 design + 20 held-out Asian-lineage genomes)
python3 benchmark/prepare_pilot.py

# 3. Design runs (one tool at a time keeps timings comparable; build bin/dpro first)
for t in primalscheme primalscheme3 varvamp olivar dpro; do
  BENCH_ENVS=$HOME/bench-envs python3 benchmark/run_pilot.py --out runs/zika-pilot --tools $t --threads 2
done

# 4. Common primer table, scores and summary
python3 benchmark/normalize.py --runs runs/zika-pilot \
  --reference benchmark/data/zika-pilot/reference.fasta --out results/zika-pilot/panels.tsv
$HOME/bench-envs/score/bin/python benchmark/score.py --panels results/zika-pilot/panels.tsv \
  --train benchmark/data/zika-pilot/train.msa.fasta --test benchmark/data/zika-pilot/test.msa.fasta \
  --runs runs/zika-pilot --out results/zika-pilot/scores.json
python3 benchmark/summarize.py results/zika-pilot/scores.json > results/zika-pilot/summary.md
```

Run `score.py` with the `score` environment's Python, not from a directory where the
repository's `primer3/` folder would shadow the `primer3-py` package.

## Matched settings

| Tool | Version | Amplicon setting | Effective range |
|---|---|---|---|
| Δ-PRO | repo working tree | `--amplicon-min-length 380 --amplicon-max-length 420` | 380–420 |
| PrimalScheme | 1.4.1 | `-a 380 -a 420` | 380–420 |
| Olivar | 1.3.3 (git b632a2f) | `--min-amp-len 380 --max-amp-len 420` | 380–420 |
| varVAMP | 1.3.2 | `--opt-length 400 --max-length 420` | ≤ 420 (no minimum option) |
| PrimalScheme3 | 3.4.0 | `--amplicon-size 400` | 360–440 (fixed ±10%) |

Two pools everywhere; all other options at tool defaults (degeneracy included). No
background/off-target database is used yet. Stochastic tools use seed 1.

## Scoring rules (`score.py`)

* Primers are placed on the reference by sequence (`normalize.py`), not by each tool's
  coordinates. Degenerate (varVAMP) and variant (PrimalScheme3) primers are expanded to
  explicit oligos; a site binds if any of its oligos binds.
* Binding: ≤ k mismatches and none in the 3'-terminal 5 nt, column by column in the
  alignment. Indels in the site count as mismatches; missing data (alignment ends, N)
  makes a sequence non-evaluable for that amplicon rather than a failure.
* Dimers: primer3 `ntthal` heterodimer ΔG for every oligo pair in a pool, worst of 58 and
  62 °C, Δ-PRO's default salt/dNTP/DNA concentrations; pairs within one site excluded.

## Caveats

* Pilot only: one dataset, one seed, random (not phylogenetic) train/test split.
* The dimer scorer uses the same thermodynamic engine (primer3 thal) and cutoff family
  that Δ-PRO optimizes; add an independent dimer model before drawing conclusions.
* varVAMP is normally run with ~1000 bp amplicons; at ≤ 420 bp it left the last
  ~3 kb uncovered.
