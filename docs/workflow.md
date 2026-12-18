# Landscape and panel workflow

[Quick start](../README.md)

## Quick start: landscape → choose a cutoff → improve the panel → view SVG

### 1. Set input and create a fresh output directory

Run these commands from the repository root in Linux, macOS, or WSL:

```bash
targets=/path/to/aligned-targets
out=results/my-panel
mkdir -p "$out"
```

Replace `targets` with one aligned FASTA or a directory containing the alignments
you want to include. Every lowercase `.fa`/`.fasta` in a directory becomes a
separate target. Choose a fresh `out` to preserve previous reports. `-o` below
is a filename **prefix**, not a directory.

These examples omit `-r`, so they skip background screening. If using a background
reference, supply the same `-r` path in both runs and keep other design settings
consistent. Use your own aligned targets and include only the files you intend
to analyze in the input directory.

### 2. Create the landscape

```bash
./bin/dpro -i "$targets" -o "$out/landscape" \
  --dimer-landscape-only --dimer-landscape-points 10
```

This generates candidate primers and optimizes affected-primer count separately
at ten cutoffs per pool. It skips final panel selection and expansion. Defaults
sample evenly from −5000 to −2000 cal/mol; add `--dimer-landscape-adaptive` for
adaptive allocation. In an args file, set `dimer_landscape_points = 10`.

Open **`$out/landscape.landscape.svg`** in a browser. It shows both pools.
The numeric results are `$out/landscape.pool1.landscape.tsv` and
`$out/landscape.pool2.landscape.tsv`.

### 3. Inspect both pools and choose your cutoff

```bash
cutoff=-3000  # Example only: replace with the cutoff chosen according to the landscape.
```

The **min-max energy** is the worst interaction energy in the panel found by
the min-max search, which tries to make that worst interaction as high as
possible. At a cutoff equal to that panel's worst energy, it has zero affected
primers.

Optimizing only the single worst interaction can constrain the other primer
choices. Allowing a small number of affected primers can give the search more
flexibility to improve the rest of the panel and identify regions to revisit
through expansion.

A cutoff slightly above the best-found min-max energy can be a useful starting point for exploring expansion.

The horizontal axis is the energy cutoff; the vertical axis is affected-primer
percentage. An interaction counts as risky when its energy is **below**
the cutoff. Each participating primer counts once, even if it has several risky
partners.

The program does not choose a cutoff automatically. A more negative cutoff can
reduce the reported affected count simply by changing what counts as risky.
Choose according to the assay criteria, rather than selecting the smallest
plotted count. Search results are heuristic.

### 4. Rerun selection and expansion at that cutoff

```bash
./bin/dpro -i "$targets" -o "$out/final" \
  --dimer-dg-cutoff "$cutoff"
```

The defaults select `min-affected-primers` and enable one affected-PDR expansion
pass in the workflow. The program selects an initial panel,
expands affected regions, generates additional candidates and tries selection
again. A trial must pass layout checks and improve the dimer performance to be accepted; otherwise the original panel is retained.

Use the **same input and design settings** as the landscape run. If using args
files, use separate landscape and final presets.
Loading the saved `landscape.args` unchanged would retain landscape-only mode.
For a comparison without expansion, add `--no-pdr-expansion` to a separate run.

Both output prefixes share `$out/.dpro-dimer-cache`, so unchanged interaction
energies are reused. Expansion calculates missing interactions for new candidates.
Upstream candidate-generation stages still run. If the runs use different output
directories, pass the same `--dimer-cache /path/to/shared-cache` to both.
Logs report reused and newly calculated interaction counts.

### 5. Check the outcome and view the SVGs

```bash
cat "$out/final.expansion.tsv"
cat "$out/final.before-expansion.dimer-summary.tsv"
cat "$out/final.dimer-summary.tsv"
```

Read `# status` in the expansion audit. `accepted` means the improved trial became
the final panel; other statuses retain the original panel. Compare before/after
counts at the same cutoff using these summaries. A landscape point may come from
a different search and is not the expansion baseline.

Open **`$out/final.coverage.svg`** in a browser to inspect the panel actually
selected. This SVG is generated automatically; no plotting command is needed.
Orange primer outlines identify below-cutoff interactions.

Generate a compact comparison of the initial and actual final panels:

```bash
python3 scripts/plot_pdr_expansion.py "$out/final" --no-links
```

Open **`$out/final.expansion-comparison.svg`**. The default has just **Before**
and **Final** tracks. Primer arrows use a fixed light grey-violet-ink scale for
worst dimer ΔG with any other selected primer in the same pool: −2000 to −4000
cal/mol, with darker shades for more negative energies, clamped outside that
range. Gray means unavailable. Both panels share the same scale, independently
of the cutoff. Hover for exact energies, pair-binding metrics and retained-round
position/energy history. Rejected trials do not appear as retained improvements.

Gray dashed boxes show initial PDRs; purple spans show added PDR regions in the
final panel. Blue/green amplicons identify pools 1/2. Links, affected-primer stars
and underlines are omitted. `--no-links` remains accepted for compatibility;
`--final-only` is an explicit alias for the default compact view.

To show intermediate primer movement while keeping only the two full panels:

```bash
python3 scripts/plot_pdr_expansion.py "$out/final" --trial-shifts \
  -o "$out/final.primer-shifts.svg"
```

Small position bars between the panels show primer slots that moved or changed
sequence during any trial. Hover for each trial's coordinates and start/end
shifts in bases relative to its last accepted parent. Bars use the same dimer
severity palette; hover identifies accepted or rejected trials. Hollow marks
indicate retained positions when no trial was produced. Connection lines are
omitted.
This option requires the per-trial snapshots and is separate from `--all-rounds`.
The ordinary primer tooltips also show retained coordinates after each round.

To inspect every trial as a full panel instead:

```bash
python3 scripts/plot_pdr_expansion.py "$out/final" --all-rounds --no-links \
  -o "$out/final.all-rounds.svg"
```

The full view reads `.expansion-rounds.tsv` without a fixed plotting limit.
Rejected trials remain visible. Rounds with no trial show the retained primers
and attempted windows, labeled as such. Each attempt is compared with its last
accepted parent panel. The default compact view always uses the actual final
panel, rather than a rejected trial.

From WSL, open the output folder and then open the SVGs in your browser:

```bash
explorer.exe "$(wslpath -w "$out")"
```

| File under `out` | What to inspect |
| --- | --- |
| `landscape.landscape.svg` | Both pools across sampled cutoffs; inspect before choosing a cutoff |
| `final.coverage.svg` | The actual final panel, whether expansion was accepted or not |
| `final.expansion-comparison.svg` | Initial/final comparison with a compact round history |
| `final.expansion.tsv` | Expansion status and candidate-generation audit |
| `final.before-expansion.dimer-summary.tsv`, `final.dimer-summary.tsv` | Initial versus final counts at your chosen cutoff |
| `landscape.args`, `final.args` | Effective settings for reproducibility |
| `landscape.log`, `final.log` | Complete run logs |

See the sections below for landscape, expansion, cache and logging details,
and the [output reference](outputs.md) for report formats.

## Landscape details

`--dimer-landscape-points` defaults to 0 (off); enabled values are 2–100.
Each cutoff gets an independent affected-primer optimization. Landscape budgets
are `--dimer-landscape-restarts` (200) and `--dimer-landscape-iterations` (1000
proposals per restart). The default range is −5000 to −2000 cal/mol.

Uniform sampling is the default. Adaptive mode starts at the lower and upper
endpoints, then the configured selection cutoff if interior. It repeatedly
bisects the interval maximizing `width * (1 + endpoint affected-count change)`.
Discovered panels are reused as search seeds and improve best-known counts at
already sampled cutoffs.

The combined `.landscape.svg` shows both pools. Plotted counts are each cutoff's
own-search result (`raw_affected_primers`); the TSV `affected_primers` column can
include improvements from panels discovered at other cutoffs.

`--dimer-landscape-only` skips main selection and selected-panel reports. It requires
landscape points, full-pipeline input, expansion disabled and no main-panel seed
prefix. Expansion defaults off automatically in this mode; explicitly enabling
it is an error. Landscape-only writes the combined SVG and per-pool tables,
omitting per-pool SVGs and primer witnesses. Normal landscape runs also write
per-pool plots and `.landscape.primers.tsv` witnesses.

## Pipeline structure

The design state is (W, f): the PDR windows W and per-PDR binding floors f on the
joint bound fraction. The candidate set C(W, f) (pairs generated in W that pass the
Primer3, geometry, MSA and off-target restrictions and are at or above f) and the
panel (the dimer selection from C(W, f)) are derived from it.

- **Phase 0:** the initial PDR layout W0 per target.
- **Phase 1, optimization on (W, f):** iteration 0 builds C(W0) (candidate
  generation in every PDR window, off-target screening) and selects the first panel.
  Moves then change (W, f) and reselect from C(W, f). Repair moves widen the PDRs of
  primers past the dimer cutoff (accepted on the dimer terms); once the panel is
  clean, binding moves raise f by progressive filling, widening then freezing the
  PDRs that block it (see [Binding search](#binding-search)).

Every widening runs the same steps: widen the windows, refresh C in the widened
windows (generate, screen, append), select warm-started from the last accepted
panel, then accept or roll back. With expansion off, phase 1 is iteration 0 alone.

## Expansion and warm starts

Expansion defaults on for full midpoint panel runs. It defaults off for fixed
layout, PDR-only and landscape-only; explicit enablement there errors. Disable
it with `--no-pdr-expansion` or `pdr_expansion = 0` in args.

With cutoff objectives, each pass targets primers below the cutoff. With
`--dimer-objectives min-max`, each pass instead finds the worst selected interaction
in each pool and targets both endpoint primer regions, including all exact ties.
It expands those windows, reruns min-max with the previous panel as a warm start,
and repeats from the accepted panel's new bottlenecks. The stochastic search
finds a best-found panel; it does not prove a global optimum.

Each expansion pass grows targeted windows subject to target boundaries
and the alternating-pool layout. Original windows remain contained; unaffected
windows stay fixed. New pairs undergo the configured generation, geometry,
alignment and optional background checks. Original candidates remain available.
Unchanged interaction energies are reused; the initial panel seeds reselection.

The trial is checked for permitted product lengths, window containment,
preservation of covered interior positions and same-pool layout. Selected
coverage may shift inward at each target end by up to the configured
`--pdr-expansion-bases` per round (20 bp by default). It is accepted only when
valid and improved under the configured objective without worsening either pool.
Otherwise the initial panel remains final. `.expanded.*` outputs describe the
trial even when rejected; `.coverage.svg` describes the actual final panel.
No-op expansion can produce no trial reports.

### Testing multiple expansion rounds

The default remains one pass. To try up to five cumulative passes:

```bash
./bin/dpro -i "$targets" -o "$out/up-to-five" \
  --dimer-dg-cutoff "$cutoff" --pdr-expansion-rounds 5
```

The args-file key is `pdr_expansion_rounds = 5`. (The retired `--dimer-rounds`
never controlled PDR expansion; it is now ignored.)

### Binding search

Dimer rounds widen PDRs to bring primers under the dimer cutoff and are accepted on
the dimer terms alone (forbidden 3' matches, then affected primers), so template
binding may be relaxed to reach an acceptable dimer panel. The binding search runs
only once that panel is clean, and uses the headroom under the cutoff to raise
binding. It is on by default (3 widenings) whenever expansion runs with
`min-affected-primers`; `--pdr-expansion-binding-rounds 0` turns it off:

The search is progressive filling of per-PDR floors on the absolute joint bound
fraction (each PDR keeps only pairs at or above its floor):

1. All active PDRs share a common floor. Starting from the weakest selected pair,
   bisect (resolution `--pdr-expansion-binding-resolution`, in bound fraction) for
   the highest common floor at which a clean panel exists: no forbidden pair, no
   affected primer, layout unchanged. Each PDR's floor is capped at its best pair;
   a PDR whose best pair is reached is frozen there.
2. Probe one step above that floor. The active PDRs with conflicts in that probe
   are blocking: widen their PDRs once (one of `--pdr-expansion-binding-rounds`)
   and search again. If the widening does not raise the floor, it is undone and
   those PDRs are frozen at the current floor; the others keep rising. If only
   frozen PDRs conflict in that probe (a short feasibility search can move one onto
   a worse pair), the conflicts of the lowest failed bisection probe are used, then
   a full-budget recheck; only if that also finds no active blocker are all
   remaining PDRs frozen.
3. Stop when every PDR is frozen.

The weakest PDRs are lifted first (leximin-style): one hard PDR no longer caps the
others. Probes are feasibility searches (they stop at the first clean panel and use
a quarter of `--dimer-restarts`, at least 20) and are warm-started from the last
clean panel; the final panel comes from one full selection under the final floors.
With a heuristic selection the result is the best found, not a proven optimum.

```bash
./bin/dpro -i "$targets" -o "$out/binding" --pdr-expansion-binding-rounds 3 \
  --pdr-expansion-binding-resolution 0.02
```

The args-file keys are `pdr_expansion_binding_rounds` and
`pdr_expansion_binding_resolution`. `<prefix>.binding-search.tsv` records every
probe (search number, floor, clean, forbidden, affected, min/mean pair binding,
candidate pairs, active PDRs, probe kind `search`/`blocking`/`recheck`/`final`) and ends with
`floor_start`, `floor_final`, `resolution`, `widenings`, `freeze_events` and the
stop reason. `<prefix>.binding-floors.tsv` lists each PDR's best pair, final floor,
selected pair binding and why it stopped (`at window best`, `blocked; ...`).
`.expansion-rounds.tsv` records each widening with `step` `binding` and ends with
`binding` (pair binding min/mean before -> after). The console shows one line per
probe and per search, and one per widening; the inner runs are written to
`<prefix>.expansion-details.log`.

Each accepted pass carries forward its expanded window lengths, candidates and
selected panel. Only currently affected or min-max bottleneck windows are
expanded again, within the same layout bounds; unchanged interaction energies
are reused.

The run stops at the requested limit or when a pass produces no accepted
improvement. Cutoff objectives also stop when no affected primers remain;
min-max continues independently of that count. A rejected pass does not replace the
last accepted panel or enlarge the windows used by that panel. Thus requesting
five rounds can finish after one round.

`.expansion-rounds.tsv` records each attempted pass, its status, before/after
affected counts per pool, worst interaction energies in cal/mol before/after,
the expansion objective and added-pair count, followed by the stop reason.
For min-max, `.expansion.tsv` also identifies each targeted primer side.

To explore min-max improvement without choosing a cutoff:

```bash
./bin/dpro -i "$targets" -o "$out/minmax" \
  --dimer-objectives min-max --pdr-expansion-rounds 5
```

With a limit above 1, each attempt has a `.round<N>.*` prefix, including its
baseline, trial and retained panel. Top-level `.before-expansion.*` remains the
initial panel; top-level final outputs retain the last accepted panel. The
top-level `.expanded.*` comparison describes that accepted trial, or the first
trial if no round was accepted. Later rejected trials remain under their round
prefixes. The plotter shows a compact initial/final comparison by default;
`--all-rounds` adds full tracks for every attempt. Keep the cutoff, main search budget and seed fixed when comparing
one-round and multi-round runs.

`--dimer-start-prefix` is an advanced warm start from
`<prefix>.poolN.<method>.primers.tsv`. Candidate indices, sequences, positions,
lengths and allowed combinations must match. This is not an interrupted-run
checkpoint and does not cache upstream stages. Changing the candidate set can
invalidate seeds. Persistent energy caching is separate and can still reuse
unchanged sequence interactions.

## Reusing interaction energies

`--dimer-cache auto` stores persistent energies in
`<output-directory>/.dpro-dimer-cache`. Different prefixes in the same directory
share it. Use an explicit directory across different output locations, or `off`
to disable reuse. The args key is `dimer_cache`.

Keys use ordered physical 5′→3′ primer sequences and temperature bounds. Cache
compatibility checks concentrations, actual loaded thermodynamic parameter
contents, and the compiled scoring implementation. Changing only a cutoff,
objective, seed, graph index or PDR boundary does not invalidate unchanged
sequence interactions. Nodes and allowed pair choices are rebuilt from current
candidates; cached energies are inserted into the rebuilt graph.

Each graph logs `Dimer cache: reused X, computed Y of Z interactions`. Complete
immutable batches are published atomically. Interrupted partial batches are
ignored; damaged published batches cause an error. Concurrent processes publish
separate batches safely, but can independently calculate interactions absent
from their initial snapshots. Cache files can be removed to force recalculation.

Existing graph exports and panel seed files are not imported. The first
cache-enabled run calculates missing energies. Makefile builds fingerprint the
scoring wrapper and linked libthal object; custom builds use the wrapper build
timestamp as implementation identity.

## Logs and console

Every normal run archives stdout/stderr to `<output-prefix>.log`, including
startup settings, progress, warnings and errors. Argument errors before a log
can be opened fall back to `dpro-error.log` in the working directory.

`--console-mode auto` uses a live view on a terminal and plain, append-only output
when redirected. Completed stages collapse to summaries; the complete history
remains in the plain-text log. `live` forces the terminal view; `plain` disables
it. Both modes produce the same design results. Use `--log-file /path/to/run.txt`
for a custom archive. Reusing a prefix or log path can overwrite previous files.

Full runs can be expensive: main selection defaults to 400 restarts per
objective/pool, with `--dimer-iterations` (5000) proposals per restart. Landscape searches have
separate budgets. Graph exports and persistent caches can also be large.
