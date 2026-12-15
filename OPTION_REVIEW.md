# CLI option review: implemented decisions

The option-by-option decisions are recorded in [OPTION_DECISIONS.md](OPTION_DECISIONS.md).
This summary replaces the earlier proposal and historical landscape descriptions.
Use `--help` for common controls and `--help-all` for the complete inventory.

## Changed defaults and behavior

| Area | Implemented behavior |
| --- | --- |
| Dimer objective | `min-affected-primers`, with no secondary tie-breakers |
| Multi-objective output | First listed objective when `--dimer-final-objective` is omitted |
| Expansion | On for full midpoint panel runs; `--no-pdr-expansion` disables it |
| Incompatible expansion modes | Defaults off for fixed, PDR-only and landscape-only; explicit enablement errors |
| Cutoff compatibility | Explicit `--dimer-dg-cutoff` never switches objectives; incompatible combinations error |
| CLI/config precedence | Settings apply in command-line order; later values win |
| Help | Common `--help`, complete `--help-all` |

A separately specified selection or cutoff remains a setting until overridden;
changing methods does not silently discard it. Validation checks the final settings.

## Removal and migration

- Removed `--p3-weighted-keep-percent` and its runtime field. Legacy config key
  `p3_weighted_keep_percent` warns and is ignored; new saved configs omit it.
- Removed legacy individual-primer variation scoring, sorting and obsolete
  report fields. Pair-level metrics and positional PDR variation outputs remain.
- Renamed `--p3-num-return` to `--candidate-min-return`: a candidate-shortage
  warning threshold and single-mode off-target retention floor, default 5.
  The old CLI spelling warns; existing `num_return` config keys remain valid.
- Revised option names (decision 72): every option has a stage-prefixed long
  name, bounds read `<stage>-<min|max|opt>-<quantity>`, "objective" replaces
  "method", and args keys match the long names. Old spellings warn; old keys
  load. See the renamed-options table in `docs/cli-reference.md`.
- Replaced `-I` with `--dimer-iterations` (proposals per restart, default 5000);
  legacy `-I N` and `iter = N` convert to 5N.
- Unknown options/config keys remain errors, except approved compatibility keys.

## Retained options and defaults

| Group | Options / defaults |
| --- | --- |
| I/O | Required `-i`, `-o`; optional `-r`, advanced PDR-only `-a`; positional `--args` |
| Logging | `--log-file` defaults to `<output>.log`; console `auto`, `live`, `plain`, default `auto` |
| Layout | Minimum 252, maximum 420, PDR length 40; midpoint default, fixed advanced |
| PDR feasibility / scores | Advanced minimum candidates 0 (adaptive), score bounds 0.1 and 10000 |
| Primer3 size | Minimum 18, optimum 20, maximum 25 |
| Primer3 Tm | Minimum 57, optimum 60, maximum 63 C |
| Primer3 GC | 40..60 percent |
| Pair retention | Top 20 percent, minimum 5 when available, boundary ties retained |
| Pair coverage scoring | 2 total mismatches per primer, 0 terminal mismatches, terminal window 5 |
| Off-target | Paired default, single advanced; product range 1..1000 |
| Search | Advanced seed length 8; standard mismatch limit 2, adjacent mismatches advanced; energy cutoff -15000 |
| Resources | 8 threads; advanced chunk 100000000 bases, I/O block 134217728 bytes |
| Dimer objectives | All six retained; alternatives to the default remain advanced comparisons |
| Dimer budgets | 400 restarts; `--dimer-iterations` 5000 proposals/restart; seed 42 |
| Dimer rounds | Keep option and dormant code; only 1 accepted, default 1 |
| Comparison controls | Explicit selection retained; `--dimer-bad-percent` default 1, only used by top-k-bound |
| Warm start | Advanced `--dimer-start-prefix`, unset; compatible exports, not an execution checkpoint |
| Landscape | Points 0 (off), user-configurable 2..100; uniform by default, adaptive opt-in |
| Landscape budgets | 200 restarts, 1000 proposals per restart per cutoff |
| Landscape range / mode | -5000..-2000; landscape-only opt-in, default off; no explicit cutoff-list interface |
| Expansion amount | 20 bases per edge, configurable and bounded by layout |
| Expansion rounds | `--pdr-expansion-rounds`, default 1, maximum 1..5; cumulative accepted windows, early stop at zero affected or no accepted improvement |
| Thermodynamics | mv 50, dv 1.5, dNTP 0.6 mM; DNA 200 nM; non-dimer temperature 37 C |
| Dimer temperature | 58..62 C; equal bounds select one temperature |

Landscape cutoffs each receive an independent optimization. Adaptive allocation
starts at range endpoints, then the configured selection cutoff when interior,
then splits the interval maximizing width times `(1 + endpoint count change)`.
It uses the requested point budget, reuses discovered panels as search seeds,
and updates best-known counts across already sampled cutoffs.

Primer3 constraints and explicit single-mode off-target screening are retained.
The pair mismatch settings define joint coverage scores, not absolute rejection
thresholds. Pair ranking and percentage/minimum retention perform the filtering.
