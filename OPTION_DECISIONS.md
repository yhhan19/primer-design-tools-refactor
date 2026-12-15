# CLI option decisions

All 70 review decisions are approved and applied; decision 71 adds the
experimental switch and decision 72 revises option names. Option names in
decisions 1-71 are the names in use when each decision was made; see decision 72
for the current spellings. Unchanged behavior is marked as retained; implementation
changes were verified by the regression suites.

## 1. `--p3-weighted-keep-percent`

Decision: remove with legacy-configuration compatibility.

- Remove the public CLI flag and stored runtime field.
- Accept the legacy `p3_weighted_keep_percent` configuration key with a
  deprecation warning; its value has no effect.
- Stop writing the key in newly saved configurations.
- Update help, documentation and relevant regression checks during implementation.

Status: approved by user; implemented.

## 2. `--dimer-rounds`

Decision: keep the option with default 1; defer enabling multiple rounds until
explicit comparative testing is requested.

- Preserve current validation: only 1 is accepted.
- Keep the existing refinement code for possible future experiments.
- Do not claim multiple rounds improve results without comparative evidence.

Status: approved by user; current behavior retained.

## 3. `--p3-num-return`

Decision: keep behavior, rename and clarify scope, preserving the old CLI name
as a deprecated alias.

- Describe its candidate-shortage warnings and single-mode off-target retention
  minimum accurately; it does not control Primer3 candidate enumeration.
- Preserve default 5 and existing behavior.
- Replacement name: `--candidate-min-return`; document the deprecated alias.
- Preserve loading of existing `num_return` configuration keys.

Status: approved by user; implemented.

## 4. Default dimer objective

Decision: change the default `--dimer-methods` value from `min-below-cutoff` to
`min-affected-primers`.

- Minimize affected-primer count only, preserving the existing objective's
  no-secondary-tie-breaker semantics.
- Update default initialization, help, documentation and relevant regression
  expectations during implementation.
- Retention of other objective values is a separate review decision.

Status: approved by user; implemented.

## 5. Optional `min-below-cutoff` objective

Decision: keep as an advanced comparison option.

- Preserve explicit CLI and saved-configuration selection of this objective.
- It will no longer be the default after decision 4 is implemented.

Status: approved by user; retained with the new default applied.


## 6. Optional `min-affected-amplicons` objective

Decision: keep as an advanced comparison option.

- Preserve explicit CLI and saved-configuration selection.
- Preserve its existing objective: minimize affected amplicons, then total
  cutoff deficit as a tie-breaker.

Status: approved by user; current behavior retained.

## 7. Optional `sum` objective

Decision: keep as an advanced comparison option.

- Preserve explicit CLI and saved-configuration selection.
- Preserve its existing objective of maximizing total selected interaction energy.

Status: approved by user; current behavior retained.

## 8. Optional `min-max` objective

Decision: keep as an advanced comparison option.

- Preserve explicit CLI and saved-configuration selection.
- Preserve its existing objective of maximizing the worst selected interaction energy.

Status: approved by user; current behavior retained.

## 9. Optional `top-k-bound` objective and `--dimer-bad-percent`

Decision: keep both as advanced comparison controls.

- Preserve explicit CLI and saved-configuration selection of `top-k-bound`.
- Preserve `--dimer-bad-percent`, its default 1 percent, and its existing
  interaction-rank semantics; it is not an affected-primer percentage.

Status: approved by user; current behavior retained.

## 10. `--dimer-select`

Decision: keep explicit selection; default to the first listed method when
selection is omitted.

- Remove the implicit preference for `top-k-bound` in multi-method runs.
- Preserve explicit CLI and saved-configuration selection, including validation
  that the selected method is included in the requested method list.
- Update help, documentation and relevant regression expectations during
  implementation.

Status: approved by user; implemented.

## 11. `--pdr-search fixed`

Decision: keep `fixed` as an advanced alternative; retain `midpoint` as default.

- Preserve explicit CLI and saved-configuration selection of both algorithms.
- No layout algorithm or default behavior changes are requested.

Status: approved by user; current behavior retained.

## 12. `--off-target-mode single`

Decision: keep `single` as an advanced alternative; retain `paired` as default.

- Preserve explicit CLI and saved-configuration selection of both modes.
- Preserve the existing mode-specific behavior and controls.

Status: approved by user; current behavior retained.

## 13. `-H2`

Decision: keep the adjacent-mismatch metric as an advanced alternative; preserve
the standard `-H` metric as default.

- Preserve explicit CLI selection and saved `threshold_mode = adjacent` support.
- Preserve existing mismatch semantics and default settings.

Status: approved by user; current behavior retained.

## 14. `--dimer-landscape-points`

Decision: keep the current interface and default 0.

- Preserve 0 as disabled and 2..100 as the enabled cutoff-search count.
- Do not introduce a separate landscape-mode option.

Status: approved by user; current behavior retained.

## 15. Landscape allocation defaults

Decision: keep current defaults and let users set the number of points in args.

- Keep `dimer_landscape_points = 0` (disabled) by default; users may set 2..100
  in saved configurations or through the existing CLI option.
- Keep evenly spaced allocation as default and adaptive allocation opt-in
  (`dimer_landscape_adaptive = 0` by default).
- Keep the default cutoff range -5000 to -2000 cal/mol.
- Do not add explicit cutoff-list configuration as part of this review.

Status: approved by user; current behavior retained.

## 16. `--landscape-only`

Decision: keep opt-in, default off.

- Preserve explicit CLI and saved-configuration selection.
- Preserve existing mode restrictions and omission of main selection and
  selected-panel outputs when enabled.

Status: approved by user; current behavior retained.

## 17. `--dimer-landscape-restarts`

Decision: keep configurable, default 200 restarts per cutoff.

- Preserve the separate landscape restart setting in CLI and args files.

Status: approved by user; current behavior retained.

## 18. `--dimer-landscape-iterations`

Decision: keep configurable, default 1000 proposals per restart per cutoff.

- Preserve the separate landscape iteration setting in CLI and args files.

Status: approved by user; current behavior retained.

## 19. `--dimer-start-prefix`

Decision: keep as an advanced option, default unset.

- Preserve loading of compatible exported panel choices as optimization seeds.
- Document that this is a warm start, not an interrupted-run checkpoint.
- Preserve candidate compatibility checks and existing mode restrictions.

Status: approved by user; current behavior retained.

## 20. `--expand-affected-pdrs`

Decision: enable affected-PDR expansion by default.

- Change the default from off to on for the supported panel-design workflow.
- Preserve the existing single expansion stage and its validation.
- Provide an explicit CLI opt-out and preserve `expand_affected_pdrs = 0` in args.
- Resolve default handling for landscape-only, fixed-layout and PDR-only modes
  during implementation; do not bypass their existing compatibility checks.
- Update help, documentation, examples and relevant regression expectations.

Status: approved by user; implemented.

## 21. `--pdr-expansion-bases`

Decision: keep configurable, default 20 bases per edge.

- Preserve CLI and args-file configuration and existing layout bounds.

Status: approved by user; current behavior retained.

## 22. `--dimer-dg-cutoff` compatibility

Decision: report an error for incompatible option combinations instead of
implicitly switching objectives.

- Treat an explicitly supplied cutoff as a threshold, not an objective selector.
- Preserve compatible cutoff objectives and the default cutoff value.
- Reject explicit cutoff combinations with incompatible objectives with a clear
  error; account for both CLI and args-file settings.
- Update parsing, help, documentation and relevant regression checks.

Status: approved by user; implemented.

## 23. `--dimer-restarts`

Decision: keep configurable, default 400 restarts per method and pool.

- Preserve CLI and args-file configuration independently of landscape restarts.

Status: approved by user; current behavior retained.

## 24. `-I`

Decision: keep current behavior and default 1000; clarify the multiplier in help.

- Preserve up to `5 * -I` main-selection proposals per restart.
- Preserve the existing args-file `iter` setting and its other uses.
- Do not introduce a replacement direct proposal-count option.

Status: approved by user; help clarified.

## 25. `-S`

Decision: keep configurable, default random seed 42.

- Preserve the saved `seed` setting and existing use across search stages.
- Do not introduce random seed selection by default.

Status: approved by user; current behavior retained.

## 26. `-Ln` / `--amplicon-max`

Decision: add `--amplicon-max` as the preferred name; keep `-Ln` as a compatible
alias and preserve default 420.

- Preserve existing behavior and the saved `len_amp` configuration key.
- Update help and documentation to prefer the clearer long name.

Status: approved by user; implemented.

## 27. `-Lx` / `--amplicon-min`

Decision: add `--amplicon-min` as the preferred name; keep `-Lx` as a compatible
alias and preserve default 252.

- Preserve existing behavior and the saved `len_amp_min` configuration key.
- Update help and documentation to prefer the clearer long name.

Status: approved by user; implemented.

## 28. `-Lp` / `--pdr-length`

Decision: add `--pdr-length` as the preferred name; keep `-Lp` as a compatible
alias and preserve default 40.

- Preserve existing behavior and the saved `len_PDR` configuration key.
- Update help and documentation to prefer the clearer long name.

Status: approved by user; implemented.

## 29. `--pdr-min-candidates`

Decision: keep as an advanced option, default 0 (adaptive requirement).

- Preserve explicit positive candidate requirements through CLI and args files.
- Preserve current validation and adaptive behavior.

Status: approved by user; current behavior retained.

## 30. `-Un`

Decision: keep the lower PDR score bound as an advanced option, default 0.1.

- Preserve CLI and args-file configuration and existing behavior.

Status: approved by user; current behavior retained.

## 31. `-Ux`

Decision: keep the upper PDR score bound as an advanced option, default 10000.

- Preserve CLI and args-file configuration and existing behavior.

Status: approved by user; current behavior retained.

## 32. `-a`

Decision: keep the precomputed-risk PDR-only workflow as advanced, unset by default.

- Preserve CLI and args-file support and existing stage-skipping behavior.
- Document its interaction with the new expansion default during implementation.

Status: approved by user; current behavior retained.

## 33. `--console-mode`

Decision: keep `auto`, `live` and `plain`, default `auto`.

- Preserve automatic terminal detection and explicit mode overrides.
- Preserve complete run logging independently of console presentation.

Status: approved by user; current behavior retained.

## 34. `--log-file`

Decision: keep the custom-path override and default `<output-prefix>.log`.

- Preserve complete plain-text run logging and existing error-log fallback.

Status: approved by user; current behavior retained.

## 35. `-t`

Decision: keep configurable, default 8 worker threads.

- Preserve CLI and saved `nthreads` configuration.
- Do not introduce automatic CPU-thread detection as the default.

Status: approved by user; current behavior retained.

## 36. `-C`

Decision: keep reference chunk size as an advanced option, default 100000000 bases.

- Preserve CLI and saved `chunk_size` configuration and existing behavior.

Status: approved by user; current behavior retained.

## 37. `-B`

Decision: keep reference I/O block size as an advanced option, default 134217728
bytes (128 MiB).

- Preserve CLI and saved `block_size` configuration and existing behavior.

Status: approved by user; current behavior retained.

## 38. `--args` precedence

Decision: apply CLI and args-file settings in command-line order; later values win.

- Remove special position-independent priority for CLI dimer settings.
- Apply each args file at its position in the command line, preserving normal
  validation of the resulting effective settings.
- Update help, documentation and regression checks to use one consistent rule.

Status: approved by user; implemented.

## 39. Unknown or removed options and configuration keys

Decision: retain errors for unknown settings, except explicitly supported
deprecated aliases and migration keys.

- Do not silently ignore unknown CLI options or args-file keys.
- Preserve the compatibility exceptions approved elsewhere in this document.

Status: approved by user; current error policy retained.

## 40. `--pair-keep-percent`

Decision: keep configurable, default 20 percent.

- Preserve ranked-pair retention, including ties, and CLI/args-file support.

Status: approved by user; current behavior retained.

## 41. `--pair-min-return`

Decision: keep configurable, default 5.

- Preserve the minimum ranked-pair retention when available and CLI/args-file
  support, alongside percentage-based retention.

Status: approved by user; current behavior retained.

## 42. Legacy individual-primer variation scoring

Decision: remove the old individual-primer alignment-variation scoring and
sorting, including obsolete individual variation report fields.

- Use pair-level alignment scoring and retention for candidate variation ranking.
- Remove obsolete individual variation calculations, sorting, report fields and
  supporting code where no remaining active workflow depends on them.
- Preserve Primer3 constraints and the separately approved single-mode
  off-target screening behavior.
- Preserve pair-level metrics and positional variation/risk outputs used by PDR
  design; these are separate from the legacy individual-primer scoring.
- Update affected report documentation and regression checks during implementation.
- This complements decision 1 to remove `--p3-weighted-keep-percent` with
  legacy-config compatibility.

Status: approved by user; implemented.

## 43. `--pair-max-mismatches`

Decision: keep configurable, default 2 mismatches per primer.

- Preserve CLI and args-file configuration.
- Preserve its role in joint alignment-coverage scoring, rather than direct
  rejection of candidate pairs.

Status: approved by user; current behavior retained.

## 44. `--pair-max-3prime-mismatches`

Decision: keep configurable, default 0 terminal mismatches per primer.

- Preserve CLI and args-file configuration and its role in joint
  alignment-coverage scoring.

Status: approved by user; current behavior retained.

## 45. `--pair-3prime-window`

Decision: keep configurable, default 5 terminal bases.

- Preserve CLI and args-file configuration and existing terminal-window scoring.

Status: approved by user; current behavior retained.

## 46. `--p3-min-size`

Decision: keep configurable, default 18.

- Preserve CLI and args-file configuration and existing Primer3 constraint.

Status: approved by user; current behavior retained.

## 47. `--p3-opt-size`

Decision: keep configurable, default 20.

- Preserve CLI and args-file configuration and existing Primer3 preference.

Status: approved by user; current behavior retained.

## 48. `--p3-max-size`

Decision: keep configurable, default 25.

- Preserve CLI and args-file configuration and existing Primer3 constraint.

Status: approved by user; current behavior retained.

## 49. `--p3-min-tm`

Decision: keep configurable, default 57 degrees C.

- Preserve CLI and args-file configuration and existing Primer3 constraint.

Status: approved by user; current behavior retained.

## 50. `--p3-opt-tm`

Decision: keep configurable, default 60 degrees C.

- Preserve CLI and args-file configuration and existing Primer3 preference.

Status: approved by user; current behavior retained.

## 51. `--p3-max-tm`

Decision: keep configurable, default 63 degrees C.

- Preserve CLI and args-file configuration and existing Primer3 constraint.

Status: approved by user; current behavior retained.

## 52. `--p3-min-gc`

Decision: keep configurable, default 40 percent.

- Preserve CLI and args-file configuration and existing Primer3 constraint.

Status: approved by user; current behavior retained.

## 53. `--p3-max-gc`

Decision: keep configurable, default 60 percent.

- Preserve CLI and args-file configuration and existing Primer3 constraint.

Status: approved by user; current behavior retained.

## 54. `-k`

Decision: keep as an advanced option, default 8.

- Preserve CLI and saved `kmer_len` configuration and existing search behavior.

Status: approved by user; current behavior retained.

## 55. `-H`

Decision: keep configurable, default 2.

- Preserve CLI and args-file support for the standard background-search mismatch
  limit, independently of pair alignment-coverage settings.

Status: approved by user; current behavior retained.

## 56. `-G`

Decision: keep configurable, default -15000 cal/mol.

- Preserve CLI and saved `dg_thres` configuration and existing behavior.
- Keep this background off-target cutoff distinct from the dimer cutoff.

Status: approved by user; current behavior retained.

## 57. `--off-target-amp-min`

Decision: keep configurable, default 1 bp.

- Preserve CLI and args-file support and existing paired off-target behavior.

Status: approved by user; current behavior retained.

## 58. `--off-target-amp-max`

Decision: keep configurable, default 1000 bp.

- Preserve CLI and args-file support and existing paired off-target behavior.

Status: approved by user; current behavior retained.

## 59. `--mv`

Decision: keep configurable, default 50 mM.

- Preserve CLI and args-file support and existing thermodynamic calculations.

Status: approved by user; current behavior retained.

## 60. `--dv`

Decision: keep configurable, default 1.5 mM.

- Preserve CLI and args-file support and existing thermodynamic calculations.

Status: approved by user; current behavior retained.

## 61. `--dntp`

Decision: keep configurable, default 0.6 mM.

- Preserve CLI and args-file support and existing thermodynamic calculations.

Status: approved by user; current behavior retained.

## 62. `--dna`

Decision: keep configurable, default 200 nM.

- Preserve CLI and args-file support and existing thermodynamic calculations.

Status: approved by user; current behavior retained.

## 63. `--temp`

Decision: keep configurable, default 37 degrees C.

- Preserve CLI and args-file support for non-dimer thermodynamic scoring.
- Keep the dimer temperature window separate.

Status: approved by user; current behavior retained.

## 64. `--dimer-temp-min`

Decision: keep configurable, default 58 degrees C.

- Preserve CLI and args-file support and existing dimer temperature-window
  validation and scoring.

Status: approved by user; current behavior retained.

## 65. `--dimer-temp-max`

Decision: keep configurable, default 62 degrees C.

- Preserve CLI and args-file support and existing dimer temperature-window
  validation and scoring, including equal bounds for a single temperature.

Status: approved by user; current behavior retained.

## 66. `-i`

Decision: keep the current interface and behavior.

- Preserve required input accepting one alignment file or a directory of
  alignments, and existing args-file support.
- Do not add a preferred `--input` alias as part of this review.

Status: approved by user; current behavior retained.

## 67. `-o`

Decision: keep the current interface and behavior.

- Preserve the required output filename prefix and existing args-file support.
- Do not add a preferred `--output-prefix` alias as part of this review.

Status: approved by user; current behavior retained.

## 68. `-r`

Decision: keep the current interface and behavior.

- Preserve the optional background reference and existing args-file support;
  omitting the reference skips off-target screening.
- Do not add a preferred `--reference` alias as part of this review.

Status: approved by user; current behavior retained.

## 69. Standard and advanced help

Decision: separate standard and advanced help.

- Show common options in `-h` / `--help`.
- Add `--help-all` to show the complete option inventory, including options
  designated advanced during this review.
- Update documentation and relevant help regression checks.

Status: approved by user; implemented.

## 70. Expansion defaults in incompatible modes

Decision: automatically default expansion off in fixed-layout, PDR-only and
landscape-only modes; reject explicit enablement in those modes.

- Default expansion on only for the supported full midpoint panel workflow.
- Preserve explicit disablement through CLI and args files.
- Track explicit settings so incompatible enablement produces a clear error.

Status: approved by user; implemented.

## 71. `--experimental`

Decision: gate settings outside the standard method behind one switch.

- Reject experimental settings unless `--experimental` is given: `-a`,
  `--pdr-search fixed`, the `primer-coverage`/`primer-binding` PDR objectives,
  `--pdr-top-primers`, `--pdr-min-candidates`, `-Ux`/`-Un`, single off-target
  mode, `-k`, `-H2`, `-C`/`-B`, non-default dimer objectives with
  `--dimer-select` and `--dimer-bad-percent`, `--dimer-start-prefix`, and all
  cutoff-landscape options. `site-variation` and `pair-binding` stay standard.
- Judge settings by final value against defaults, so saved configurations
  load by content; check once after parsing; save nothing on rejection.
- Report experimental mode in the run log and save `experimental = 1`.
- Show `--experimental` in `--help`; list gated settings in `--help-all`.

Status: implemented; option set to be revisited when the benchmark
configuration is frozen.

## 72. Option-name revision

Decision: give every option a long name of the form `--<stage>-...`, place
`min`/`max`/`opt` before the quantity, use "objective" rather than "method", and
make args-file keys the long names with underscores.

- Stages: `pdr`, `p3`, `pair`, `off-target`, `dimer`, `pdr-expansion`;
  `--threads`, `--seed`, `--binding-temp` and the Primer3 thermodynamic names
  (`--mv`, `--dv`, `--dntp`, `--dna`) stay global.
- Renamed: `--amplicon-min/max` (`-Lx`/`-Ln`) to `--amplicon-min/max-length`;
  `-Lp` to `--pdr-length`; `-Ux`/`-Un` to `--pdr-max/min-score`;
  `--pair-bound-relative-min` to `--pair-min-relative-bound`;
  `--off-target-amp-min/max` to `--off-target-min/max-product`; `--temp` to
  `--off-target-temp`; `-H2` to `--off-target-max-adjacent-mismatches`;
  `--dimer-methods`/`--dimer-select` to `--dimer-objectives`/
  `--dimer-final-objective`; `--dimer-temp-min/max` to `--dimer-min/max-temp`;
  `--dimer-landscape-min/max` to `--dimer-landscape-min/max-cutoff`;
  `--landscape-only` to `--dimer-landscape-only`; `--expand-affected-pdrs` to
  `--pdr-expansion` (it also targets min-max bottlenecks, not only affected
  primers).
- Added long names for short-only options, keeping the short forms as silent
  aliases: `--off-target-seed-length` (`-k`), `--off-target-max-mismatches`
  (`-H`), `--off-target-dg-cutoff` (`-G`), `--off-target-chunk-size` (`-C`),
  `--off-target-block-size` (`-B`), `--threads` (`-t`), `--seed` (`-S`).
- `-I` is replaced by `--dimer-iterations`, counted in proposals per restart like
  `--dimer-landscape-iterations`, rather than in fifths of a proposal count.
  Default 5000 keeps the main search budget unchanged. Legacy `-I N` and
  `iter = N` convert to 5N.
- Old spellings are accepted with a deprecation warning; old args keys load
  silently, so existing saved configurations rerun unchanged.
- `-i`, `-o`, `-r` and `-a` keep their names (decisions 66-68, 32).
- `--pdr-objective` values are unchanged: making them uniform would reuse
  `pair-coverage`, a retired objective with different semantics.

Status: approved by user; implemented.
