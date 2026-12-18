# CLI reference and pipeline

[Quick start](../README.md)

## Inputs and pipeline

- **Targets (`-i`, required):** one FASTA alignment or a nonrecursive directory
  of alignments. Paths are sorted before assigning segment indices. Sequences
  within each alignment must have equal lengths; different segments may differ.
  A single sequence can also serve as an alignment.
- **Background (`-r`, optional):** reference FASTA for off-target screening.
  Intended target products are not automatically excluded from it.
- **Output (`-o`, required):** filename prefix; create its parent directory first.
- **Precomputed risk (`-a`, advanced):** one score per aligned position. This
  selects PDR-only mode. With directory input, the same file applies to each
  segment and must match every alignment's length.

FASTA input accepts DNA, IUPAC ambiguity codes and `-`, normalizes lowercase,
and requires a header before sequence data.

The full pipeline:

1. Build a consensus template and positional variation risk for each alignment.
2. Choose PDR placement (`midpoint` by default; `fixed` remains advanced).
3. Generate Primer3 candidates, check pair geometry and product length, then
   score pairs against the alignment and retain the highest-ranked pairs.
4. Optionally screen retained candidates against the background reference.
5. Alternate successive amplicons per segment between two pools and optimize
   interactions while preserving validated pair combinations.
6. By default, expand affected PDRs once and rerun selection, retaining the initial
   panel unless the trial passes validation and improves the configured objective.
7. Write the selected panel, coverage reports and dimer annotations.

## Main options and defaults

Use `--help` for common options and `--help-all` for the complete inventory.
Energies are in **cal/mol**, temperatures in **°C**, lengths in **bp**.

| Area | Options | Default |
| --- | --- | --- |
| Product size | `--amplicon-min-length`, `--amplicon-max-length` | 252–420 |
| Layout | `--pdr-length`, `--pdr-search` | 40, `midpoint` |
| Candidate feasibility | `--pdr-min-candidates` | 0 (adaptive) |
| PDR objective | `--pdr-objective` | `pair-binding` |
| Experimental individual summary | `--pdr-top-primers` | 5 |
| Joint (binding/coverage) summary | `--pdr-top-pairs` | 5 |
| PDR score bounds | `--pdr-min-score`, `--pdr-max-score` | 0.1, 10000 |
| Primer size | `--p3-min-size`, `--p3-opt-size`, `--p3-max-size` | 18, 20, 25 |
| Primer Tm | `--p3-min-tm`, `--p3-opt-tm`, `--p3-max-tm` | 57, 60, 63 |
| Primer GC | `--p3-min-gc`, `--p3-max-gc` | 40–60% |
| Shortage warning / single-mode retention floor | `--candidate-min-return` | 5 |
| Pair retention | `--pair-min-relative-bound`, `--pair-max-return` | all pairs with joint binding >= 0.5 x best; no cap (`--pair-max-return 0`); boundary ties kept at a cap |
| Relative pair-binding floor | `--pair-min-relative-bound` | 0.5 times the best joint bound fraction per PDR |
| Pair coverage scoring | `--pair-max-mismatches`, `--pair-max-3prime-mismatches`, `--pair-3prime-window` | 2 total, 0 terminal, 5-base window |
| Off-target mode | `--off-target-mode` | `paired` |
| Off-target product range | `--off-target-min-product`, `--off-target-max-product` | 1–1000 |
| Off-target seed / mismatch limit | `--off-target-seed-length` (`-k`), `--off-target-max-mismatches` (`-H`) | 8, 2 |
| Off-target energy cutoff | `--off-target-dg-cutoff` (`-G`) | −15000 |
| Reference chunk / I/O block | `--off-target-chunk-size` (`-C`), `--off-target-block-size` (`-B`) | 100000000, 134217728 |
| Workers | `--threads` (`-t`) | 8 |
| Objective | `--dimer-objectives`, `--dimer-final-objective` | `min-affected-primers`; final = first listed |
| Dimer cutoff | `--dimer-bound-cutoff` (fraction bound) or `--dimer-dg-cutoff` (cal/mol) | fraction bound 0.0001 for cutoff objectives |
| Dimer edge weight | `--dimer-weight`, `--dimer-lambda-linear` | `topology`; 1 (`best-structure` is experimental) |
| Hard 3' rules | `--dimer-forbid-3prime-match`, `--dimer-forbid-3prime-mismatch` | 3, 5 (0 = off) |
| Dimer temperature | `--dimer-min-temp`, `--dimer-max-temp` | 58–62 |
| Main search | `--dimer-restarts`, `--dimer-iterations`, `--seed` (`-S`) | 400 restarts, 5000 proposals per restart, seed 42 |
| Expansion | `--pdr-expansion`, `--pdr-expansion-bases` | On for full midpoint runs, 20 bases per edge |
| Expansion passes | `--pdr-expansion-rounds` | 1; configurable maximum of 1–5 with early stopping |
| Binding search | `--pdr-expansion-binding-rounds` | 3; 0–10 PDR widenings in the binding search (progressive filling of per-PDR binding floors) after the dimer passes (0 = off), `min-affected-primers` only; runs only once the panel is clean |
| Binding search resolution | `--pdr-expansion-binding-resolution` | 0.02; bisection resolution of the per-PDR floors (progressive filling), in joint bound fraction, in (0,1) |
| Cache | `--dimer-cache` | `auto` |
| Concentrations | `--mv`, `--dv`, `--dntp`, `--dna` | 50, 1.5, 0.6 mM; 200 nM DNA |
| Off-target temperature | `--off-target-temp` | 37 |
| Binding (annealing) temperature | `--binding-temp` | 60 |

Every option has a long name of the form `--<stage>-...`, where the stage is
`pdr`, `p3`, `pair`, `off-target`, `dimer` or `pdr-expansion`; bounds are written
`<stage>-<min|max|opt>-<quantity>`. The short forms `-k`, `-H`, `-G`, `-C`, `-B`,
`-t` and `-S` remain as aliases. `--off-target-max-adjacent-mismatches` opts into an
adjacent-mismatch metric instead of the standard Hamming limit. Pass signed
energies, for example `--off-target-dg-cutoff -15000`.

### Renamed options

The spellings below still work but print a deprecation warning. Saved `.args`
files that use the old keys still load.

| Old | Preferred | Old args key | New args key |
| --- | --- | --- | --- |
| `--amplicon-min`, `-Lx` | `--amplicon-min-length` | `len_amp_min` | `amplicon_min_length` |
| `--amplicon-max`, `-Ln` | `--amplicon-max-length` | `len_amp` | `amplicon_max_length` |
| `-Lp` | `--pdr-length` | `len_PDR` | `pdr_length` |
| `-Ux`, `-Un` | `--pdr-max-score`, `--pdr-min-score` | `u_max`, `u_min` | `pdr_max_score`, `pdr_min_score` |
| `--pair-bound-relative-min` | `--pair-min-relative-bound` | `pair_bound_relative_min` | `pair_min_relative_bound` |
| `--off-target-amp-min/max` | `--off-target-min-product`, `--off-target-max-product` | `off_target_amp_min/max` | `off_target_min_product/max_product` |
| `-G` (alias kept) | `--off-target-dg-cutoff` | `dg_thres` | `off_target_dg_cutoff` |
| `--temp` | `--off-target-temp` | `temp` | `off_target_temp` |
| `-k` (alias kept) | `--off-target-seed-length` | `kmer_len` | `off_target_seed_length` |
| `-H` (alias kept), `-H2` | `--off-target-max-mismatches`, `--off-target-max-adjacent-mismatches` | `threshold` + `threshold_mode` | `off_target_max_mismatches` or `off_target_max_adjacent_mismatches` |
| `-C`, `-B` (aliases kept) | `--off-target-chunk-size`, `--off-target-block-size` | `chunk_size`, `block_size` | `off_target_chunk_size`, `off_target_block_size` |
| `-t` (alias kept) | `--threads` | `nthreads` | `threads` |
| `-S` (alias kept) | `--seed` | `seed` | `seed` |
| `-I N` | `--dimer-iterations 5N` | `iter = N` | `dimer_iterations = 5N` |
| `--dimer-methods` | `--dimer-objectives` | `dimer_methods` | `dimer_objectives` |
| `--dimer-select` | `--dimer-final-objective` | `dimer_select` | `dimer_final_objective` |
| `--dimer-temp-min/max` | `--dimer-min-temp`, `--dimer-max-temp` | `dimer_temp_min/max` | `dimer_min_temp/max_temp` |
| `--dimer-landscape-min/max` | `--dimer-landscape-min-cutoff`, `--dimer-landscape-max-cutoff` | `dimer_landscape_min/max` | `dimer_landscape_min_cutoff/max_cutoff` |
| `--landscape-only` | `--dimer-landscape-only` | `landscape_only` | `dimer_landscape_only` |
| `--expand-affected-pdrs`, `--no-expand-affected-pdrs` | `--pdr-expansion`, `--no-pdr-expansion` | `expand_affected_pdrs` | `pdr_expansion` |
| `--p3-num-return` | `--candidate-min-return` | `num_return` | `candidate_min_return` |
| (none) | `--dna` | `dna_conc` | `dna` |

`-I` used to count main-search proposals in fifths: the search ran `5 * -I`
proposals per restart. `--dimer-iterations` is the proposal count itself, the
same unit as `--dimer-landscape-iterations`, so the default is now 5000 instead
of 1000 and default runs do the same work. A legacy `-I N` or `iter = N` is
converted to `5N`.

## PDR feasibility

PDR feasibility counts Primer3-valid individual primers using
`--pdr-min-candidates` (0 selects the adaptive minimum). The existing regional
variation objective balances placement quality. By default, candidate-level MSA coverage,
3-prime matching and fraction-bound ranking apply later, during pair selection;
there is no variation-based PDR precheck or local coverage refinement.

The experimental `--pdr-coverage-deficit` option has been removed. Its old args-file
key, `pdr_coverage_deficit`, is ignored with a warning and omitted from newly
saved configurations. New runs do not produce `.pdr-precheck.tsv` files.

## Experimental candidate-primer PDR objectives

`--pdr-objective site-variation` retains the original site-risk objective. It is
no longer the default and now requires `--experimental`. Two further opt-in
objectives instead evaluate the actual Primer3-valid individual primers
available in each PDR, separately for left and right windows:

| Objective | Individual-primer quality across alignment rows |
| --- | --- |
| `primer-coverage` | Fraction satisfying both total and terminal mismatch limits |
| `primer-binding` | Mean predicted primer/target bound fraction at `--binding-temp` and `--dna` |

Each primer is assessed once and its metrics are reused across all containing
PDRs. The best N candidates under the selected metric are averaged, where
N is `--pdr-top-primers`. Missing candidate slots contribute zero to that mean;
this softly penalizes scarcity without adding an MSA feasibility threshold.
Adding poor alternatives does not penalize a window that already has N better
candidates. Primer3 candidate counts and the existing tiling constraints still
determine hard feasibility.

For quality Q in [0,1] and PDR length L, the experimental window cost is
`L * L * (1 - Q)`. This replaces the squared site-risk sum as the input to the
same balanced worst/total PDR search. It adds no local coverage precheck, hard
variation cutoff, or post-search window refinement.

Binding is an isolated, single-structure reference estimate, not an extension
or amplification probability. It uses both strands at `--dna` nM and evaluates
every known site without zeroing 3-prime failures, retaining a thermodynamic
gradient when mismatch-based coverage is zero. Terminal compatibility is
reported separately; downstream pair filtering/ranking keeps its existing
3-prime rules. Prefer `primer-coverage` when the PDR objective itself should
reflect those mismatch rules. The two modes do not combine metrics with
unvalidated weights.

All metrics use all MSA rows as the denominator; gaps, ambiguous bases and
out-of-bounds sites contribute zero. Binding calculations are cached for repeated
physical primer/target sequences, but the binding mode can still cost more than
the default or coverage mode. Its duplex search can select partial or shifted
overlaps within each extracted site. Review the results as experimental scores.

```bash
./bin/dpro -i alignment.fasta -o results/experimental \
  --pdr-objective primer-coverage --pdr-top-primers 5
```

Use `--pdr-objective primer-binding` to explore thermodynamic scoring with the
chosen `--binding-temp` and `--dna` conditions. Both options round-trip through args
files as `pdr_objective` and `pdr_top_primers`. Candidate objectives cannot be
combined with a precomputed site-risk file (`-a`). The default path does not
perform extra candidate-quality evaluations.

Experimental runs write `.segment<N>.pdr-objective.tsv` with candidate counts,
top-N quality and component means, window costs and selected flags. Metrics are
fractions from 0 to 1. Binding fields are `.` in coverage mode because binding
was not evaluated. No experimental option is enabled by default.

## Pair PDR objectives

Three objectives score left/right region pairs: `binding` (alias
`pair-binding`, the default), `coverage`, and `site` (alias `site-variation`:
the two windows' site-risk costs are added, and it needs `--experimental`).
`binding` and `coverage` score
each region pair `(f,r)` jointly from its actual candidate primer pairs, and
differ only in the per-sequence value described below. Saved `.args` files store
the canonical names. The old `pair-coverage` mode (an ungated score) is retired:
CLI and saved-args uses fail with a message directing you to `coverage` or
`pair-binding`. The individual-window objectives `primer-coverage` and
`primer-binding` need `--experimental`.

For each region pair, enumerate the Cartesian product of its Primer3-valid
individual candidates. Apply the same coordinate/product-size rules as downstream
pair generation: midpoint mode enforces the actual `--amplicon-min-length`/`--amplicon-max-length`
range; fixed mode uses its existing layout rules without an actual-product filter.
There is no additional Primer3 pair call, dimer calculation or off-target check
at this stage.

Every score is an average over the sequences in the MSA. For V alignment rows,
each candidate pair has quality

`q = sum_v(min(value_left[v], value_right[v])) / V`,

where the pair is limited, on each sequence, by its weaker primer:

| Objective | Per-sequence primer value |
| --- | --- |
| `binding` | Bound fraction at `--binding-temp` and `--dna`; 0 when the primer has more than `--pair-max-3prime-mismatches` mismatches in the 3-prime window (`--pair-3prime-window`), since duplex stability cannot capture a blocked 3' end. The total-mismatch limit does not gate it. |
| `coverage` | Mismatch-tier score `1 - w(m)` for m mismatches, with `w(0)=0` and `w(m)=min(1, 0.05*4^(m-1))` (1, 0.95, 0.8 for 0, 1, 2 mismatches); 0 when the site fails `--pair-max-mismatches` or the 3-prime limit. |

Unknown/gapped sites contribute zero; the denominator remains all alignment rows.
Binding has the same isolated-duplex limitations described above and is not an
amplification probability.

Let N be `--pdr-top-pairs` (default 5). Sort pairs by the selected quality and use
`Q = sum(best min(N, available) pair qualities) / N`. Missing slots contribute
zero. The joint cost is exactly **`R(f,r) = 1 - Q`**, in [0,1], with no square,
length multiplier or other rescaling. Pair alternatives may share primers; N
pairs do not imply N distinct primers on each side. No hard MSA gate is added.

```bash
./bin/dpro -i alignment.fasta -o results/experimental-joint \
  --pdr-objective pair-binding --pdr-top-pairs 5
```

`pdr_top_pairs` is saved in args files separately from `pdr_top_primers`, which controls the older individual
modes. A precomputed site-risk file (`-a`) is incompatible with these objectives.

The DP applies `max(R(f,r)-u,0) + alpha*u` once per region pair, with the existing
alpha of 0.1. Joint modes use threshold bounds [0,1] and tolerance 1e-6,
overriding `--pdr-max-score`/`--pdr-min-score`. The gradient counts region pairs.
Final scoring uses the corresponding fractional worst tail: for m region pairs,
sum the largest `floor(alpha*m)` losses plus the fractional remainder times the
next loss. This matches the minimum of the threshold surrogate for a given
chain; older modes retain their original scoring. The outer threshold search
remains the existing numerical search, rather than an exhaustive search over
all possible thresholds and chains.
Only chains from the printed threshold-search iterations compete for the final
result. Feasibility probes do not seed the incumbent. The final
`Retained PDR solution` line names the selected iteration, threshold, amplicon
count and direct loss so the output can be matched to the search log. Each
iteration also prints an `amplicons` column: this is the number of left/right
PDR region pairs, not the number of individual regions.

Candidate variant profiles, candidate-pair metrics and region-pair summaries are
cached within the optimizer. A thermodynamic calculation is performed once per
unique physical primer/target sequence combination, not once per candidate pair.
Pair metrics use a hash cache. The individual primer means provide the exact bound
`q(left,right) <= min(mean_bound_left, mean_bound_right)`: after N pairs are found,
combinations whose bound is strictly below the current N-th score are skipped.
Feasible-pair counts and boundary tie handling are preserved. This pruning does
not approximate Q or change the objective.

Logs separate `PDR binding preprocessing` (profile count, unique duplex calculations,
elapsed time) from `Joint PDR scoring` (region-pair count, unique primer-pair
evaluations, skipped combinations, elapsed time). Joint modes can still require
more time and memory than individual-region modes, particularly for diverse MSA
sites that require many distinct thermodynamic calculations.

The `.segment<N>.pdr-objective.tsv` report uses a joint schema for these modes:
left/right half-open, zero-based region coordinates; feasible candidate-pair
count; requested/used top N; top-N mean quality, joint coverage, exact 3-prime
match, bound and known fractions; `joint_cost`; selected flag; binding conditions.
It contains evaluated region pairs, including the selected chain, rather than
forcing evaluation of unused states for reporting. Metrics are fractions from
0 to 1, and missing top-N slots also contribute zero to the component means.
Binding fields are always evaluated in the joint mode. Diagnostic coverage and
3-prime means describe the pairs selected by binding alone.

## Pair ranking and retention

The mismatch settings assess the individual aligned sequences, not mismatches
against the consensus used to generate primers. Both primers must satisfy the
total and terminal mismatch limits on the same aligned sequence for it to count
as jointly covered. Gaps and ambiguous binding sites count as unknown rather
than matches; coverage fractions use all alignment sequences.

Pair ranking follows `--pdr-objective`, so region placement and pair choice use
one score. With `binding`, pairs rank by `joint_bound_fraction`, then
`joint_coverage_score`; with `coverage`, by `joint_coverage_score` (the mean over
rows of the smaller primer's mismatch-tier score), then `joint_bound_fraction`.
With `site`, pairs rank by joint coverage, then joint exact terminal-match
fraction, then higher `joint_bound_fraction`. The `pair-msa.tsv` reports add a
final `joint_coverage_score` column; PDR objective reports add
`mean_joint_coverage_score`.
For each alignment row, the binding score is the smaller of the left and right
primer's predicted bound fractions. These scores are averaged over all rows;
unknown sites and rows failing either primer's terminal mismatch limit contribute
zero. The total-mismatch limit still determines joint coverage, the first ranking
priority; it is not an additional gate on the continuous binding score.

Binding uses Primer3's duplex thermodynamics at `--binding-temp` (default 60 C,
an annealing-like temperature), with `--dna` (default 200 nM) as the assumed
concentration of each primer/target-site strand. At 37 C nearly every 20-nt
duplex is close to fully bound, mismatches included, so scores barely separate
candidates; at annealing temperatures mismatches lower binding sharply. Set
`--binding-temp` to your protocol's annealing temperature. This is a
reference-condition score, not an amplification probability. `--off-target-temp` (default
37 C) keeps its off-target scoring role, and the dimer temperature window is
independent. Binding-site sequences are extracted
at their MSA coordinates and oriented as physical strands; the thermodynamic
search can choose partial or shifted overlaps within each extracted site. The
separate 3-prime checks always use the original MSA positions.

Before initial dimer selection, a pair must have positive `joint_bound_fraction`
and meet the relative floor `bound >= rho * best_bound` within its PDR.
`--pair-min-relative-bound` sets rho (default 0.5, range [0,1]); the args-file key
is `pair_min_relative_bound`. The best is computed over all geometry-valid scored
pairs, not the first coverage-ranked pair. For example, best binding 20% gives
a 10% floor by default. The boundary is inclusive. Setting rho=0 disables the
relative floor but still excludes exactly zero binding.

Eligible pairs sort first, followed by the objective's ranking within that group. The gate uses full-precision values, not rounded
percentages. Retention computes the requested percentage from all ranked
candidates, then caps the count at the number of eligible pairs. Minimum-return
counts and boundary ties never restore pairs below the floor. If only one pair
qualifies, only one is retained even when the requested minimum is five.
Unused individual primers are removed. An all-zero PDR writes the full ranking
and fails before off-target/dimer selection. Zero strict coverage is not itself
an exclusion if terminal-compatible joint binding passes the floor.

```bash
./bin/dpro --args design.args --pair-min-relative-bound 0.5
```

Expansion applies the floor to new alternatives and appends survivors to the
previously accepted candidate set. Existing pairs, their order and their oligo
indices are preserved, including pairs now below a raised expanded-region floor.
This explicit exception keeps the incumbent feasible and candidate membership
monotonic across rounds. Off-target and expansion-specific geometry checks apply
to additions; the final combined panel must still pass all layout checks before
an expansion is accepted. Per target, selected coverage may move inward at each
outer end by up to `--pdr-expansion-bases` per round (default 20 bp). This permits
small endpoint shifts during expansion while preserving previously covered
interior positions, preventing new internal gaps and same-pool overlap. The
audit records `terminal_shift_tolerance_bp`. Expansion audit lines report preserved candidate
counts. Accepted expansion TSVs identify `kept_from_previous_candidate_set` and
`kept_expansion_addition`, rather than implying all rows passed a newly raised
floor. The per-generation raw ranking still records rejected alternatives.

The log shows all three ranking metrics together as percentages for the top
three pairs, the last retained pair and the first dropped pair. Each full
`.pair-msa.tsv` records every candidate's `kept` flag and `retention_reason`.
Zero-binding pairs have reason `zero_joint_bound_fraction`; positive pairs below
the relative floor have reason `below_relative_bound_fraction`. For other dropped
pairs, the reason identifies the first lower-priority comparison against
the last retained pair (`lower_joint_coverage` or `lower_joint_bound_fraction`); it is not an absolute rejection threshold.
TSV metric values remain fractions from 0 to 1 at full precision.

Primer3 constraints remain active. Repeated Primer3 validation of complete
pairs is disabled; pair geometry, actual product-length checks in midpoint mode,
and alignment ranking apply after candidate generation.

## Dimer objectives

Higher interaction energy is better. Every objective scores each selected primer's
self-dimer like a pair (a loop edge on its node).

- `min-affected-primers` (default): minimize affected-primer count; among panels
  with equal counts, minimize the dimer-load band, then maximize the selected pairs'
  template binding (minimum, then mean pair-MSA joint bound fraction). Dimer load is
  the sum of bound fractions (at `--dimer-min-temp`, `--dna`) over every selected
  same-pool interaction, self-dimers included, compared in half-decade log10 bands,
  so binding still decides among panels whose load is within the same band. Neither
  tie-break ever outweighs one affected primer.
- `min-affected-amplicons`: minimize affected targets, then total cutoff deficit.
- `min-below-cutoff`: minimize below-cutoff interactions.
- `sum`, `min-max`, `top-k-bound`: advanced energy comparisons. They can be
  requested together. `top-k-bound` uses `--dimer-bad-percent` (default 1%) to set
  the allowed number of worst interactions; it is not an affected-primer percentage.

The three cutoff objectives must each be requested alone. The threshold is set
by `--dimer-bound-cutoff` (equilibrium fraction bound of a primer pair, default
0.0001) or `--dimer-dg-cutoff` (cal/mol); the later one given wins. A fraction is
converted once to the equivalent dG at `--dimer-min-temp` and `--dna` (each
primer), e.g. 0.0001 is about −4090 cal/mol at 58 °C and 200 nM, so selection is
identical to passing that dG directly. Either option sets only the threshold; incompatible objectives cause an
error instead of an implicit method switch. For multi-method comparisons,
`--dimer-final-objective` chooses the final panel; otherwise the first listed objective wins.
Each objective resets to `--seed`. Equal dimer temperature bounds select one temperature;
`--off-target-temp` (off-target) and `--binding-temp` (pair binding) are independent of it.

### Topology-aware dimer weight

Dimer selection combines a thermodynamic weight with hard 3' sequence rules.

`--dimer-weight topology` (default) weights each pair by

    dG_eff = min( dG_any, dG_one_end - RT ln(L_lin) )

- `dG_any`: libthal's most stable structure of any kind.
- `dG_one_end`: best structure with a primer's 3' terminal base paired
  (libthal END1/END2); that primer can extend once.
- `L_lin` (`--dimer-lambda-linear`, >= 1, default 1) multiplies the bound
  fraction of 3'-anchored structures; at low occupancy this equals lowering dG
  by RT ln L_lin (about 1.5 kcal/mol for L_lin = 10 at 60 °C). With the default
  L_lin = 1, dG_eff equals dG_any.

Amplifiable dimers (both 3' ends paired, 3'-3') are handled by the hard 3'
rules below rather than by a weight. The dimer topology SVG marks exact 3'-3'
overlaps of at least `--dimer-forbid-3prime-match` nt, i.e. exactly the pairs that
rule forbids; with the rule at 0 no overlaps are detected. `--dimer-lambda-amplifiable`,
`--dimer-min-overlap` and `--dimer-overhang-tolerance` are retired: the flags and
saved keys warn and are ignored.

Self-dimers are scored in the dimer selection, not filtered per candidate. Each
candidate's self-dimer weight (the same weight and hard 3' rules as pair edges, worst
over the dimer window) is a loop edge on its graph node: it counts toward affected
primers, below-cutoff interactions, severity and forbidden 3' matches exactly like a
pair, so the search can trade a candidate's self-dimer against its pair interactions
and its template binding. A primer with a palindromic 3' end can prime itself and
amplify. Weights are exported to `<prefix>.pool<N>.kpartite.self-dimers.tsv`.
`--dimer-self-filter` (and the saved key `dimer_self_filter`) is retired: it warns
and is ignored.

`--dimer-forbid-3prime-match N` (default 3) and `--dimer-forbid-3prime-mismatch W`
(default 5) are hard sequence rules applied with either weight; 0 turns a rule off. A pair of
primers in the same pool is forbidden if the last k bases of one are the exact
reverse complement of the last k bases of the other for any k >= N, or with at
most one mismatch for any k >= W (that is, a k-nt 3'-3' overlap is allowed f(k)
mismatches before it is forbidden: none for N <= k < W, one for k >= W). A forbidden pair's
edge weight is -1e6 cal/mol, and every selection objective first minimizes the
number of forbidden pairs in the panel, before affected primers, binding or any
other criterion. The search is heuristic, so a forbidden pair remains only if no
rule-compliant combination was found; PDR expansion widens windows that still
contain one. A candidate that breaks a rule
with itself counts as a forbidden self pair. The final reports list any
forbidden pair left in the panel (only when no alternative was found), and the
dimer topology SVG outlines and labels forbidden pairs. These rules ignore
stability: a 3-nt match is usually too weak to matter thermodynamically, but it
is still excluded.

`--dimer-weight best-structure` (experimental, for ablations; formerly `any`)
weights each pair by libthal's most stable structure only, the behavior before
the topology weight. Saved `.args` files with `dimer_weight = any` load as
`best-structure` and therefore need `--experimental`.

Each term is the minimum over the dimer temperature window. Every objective and
cutoff uses dG_eff in place of dG_any, so `--dimer-bound-cutoff` applies to the
weighted fraction. 3'-3' structures with more mismatches than the rules allow
are weighted only through dG_one_end (L_lin). Pool-wide chaining by a third primer is not
scored. Energies are cached separately for each weight setting.

`--dimer-rounds` is retired: dimer refinement rounds were removed, and the flag
and the saved key `dimer_rounds` warn and are ignored. Main selection uses
`--dimer-iterations` proposals per restart (default 5000). To reproduce the former main-search budget,
explicitly request `--dimer-restarts 4000`.

For `--dimer-final-objective min-max` (or `--dimer-objectives min-max`), expansion targets
both endpoints of every exactly tied worst selected interaction in each pool,
then retries min-max. Each accepted pass recomputes these targets. Acceptance
requires valid layout, no worse worst energy in either pool, and strictly higher
(less negative) worst energy in at least one pool. A zero cutoff-affected count
does not stop this mode. The existing `--pdr-expansion-rounds` limit and
`--pdr-expansion-bases` budget apply. Round audits include the selected objective
and worst energies (cal/mol); per-pass audits list bottleneck target sides.

## Experimental settings

Settings outside the standard method are rejected unless `--experimental` is
given: the precomputed site-risk mode (`-a`), the fixed layout, the
`primer-coverage` and `primer-binding` PDR objectives with `--pdr-top-primers`,
`--pdr-min-candidates`, `--pdr-max-score`/`--pdr-min-score`, single off-target
mode, `--off-target-seed-length`, `--off-target-max-adjacent-mismatches`,
`--off-target-chunk-size`/`--off-target-block-size`, every dimer objective other
than `min-affected-primers` (with
`--dimer-final-objective`, `--dimer-bad-percent`), `--dimer-start-prefix`, and the
cutoff-landscape options (`--dimer-landscape-*`). The
`pair-binding` and `coverage` PDR objectives are standard; `site-variation` is
experimental.

A setting counts as used when its final value differs from its default, so
saved configurations are judged by content: rerunning a file that lists default
values needs no switch. The check runs after parsing, so `--experimental` may
appear anywhere, and nothing is saved when a run is rejected. Accepted runs
report `Experimental : ON -- <settings>` in the run log and save
`experimental = 1`; a configuration written before this switch existed that
uses experimental settings needs `--experimental` on the command line.

```bash
./bin/dpro -i alignment.fasta -o results/ablation --experimental \
  --dimer-objectives min-max
```

## Saved configurations and compatibility

Each parsed run writes effective settings to `<prefix>.args`. Files contain
`key = value` lines whose keys are the long option names with underscores, for
example `amplicon_min_length`, `dimer_objectives` and `off_target_dg_cutoff`
(`-i`, `-o`, `-r` and `-a` save as `input_file`, `output_file`, `ref_file` and
`rate_file`). Older keys still load; see [Renamed options](#renamed-options).
Values use the rest of the line, supporting paths with spaces; `#` begins a
comment. Settings apply in command-line order; later values win, including dimer
objectives, final objective and cutoff.

```bash
./bin/dpro --args results/my-panel/final.args \
  -o results/my-panel/repeat --seed 123
```

A separately supplied selection or cutoff stays in effect until overridden;
changing objectives does not silently discard incompatible settings. Omit
`dimer_dg_cutoff` from configurations for non-cutoff comparison objectives.

`--candidate-min-return` replaces `--p3-num-return`; the latter remains a
deprecated alias with a warning. Existing `num_return` config keys still load as
`candidate_min_return`.
It does not control Primer3 enumeration.

`--p3-weighted-keep-percent` is removed. Its legacy config key,
`p3_weighted_keep_percent`, warns and is ignored; new saved files omit it.

`--pair-keep-percent` and `--pair-min-return` are retired. The percentage was
taken over all candidate pairs, including those below the relative floor, so
the number kept depended on how many poor candidates Primer3 returned. Every
pair passing `--pair-min-relative-bound` is now kept; `--pair-max-return N`
(default 0, no cap) is an optional safety cap for very large PDRs. The flags and
the saved keys `pair_keep_percent`/`pair_min_return` warn and are ignored.
Other unknown options and keys remain errors, including removed panel-repair
keys. See the [decision record](../OPTION_DECISIONS.md) and
[option review](../OPTION_REVIEW.md).
