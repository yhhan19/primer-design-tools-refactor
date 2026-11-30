# Output files and formats

[Quick start](../README.md)

## Outputs

Suffixes below are appended to `-o`. Some are conditional on modes and stages.

| Suffix | Contents |
| --- | --- |
| `.args`, `.log` | Effective configuration and complete run archive |
| `.<segment>.tmpl.fasta` | Consensus template |
| `.pdr` | PDR placement |
| `.segment<N>.pdr-objective.tsv` | Experimental individual- or joint-candidate PDR costs, best-N quality/component means, candidate counts and selected windows |
| `.segment<N>.pdr<M>.pairs.tsv` | Candidate pair details |
| `.segment<N>.pdr<M>.pair-msa.tsv` | Joint coverage, exact 3′ matching, joint bound fraction (0–1), binding conditions, ranks, retention and ranking reasons |
| `.offtarget-amplicons.tsv` | Predicted products from paired background screening |
| `.pool<N>.kpartite.{nodes,edges,meta,allowed_pairs}.tsv` | Graph exports and current allowed combinations |
| `.pool<N>.dimer-methods.tsv` | Objective comparisons |
| `.pool<N>.<method>.primers.tsv` | Selected oligos by objective; compatible warm-start exports |
| `.landscape.svg`, `.pool<N>.landscape.tsv` | Combined landscape and counts |
| `.bed` | Final primer locations, sequences, pools and dimer annotations |
| `.bad-dimers.tsv`, `.dimer-summary.tsv` | Below-cutoff interactions and per-pool totals |
| `.coverage.tsv`, `.coverage.svg` | Coverage audit and final-panel visualization |
| `.variation.tsv` | Positional variation report |

Hovering over either primer in `.coverage.svg` shows the selected pair's joint
coverage, exact 3-prime matching and joint bound fraction as percentages, plus
the binding temperature, concentration and number of alignment sequences.
These are pair-level variant-ranking metrics, not individual-primer or dimer
occupancies. An unscored pair is labeled `NOT_EVALUATED`.
The expansion comparison includes the same metrics in both panels' hover text,
using each panel's selected pair and saved scores. Original-panel scores come
from the before-expansion audit. Missing historical binding scores are labeled
`NOT_EVALUATED`; final-panel values are not substituted for initial values.
| `.expansion.tsv`, `.pdr-windows.tsv` | Expansion audit and explicit final windows |
| `.expansion-rounds.tsv` | Per-round status, affected counts and stopping reason |
| `.round<N>.*` | Individual expansion attempts when the requested limit exceeds 1 |
| `.before-expansion.*`, `.expanded.*` | Baseline and trial reports, where produced |
| `.expansion-comparison.svg` | Initial/final comparison with round-count history and primer-state tooltips; use `--all-rounds` for full trial tracks |

The `.bed` file is a custom 14-column BED-like table with zero-based,
end-exclusive coordinates on the alignment-derived template:

1. Segment name
2. Start
3. End
4. Primer name
5. Pool number (occupies the standard BED score column)
6. Strand
7. Template-oriented primer sequence
8. Dimer status
9. Below-cutoff partner count
10. Worst below-cutoff energy
11. Annotation cutoff
12. Comma-separated below-cutoff partner names
13. Worst energy with any other selected same-pool primer (cal/mol), independent of cutoff
14. Name of that worst partner

Reverse-strand sequences are in template orientation; reverse-complement them
for synthesis orientation. These extra columns are not the standard BED12
schema. Use TSV headers to interpret reports. Dimer labels use the configured
cutoff, or −3000 cal/mol for non-cutoff objectives.

The SVG variation track uses red intensity
`1 - major_ACGT_count / total_alignment_sequences`, without rescaling. Gaps,
ambiguous calls and absent positions stay in the denominator but cannot be the
major base. This is equivalent to `1 - (1-variation_rate)*(1-missing_rate)`.
Thus equal A/C/G/T gives intensity 0.75, while all missing gives intensity 1.
Fully missing columns are red; missing calls include alignment gaps, ambiguous
bases and absent positions. Hover text and `.variation.tsv` keep base variation
and missing fraction separate. This is a plotting change, not an optimization
score change. Expansion comparisons use the same colors, including older input
SVGs. Existing plots can be recolored without rerunning design:

```bash
python scripts/svg_variation.py results/panel.coverage.svg results/panel.expansion-comparison.svg
```

Primer arrows in coverage and expansion SVGs use a fixed three-colour
palette: light grey at −2000 cal/mol, violet at −3000 cal/mol (the default cutoff)
and ink (deep indigo) at −4000 cal/mol, interpolated between and clamped outside that
range. More negative worst energies are darker; unavailable scores are gray.
This worst interaction includes all other selected primers in the same pool,
evaluated over the configured dimer temperature range. The binding-score
reference temperature is separate. All panels share this scale. Hover text
reports exact ΔG; links, affected-primer stars and underlines are omitted.
The original cutoff statuses/counts remain in BED/TSV reports.

For existing reports, recover missing above-cutoff energies from saved weighted
graphs and recolor coverage without rerunning design:

```bash
python3 scripts/svg_dimer.py results/panel results/panel.before-expansion
python3 scripts/plot_pdr_expansion.py results/panel
```

Existing below-cutoff minima are usable directly. When old clear-primer scores
cannot be recovered from a graph or saved SVG metadata, they remain gray.
