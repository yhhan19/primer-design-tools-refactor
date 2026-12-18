# Δ-PRO: methods and results

Dec 17, 2026 · YH

## Methods

**Design.** State (W, f): PDR windows W and a binding floor per window f; the panel is one primer pair per window from the candidates C(W, f), in two alternating pools.

- Phase 0 (layout): Primer3 oligos on the consensus, minus any oligo whose self-dimer breaks the hard 3' rules (such a primer can never be in a clean panel), profiled against all aligned genomes; bisection over a cost threshold picks the window chain with the lowest loss (window cost 1 - Q, Q = mean quality of its best 5 pairs).
- Phase 1 (loop, same six steps every iteration, iteration 0 from W0, f = 0):
  1. widen the windows that blocked progress (up to 20 bp per edge);
  2. refresh C(W, f) (self-dimer-forbidden oligos dropped; joint binding at least 0.5 x the window's best; a site with a mismatch in the 3'-terminal 5 nt binds 0);
  3. select by simulated annealing per pool when C changed (fewest forbidden 3' pairs, then fewest affected primers, dimer load, binding);
  4. once the panel is clean, freeze windows at their best pair and bisect the common floor level L of the others;
  5. keep a widening only if it lowers conflicts or raises L, otherwise undo and freeze those windows;
  6. find the next blockers (affected primers, or windows conflicting one step above L); stop when all windows are frozen.

**Settings (run v4).** Amplicons 380-420 bp; primers 18-25 nt, Tm 57-63 C, GC 40-60%; binding at 60 C; 6.67 nM per primer (200 nM per pool over ~30 primers); 50 mM Na+, 1.5 mM Mg2+, 0.6 mM dNTP; dimer cutoff 0.01% bound (-6.3 kcal/mol at 6.67 nM); 400 restarts x 5000 proposals; up to 5 repair and 3 binding widenings.

**Panels.** DENV1-4, one per serotype, designed on held-out corpora (lab genomes removed: KM204119, KM204118, KU050695; DENV4's two lab genomes were not in the corpus). Evaluated on 7 lab genomes.

**Comparators** (same held-out corpora):

- Olivar v1.3.3: `olivar build -m` on the held-out MSA; `olivar tiling --min-amp-len 380 --max-amp-len 420 --temperature 60 --salinity 0.164 --dg-max -13.38 --min-gc 0.40 --max-gc 0.60 --max-len 25 --check-var --seed 1` (salt = Na+-equivalent of the buffer; dG = binding dG at 60 C of a primer with Tm 60 C at 6.67 nM).
- Greedy: `dpro --baseline greedy` (Primer3 top pair per step on the consensus).
- Random: one allowed pair per final Δ-PRO window, 20 draws.
- Top-binding: strongest-binding pair per final Δ-PRO window, dimers ignored (reference only).

**Evaluation** (per primer: best-matching site on each lab genome).

- Binding: fraction of primer bound at its site, 60 C, libthal duplex dG, two-state equilibrium; 0 if any mismatch in the 3'-terminal 5 nt. Each panel's primers share 200 nM per pool (Δ-PRO 5.7-6.1 nM, Olivar 4.8-5.0 nM, greedy 5.9-6.5 nM per primer). Joint bound of an amplicon = min(left, right); 0 if the product is outside 350-450 bp.
- Coverage: fraction of each genome's target region (the widest extent of all panels' inserts, the same for every panel) covered by the inserts of amplicons predicted to amplify, for a binding rule (joint bound >= T) and a mismatch rule (clean 3' end and at most K mismatches per primer).
- Mismatch check: FAIL if any mismatch in the 3'-terminal 5 nt, more than 2 mismatches in a primer, or product outside 350-450 bp.
- Dimers: every same-pool primer pair (self pairs included) scored with primer3-py at the panel's per-primer concentration; Primer3's default limits (3'-anchored Tm and any-structure Tm above 47 C), primers above 0.01% bound at 58 C (plain duplex dG), and Δ-PRO's hard 3' rule (perfect 3'-3' match of >= 3 nt, or 3'-3' overlap of >= 5 nt with <= 1 mismatch).

## Results

All four Δ-PRO panels are clean (0 forbidden pairs, 0 affected primers; 33-35 amplicons).

**Predicted coverage**, mean over 7 genomes (%):

| Amplifies if | Δ-PRO | Olivar | Greedy | Random (mean) | Top-binding |
| --- | --- | --- | --- | --- | --- |
| joint bound >= 0.01 | **75.1** | 65.7 | 46.2 | 68.8 | 81.2 |
| joint bound >= 0.05 | **66.4** | 49.7 | 37.8 | 58.7 | 71.3 |
| joint bound >= 0.1 | **61.7** | 38.1 | 27.1 | 51.8 | 67.4 |
| joint bound >= 0.3 | **44.9** | 19.6 | 14.3 | 34.7 | 54.8 |
| clean 3', 0 mismatches | 29.5 | **31.1** | 17.2 | 29.8 | 34.6 |
| clean 3', <= 1 mismatch | 66.2 | **73.4** | 45.9 | 66.0 | 71.9 |
| clean 3', <= 2 mismatches | 79.4 | **87.1** | 62.6 | 77.0 | 85.5 |
| gaps / longest gap at bound >= 0.1 | 9.3 / 1086 bp | 9.9 / 2145 bp | 5.7 / 3122 bp | 8.9 / 1529 bp | 8.6 / 978 bp |

**Coverage per genome** (%), joint bound >= 0.1 / clean 3' with <= 1 mismatch:

| Lab genome | Δ-PRO | Olivar | Greedy | Random (mean) | Top-binding |
| --- | --- | --- | --- | --- | --- |
| DENV1 MN577472 | 43 / 46 | 25 / 59 | 7 / 20 | 39 / 51 | 49 / 55 |
| DENV1 KT279761 | 48 / 57 | 27 / 53 | 17 / 40 | 41 / 54 | 53 / 62 |
| DENV1 KM204119 | 65 / 74 | 44 / 88 | 44 / 64 | 62 / 75 | 68 / 74 |
| DENV2 KM204118 | 69 / 67 | 35 / 71 | 45 / 62 | 44 / 66 | 77 / 82 |
| DENV3 KU050695 | 80 / 82 | 43 / 86 | 32 / 55 | 60 / 79 | 84 / 84 |
| DENV4 KR011349 | 68 / 74 | 41 / 78 | 30 / 50 | 66 / 75 | 76 / 78 |
| DENV4 MK514144 | 59 / 62 | 52 / 79 | 14 / 30 | 51 / 63 | 65 / 68 |

**Binding**, pooled over 7 genomes:

| Panel | Amplicons | Mean joint bound | Amplicons < 0.1 | Amplicons < 0.01 |
| --- | --- | --- | --- | --- |
| Δ-PRO | 234 | **0.278** | **41%** | **27%** |
| Olivar | 285 | 0.122 | 68% | 40% |
| Greedy | 223 | 0.099 | 74% | 55% |
| Random (mean) | 234 | 0.196 | 51% | 33% |
| Top-binding | 234 | 0.327 | 35% | 20% |

**Mismatch check**, pooled over 7 genomes:

| Panel | FAIL | FAIL rate |
| --- | --- | --- |
| Δ-PRO | 53 of 234 | 22.6% |
| Olivar | 40 of 285 | **14.0%** |
| Greedy | 85 of 223 | 38.1% |
| Random (mean) | 57.7 of 234 | 24.7% |
| Top-binding | 36 of 234 | 15.4% |

**Dimers**, all 4 panels per method (same-pool pairs, primer3-py):

| Panel | Primers | Pairs | 3'-end Tm > 47 C | Any Tm > 47 C | Primers > 0.01% bound | Δ-PRO 3' rule pairs | Worst dG (kcal/mol) | Max 3'-end Tm (C) |
| --- | --- | --- | --- | --- | --- | --- | --- | --- |
| Δ-PRO | 270 | 4697 | 0 | 0 | **0** | **0** | -6.3 | 25.1 |
| Olivar | 326 | 6809 | 0 | 0 | 3 | 341 | -6.2 | 31.4 |
| Greedy | 256 | 4232 | 0 | 0 | 5 | 271 | -7.5 | 25.2 |
| Random (mean) | 270 | 4697 | 0 | 0 | 4.5 | 209 | -7.1 | 28.5 |
| Top-binding | 270 | 4697 | 0 | 0 | 8 | 203 | -7.3 | 31.8 |

**Distributions** (pooled over DENV1-4; random over all 20 draws):

![Dimer dG tail](figures/eval-v4-dimer-dg.png)


![Dimer fraction bound](figures/eval-v4-dimer-bound.png)


![Primer-template binding on lab genomes](figures/eval-v4-binding.png)


![Primer-template coverage](eval-coverage-amp.png)