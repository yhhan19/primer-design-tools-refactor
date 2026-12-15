# Estimated fraction bound between two sequences

`Thal::compute_fraction_bound` accepts two physical DNA sequences, each written
5' to 3'. Initialize `Thal` with the thermodynamic parameter directory and salt
conditions first. Lowercase DNA is accepted; ambiguous bases are rejected.

```cpp
#include "thal.hpp"

Thal::init("./primer3/src/primer3_config", 50, 1.5, 0.6, 200, 37);
auto binding = Thal::compute_fraction_bound(
    "AAAAAAAACCCCCCCC", "GGGGGGGGTTTTTTTT",
    60.0); // Celsius; both strand concentrations use init()'s 200 nM

double percent1 = 100 * binding.fraction1;
double percent2 = 100 * binding.fraction2;
double duplex_nM = binding.duplex_nM;
```

The pipeline passes `--dna` (default 200 nM; args-file key `dna`) into
`Thal::init`. The three-argument call uses that initialized value for both
strands, including a custom `--dna` value. It does not assume 200 nM internally.
Explicit concentrations can still override it for a particular calculation:

```cpp
auto binding = Thal::compute_fraction_bound(seqA, seqB, 60.0, 100.0, 200.0);
```

The result also reports `dg_cal_per_mol`, `has_structure`, and `homodimer`.
Fractions range from zero to one. A missing structure or absent strand gives
zero binding. A fraction for a strand at zero concentration is reported as zero
by convention. Inputs must be finite, concentrations nonnegative, and temperature
above absolute zero. An uninitialized thermodynamic engine raises an error.

For identical sequences, the function models one species forming homodimers.
Pass the same total species concentration twice; the values are not added.
Each dimer consumes two strands, so the bound fraction is twice the duplex
concentration divided by the total species concentration.

The function uses libthal's selected duplex structure and its salt-corrected
enthalpy/entropy to estimate association free energy at the requested temperature.
It solves mass action and strand conservation for an isolated two-state system,
assuming a 1 M standard state. It does not reuse Primer3's empirical `BOUND`
percentage formula. Total strand concentrations are supplied explicitly or
assumed equal to the initialized `--dna` value. That initialized concentration
also remains part of libthal's structure search settings.

Variant ranking uses `compute_target_fraction_bound` with the `--dna` value
and `--binding-temp` (default 60 C). This treats a primer and its target site as distinct species even
when a palindromic short target-site sequence equals the primer sequence.
The pair's score is the mean over MSA rows of the smaller primer bound fraction,
with zero contributions from unknown sites or rows failing terminal mismatch
limits. See [pair ranking](cli-reference.md#pair-ranking-and-retention).

This is a single-structure approximation: it excludes alternative structures,
hairpins, competing homo/heterodimers and other strands. Its thermodynamic
conventions need validation against an ensemble model or measurements before
treating the percentages as quantitative predictions. It does not predict
polymerase extension or PCR yield. The dimer optimization objective is unchanged;
variant ranking now uses this approximation instead of weighted mismatch burden.

`duplex_binding_from_dg` in `src/duplex_binding.hpp` exposes the equilibrium
calculation separately for a supplied standard association free energy.
