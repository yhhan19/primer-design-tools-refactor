#pragma once
#include "design.hpp"

// The moves of phase 1, after its first iteration has built C(W0) and selected a
// panel. Moves change the state (W, f) and reselect from C(W, f):
//   repair moves: widen the PDRs of primers past the dimer cutoff (or the min-max
//     bottleneck), refresh candidates in the widened windows, reselect from the last
//     accepted panel; accept only if the score improves in one pool and worsens in
//     neither. Up to --pdr-expansion-rounds.
//   binding moves (min-affected-primers, once the panel is clean): progressive
//     filling of the per-window floors f; PDRs blocking the next level are widened,
//     then frozen. Up to --pdr-expansion-binding-rounds widenings.
// Writes the audits (.expansion.tsv, .expansion-rounds.tsv, .binding-search.tsv,
// .binding-floors.tsv), per-round outputs, and promotes the final files to the
// top-level prefix. Returns the step summary.
std::string run_moves(Design& d);

// Binding moves are configured: min-affected-primers objective and binding rounds > 0.
bool binding_phase_enabled(const Args& args);

bool expansion_layout_compatible(const std::vector<PrimerResult>& original,
                                 const std::vector<PrimerResult>& trial,
                                 std::size_t terminal_slack = 0);

// Append eligible expanded alternatives without re-filtering accepted candidates
// or changing their order/oligo indices when the best available score increases.
std::size_t append_expansion_pairs(PrimerOutput& output,
                                   const std::vector<PrimerResult>& alternatives, const Args& args);

// Endpoints of every tied worst selected interaction in each pool (left/right).
std::vector<std::array<bool, 2>> minmax_expansion_targets(const std::vector<PrimerResult>& panel,
                                                          const Args& args);
