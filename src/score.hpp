#pragma once
#include "utility.hpp"

// The objective that picks the panel: args.dimer_select, else the first of
// args.dimer_methods.
std::string selected_objective(const Args& args);

// Score of one pool of a panel under the selected objective, recomputed from the
// selected primers' dimer energies. Higher is better; compare lexicographically.
//   min-affected-primers:   (-forbidden 3' pairs, -affected primers)
//                            [+ (-dimer-load band, min binding, mean binding) if with_binding]
//   min-affected-amplicons: (-affected amplicons, -severity)
//   min-below-cutoff:       (-interactions below cutoff)
//   sum:                    (sum of dG)
//   min-max / top-k-bound:  (worst / rank-k dG)
// Used for acceptance and audit counts by the optimizer. The selection search
// (graph.cpp) optimizes the same terms internally on the candidate graph.
// Forbidden 3' pairs and affected primers (both pools), and the min/mean joint bound
// fraction of the selected pairs.
struct PanelState {
    std::size_t forbidden = 0, affected = 0;
    double binding_min = 0, binding_mean = 0;
};
PanelState panel_state(const std::vector<PrimerResult>& panel, const Args& args);

std::vector<double> score_pool(const std::vector<PrimerResult>& panel, const Args& args, int pool,
                               bool with_binding = false);
