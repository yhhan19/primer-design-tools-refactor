#pragma once
#include <array>
#include <map>
#include "utility.hpp"

// Each objective's selected candidate indices per pool (partition order: window i
// of the pool is partitions 2i (left) and 2i+1 (right)). Used as warm starts: valid
// for a later candidate set only if every window's oligo lists were extended by
// appending (as PDR expansion does).
struct SelectionSeeds {
    std::map<std::string, std::array<std::vector<index_t>, 2>> by_method;
    bool empty() const { return by_method.empty(); }
};

struct SelectionOutcome {
    std::vector<PrimerResult> panel; // One pair per window, in window order; empty if landscape-only.
    SelectionSeeds seeds;            // Every objective's solution, for warm starts.
};

// Dimer-aware selection of one candidate pair per window.
//
// Windows are split into two pools by alternating within each segment. For each pool
// a k-partite dimer graph is built and every objective in args.dimer_methods is
// optimized by simulated annealing (each from args.seed); the args.dimer_select
// objective (default: the first) gives the panel. Optional cutoff landscapes run
// after the objectives.
//
// Warm start: `warm_start` if given, else the files under args.dimer_start_prefix
// (if set), else none.
//
// Writes under `prefix`: .pool<N>.kpartite* graph exports, .pool<N>.<method>.primers.tsv,
// .pool<N>.dimer-methods.tsv, and landscape tables/SVGs when landscapes are on.
// Warm start for `windows` from a panel selected on another candidate set (for
// example before a filter changed the candidate indices). Each window keeps the
// panel's pair if that pair is still a candidate, else uses its highest-binding
// candidate pair. The same seed is given to every objective in args.dimer_methods.
SelectionSeeds seeds_from_panel(const std::vector<PrimerOutput>& windows,
                                const std::vector<PrimerResult>& panel, const Args& args);

SelectionOutcome select_panel(const std::vector<PrimerOutput>& windows, const Args& args,
                              const std::string& prefix,
                              const SelectionSeeds* warm_start = nullptr);
