#pragma once
#include "selection.hpp"
#include "utility.hpp"

// The optimizer's state is (W, f):
//   W  the PDR windows: segments[s].pdr_regions / pdr_region_lengths, one left/right
//      window pair per amplicon slot;
//   f  per-window binding floors on the joint bound fraction (floors[i]; empty or 0 =
//      no floor).
// Everything else is derived from it:
//   C(W, f) = candidates(d): the generated, screened pairs in W at or above f;
//   panel   = select(C(W, f)).
//
// windows: the candidate cache for W, one PrimerOutput per window, segment-major, in
//   layout order. A window's candidates only grow when W widens (appended), so
//   candidate indices stay valid across rounds; window i keeps its identity and pool.
// panel: the selected pair for each window, same order (empty before selection).
// seeds: every objective's last accepted solution, the warm start for selection.
// segments: targets (alignments, consensus template) and W.
// args: working settings; args.output_file is the active output prefix.
// One iteration of the optimization loop, for the console trace and loop table.
// One iteration of phase 1. Every iteration runs the same six steps on the state (W, f):
//   1. W: widen the blocking windows found by the previous iteration (none in iteration 0,
//      whose W is the layout W0);
//   2. C: refresh C(W, f);
//   3. select: a full-budget selection from C(W, f) when C changed since the last one;
//   4. f: once the panel is clean (conflicts come first), freeze the windows at their best
//      pair and raise the common level L of the others by bisection;
//   5. accept or undo: a widening must lower the conflicts or raise L, otherwise W, C, the
//      panel and f are restored and the widened windows are frozen;
//   6. next: find what blocks progress (the affected primers while the panel has conflicts,
//      otherwise the active windows in conflict one step above L) for step 1 of the next
//      iteration, or freeze them / stop.
// The loop ends when step 6 stops; a last iteration then reselects if C changed.
struct LoopStep {
    std::string move;       // unused label (kept for callers); the table has no move column
    std::string change;     // log-line text (composed from the steps if empty)
    std::string w_change;   // step 1
    std::string candidates; // step 2: |C(W, f)| (+ pairs added)
    std::string conflicts;  // step 3: forbidden / affected of the selected panel ("" = no selection)
    std::string binding;    // step 3: min / mean joint bound fraction of the selected panel
    std::string f_change;   // step 4 (if set, used as is)
    std::size_t at_best = 0;   // step 4: windows frozen at their best pair
    std::size_t active = 0;    // step 4: active windows during the bisection
    double level_from = -1;    // step 4: L before / after the bisection (-1: not run)
    double level_to = -1;
    int probes = 0;            // step 4: bisection probes
    std::string result;     // step 5
    std::string next;       // step 6
};

struct Design {
    Args args;
    std::vector<SegmentContext> segments;
    std::vector<PrimerOutput> windows;
    std::vector<double> floors;
    std::vector<PrimerResult> panel;
    SelectionSeeds seeds;
    std::vector<LoopStep> loop; // Trace of phase 1 iterations (reporting only).
};

// Record an iteration: append it to d.loop and print one "Iteration k [move]" line.
void log_loop_step(Design& d, LoopStep step);

// The loop table: one row per iteration, one column per step.
void print_loop_table(const Design& d);

// "F/A" and "min/mean" columns for a panel.
std::string conflicts_text(std::size_t forbidden, std::size_t affected);
std::string binding_text(double binding_min, double binding_mean);

// Candidate pool under per-window floors: window i keeps the pairs whose joint bound
// fraction is > 0 and >= floors[i]; oligos left without a pair are dropped (so
// candidate indices change; selections on it are warm-started by oligo identity).
std::vector<PrimerOutput> filter_floors(const std::vector<PrimerOutput>& pool,
                                        const std::vector<double>& floors);

// C(W, f). Without floors this is the candidate cache itself (same indices).
std::vector<PrimerOutput> candidates(const Design& d);
