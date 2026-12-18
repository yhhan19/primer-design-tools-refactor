#pragma once
#include "utility.hpp"

// Initial primer-design regions for one target: the PDR optimizer's layout, stored
// in seg.pdr_regions (left/right window starts per amplicon). Writes
// <prefix>.segment<S>.pdr-objective.tsv and <prefix>.pdr.
void initial_layout(SegmentContext& seg, std::size_t segment_id, const Args& args);

// Non-optimized benchmark panel (--baseline greedy): a port of
// benchmark/naive_panel.py's greedy walk. Walks each consensus template taking
// Primer3's top pair at each step (same Primer3, salt and size settings as the
// design); uses no variation, binding filter, dimer step or expansion. Pair-MSA
// binding is computed for the reports only. Writes <prefix>.failed.tsv for
// uncovered spans.
std::vector<PrimerResult> greedy_baseline_panel(const std::vector<SegmentContext>& segments,
                                                const Args& args);
