#pragma once
// Umbrella header for the design components and the optimizer. The stage classes
// (PDRStage, PrimerSelStage, OffTargetStage, DimerStage, PDRExpansionStage,
// GreedyBaselineStage) and PipelineContext were replaced by:
//   layout.hpp      initial_layout(), greedy_baseline_panel()
//   candidates.hpp  CandidateGenerator::generate()
//   screening.hpp   screen_off_target()
//   selection.hpp   select_panel()
//   score.hpp       score_pool()
//   expansion.hpp   run_expansion_phases() and expansion helpers
//   optimize.hpp    optimize(): phase 0 (layout), phase 1 (iteration 0 and moves)
//   design.hpp      Design, the optimizer state
#include "automaton.hpp"
#include "candidates.hpp"
#include "design.hpp"
#include "expansion.hpp"
#include "graph.hpp"
#include "layout.hpp"
#include "optimize.hpp"
#include "risk_optimizer.hpp"
#include "score.hpp"
#include "screening.hpp"
#include "selection.hpp"
#include "thermo.hpp"
