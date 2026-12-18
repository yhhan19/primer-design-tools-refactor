#pragma once
#include "design.hpp"

// The design pipeline, on a design whose segments hold the loaded alignments. The
// state is (W, f): PDR windows and per-window binding floors; candidates
// C(W, f) and the panel are derived from it (see design.hpp).
//   phase 0  the initial PDR layout W0 per target
//   phase 1  optimization on (W, f): iteration 0 builds C(W0) (candidate generation
//            in every window, off-target screening) and selects the first panel;
//            then, if args.expand_affected_pdrs, repair and binding moves change W
//            and f and reselect from C(W, f) (see run_moves()).
// With expansion off, phase 1 is iteration 0 alone: layout -> generate -> screen ->
// select. In landscape-only mode the selection writes landscapes and d.panel
// stays empty.
void optimize(Design& d);

// Phase 0 layout only (rate-file mode): the initial PDR layout per target.
void layout_only(Design& d);

// The greedy benchmark panel (--baseline greedy) in place of the optimizer.
void baseline_only(Design& d);
