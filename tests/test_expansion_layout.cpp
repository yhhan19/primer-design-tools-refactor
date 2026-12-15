#include "pipeline.hpp"
#include "pdr_layout.hpp"

PrimerResult amp(int start, int end, int pool, int segment = 0) {
    PrimerResult p;
    p.left.start = start; p.left.length = 20;
    p.right.start = end - 20; p.right.length = 20;
    p.pool = pool; p.segment_id = segment;
    return p;
}

int main() {
    const std::vector<PDRLayoutWindow> source{
        {0, 40, 380, 420}, {220, 260, 600, 640}, {440, 480, 820, 860}};
    auto valid = [](const auto& windows) { return pdr_layout_error(windows, 900, 80, 80).empty(); };
    assert(valid(source));
    assert(pdr_layout_error({{0, 40, 20, 60}}, 60, 80, 80).empty());
    // Overlapping generation windows within one amplicon were not forbidden by
    // the original search; actual primer-pair/product checks decide feasibility.
    auto windows = source;
    windows[1].left_start = 200;
    assert(!valid(windows)); // Before previous midpoint.
    windows = source; windows[1].left_end = 390;
    assert(!valid(windows)); // Breaks interleaving.
    windows = source; windows[0].right_end = 440;
    assert(!valid(windows)); // Beyond next midpoint.
    windows = source; windows[2].right_start = 800;
    assert(!valid(windows)); // Rear boundary.
    windows = source;
    expand_pdr_window(windows, 1, true, true, 20, 900, 80, 80);
    assert(expanded_pdr_layout_error(windows, 900, 80, 80).empty());
    assert(windows[1].left_start <= 220 && windows[1].left_end >= 260);
    assert(windows[1].right_start <= 600 && windows[1].right_end >= 640);
    assert(windows[1].left_start == 200 && windows[1].left_end == 280);
    assert(windows[1].right_start == 580 && windows[1].right_end == 660);
    assert(!valid(windows)); // Old midpoint inequalities are not expansion constraints.
    windows = source;
    expand_pdr_window(windows, 1, true, false, 20, 900, 80, 80);
    assert(windows[1].left_start == 200 && windows[1].left_end == 280);
    assert(windows[1].right_start == 600 && windows[1].right_end == 640); // Clear partner unchanged.
    windows = source;
    expand_pdr_window(windows, 0, true, false, 20, 900, 80, 80);
    assert(windows[0].left_start == 0 && windows[0].left_end == 60); // Target-clipped.
    windows = source;
    windows[2].left_start = 420;
    assert(expanded_pdr_layout_error(windows, 900, 80, 80).empty()); // Same-pool envelopes touch.
    expand_pdr_window(windows, 0, false, true, 20, 900, 80, 80);
    assert(windows[0].right_start == 360 && windows[0].right_end == 420); // Grow away from blocked pool boundary.
    windows[0].right_end = 421;
    assert(!expanded_pdr_layout_error(windows, 900, 80, 80).empty());
    // Check the envelope guarantee across all possible product boundaries.
    windows = source;
    expand_pdr_window(windows, 0, true, true, 20, 900, 80, 80);
    expand_pdr_window(windows, 1, true, true, 20, 900, 80, 80);
    expand_pdr_window(windows, 2, true, true, 20, 900, 80, 80);
    for (int end = windows[0].right_start; end <= windows[0].right_end; ++end)
        for (int start = windows[2].left_start; start < windows[2].left_end; ++start)
            assert(end <= start);
    windows = source; windows[0].right_start = 370; windows[0].right_end = 410;
    assert(valid(windows)); // Original overlap amount is not frozen.
    // Compare fixed-width geometry with the DP predecessor query inequalities.
    for (int pf = 0; pf <= 20; pf += 5)
        for (int pr = 70; pr <= 100; pr += 5)
            for (int f = 30; f <= 110; f += 5)
                for (int r = 110; r <= 130; r += 5) {
                    if (pr + 10 - pf > 100 || r + 10 - f < 30 || r + 10 - f > 100) continue;
                    const bool dp = pr >= f + 10 &&
                        pr <= (f + r + 10) / 2 - 10 && pf + pr <= 2 * f - 10;
                    const bool shared = pdr_layout_error({{pf, pf+10, pr, pr+10},
                        {f, f+10, r, r+10}}, 140, 20, 30).empty();
                    assert(dp == shared);
                }
    const std::vector<PrimerResult> before{amp(0, 400, 1), amp(300, 700, 2), amp(600, 1000, 1)};
    assert(expansion_layout_compatible(before, before));
    auto after = before;
    after[0] = amp(0, 410, 1);
    assert(expansion_layout_compatible(before, after));
    after[0] = amp(0, 390, 1); // Less overlap, but full span remains covered.
    assert(expansion_layout_compatible(before, after));
    after = before; after[0] = amp(0, 650, 1);
    assert(!expansion_layout_compatible(before, after)); // Same-pool overlap is forbidden.
    after = before; after[0] = amp(0, 600, 1);
    assert(expansion_layout_compatible(before, after)); // Touching products do not overlap.
    after = before; after[2] = amp(600, 990, 1); // Loses terminal coverage.
    assert(!expansion_layout_compatible(before, after));
    assert(expansion_layout_compatible(before, after,20));
    after = before; after[0]=amp(20,400,1);after[2]=amp(600,980,1);
    assert(expansion_layout_compatible(before,after,20)); // Inclusive terminal budget.
    after[0]=amp(21,400,1);
    assert(!expansion_layout_compatible(before,after,20));
    after=before;after[0]=amp(7,400,1);after[2]=amp(600,995,1);
    assert(expansion_layout_compatible(before,after,20));
    after = before; after[0].pool = 2;
    assert(!expansion_layout_compatible(before, after));
    after = before; after[1] = amp(0, 700, 2); // Ordering is not an extra acceptance requirement.
    assert(expansion_layout_compatible(before, after));
    after = before; after[1] = amp(450, 550, 2); // Creates internal uncovered bases.
    assert(!expansion_layout_compatible(before, after));
    assert(!expansion_layout_compatible(before, after,20)); // Interior gaps still forbidden.
    after=before;after[0]=amp(0,650,1);
    assert(!expansion_layout_compatible(before,after,20)); // Pool overlap still forbidden.
    std::cout << "PASS: initial midpoint geometry, independent PDR expansion, same-pool separation and coverage preservation\n";
}
