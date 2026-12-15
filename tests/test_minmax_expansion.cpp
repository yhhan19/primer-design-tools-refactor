#include "pipeline.hpp"
#include "thal.hpp"

PrimerResult pair(const std::string& left, const std::string& physical_right, std::size_t pool) {
    PrimerResult p;
    p.left.seq = left; p.right.seq = revcomp(physical_right); p.pool = pool;
    return p;
}

int main(int argc, char** argv) {
    assert(argc == 2);
    Thal::init(argv[1], 50, 1.5, 0.6, 200, 37);
    Args args; args.dimer_temp_min = 58; args.dimer_temp_max = 62;
    const std::string strong = "GCGCGCGCGCGCGCGCGCGC";
    // Two duplicate left primers create tied strongest cross-amplicon edges.
    // A lone amplicon in pool 2 must still target both endpoints independently.
    std::vector<PrimerResult> panel = {
        pair(strong, "AAAAAAAAAAAAAAAAAAAA", 1),
        pair(strong, "CCCCCCCCCCCCCCCCCCCC", 1),
        pair(strong, "AAAAAAAAAAAAAAAAAAAA", 1),
        pair("ACGTTGCAAGTCGATGCTAC", "GTAGCATCGACTTGCAACGT", 2)};
    const auto targets = minmax_expansion_targets(panel, args);
    assert(targets.size() == panel.size());
    assert(targets[0][0] && targets[1][0] && targets[2][0]);
    assert(!targets[0][1] && !targets[1][1] && !targets[2][1]);
    assert(targets[3][0] && targets[3][1]);
    // Independent exhaustive oracle: include every edge equal to the pool minimum.
    for (std::size_t pool : {1, 2}) {
        double worst = std::numeric_limits<double>::infinity();
        struct Edge { std::size_t i, side, j, other; double dg; };
        std::vector<Edge> edges;
        for (std::size_t i = 0; i < panel.size(); ++i) if (panel[i].pool == pool)
            for (std::size_t side = 0; side < 2; ++side)
                for (std::size_t j = i; j < panel.size(); ++j) if (panel[j].pool == pool)
                    for (std::size_t other = 0; other < 2; ++other) {
                        if (i == j && other <= side) continue;
                        const auto a = side ? revcomp(panel[i].right.seq) : panel[i].left.seq;
                        const auto b = other ? revcomp(panel[j].right.seq) : panel[j].left.seq;
                        const auto dg = Thal::compute_dimer_worst_dg(a, b, 58, 62);
                        worst = std::min(worst, dg); edges.push_back({i, side, j, other, dg});
                    }
        std::vector<std::array<bool, 2>> expected(panel.size(), {false, false});
        for (const auto& edge : edges) if (edge.dg == worst)
            expected[edge.i][edge.side] = expected[edge.j][edge.other] = true;
        for (std::size_t i = 0; i < panel.size(); ++i) if (panel[i].pool == pool)
            assert(targets[i] == expected[i]);
    }
    args.dimer_dg_cutoff = -1e9;
    assert(minmax_expansion_targets(panel, args) == targets);
    assert(minmax_expansion_targets({}, args).empty());
    panel.resize(3); // Empty pool 2 does not affect pool 1's bottlenecks.
    auto smaller = minmax_expansion_targets(panel, args);
    for (std::size_t i = 0; i < panel.size(); ++i) assert(smaller[i] == targets[i]);
}
