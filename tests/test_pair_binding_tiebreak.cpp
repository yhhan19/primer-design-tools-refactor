// min-affected-primers: affected count first, then the selected pairs' template
// binding (minimum, then mean). Binding must never outweigh an affected primer.
#include "graph.hpp"
#include <cassert>

int main(int argc, char** argv) {
    assert(argc == 2);
    const std::string path = argv[1];
    {
        // K = 4 primers (two amplicons: primers 0,1 and 2,3), N = 2 candidates each.
        // Node id = primer * 2 + candidate. One strong dimer: primer 0 cand 1 x primer 2 cand 0.
        std::ofstream file(path);
        file << "4 2 24\n";
        for (int i = 0; i < 8; ++i) file << i << " 0\n";
        for (int p = 0; p < 4; ++p) {
            for (int q = p + 1; q < 4; ++q) {
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        const bool dimer = p == 0 && a == 1 && q == 2 && b == 0;
                        file << p * 2 + a << ' ' << q * 2 + b << ' ' << (dimer ? -5000 : 0) << '\n';
                    }
                }
            }
        }
    }
    const double cutoff = -3000;
    double score = 0;

    // 1. The best-binding pairs collide; the next best dimer-free combination wins.
    {
        KPartiteGraph graph(path);
        graph.set_pair_choices({{{0, 0}, {1, 1}, {0, 1}}, {{0, 0}, {1, 0}}},
                               {{0.5, 0.9, 0.7}, {0.8, 0.3}});
        const auto best = graph.solve_affected_primers_sa(50, 200, 1, 0.98, cutoff, score);
        assert(graph.dimer_cutoff_metrics(best, cutoff).affected_primers == 0);
        assert((best == std::vector<index_t>{0, 1, 0, 0}));
        const auto binding = graph.panel_pair_binding(best);
        assert(std::abs(binding[0] - 0.7) < 1e-12 && std::abs(binding[1] - 0.75) < 1e-12);
        // The colliding panel binds better but has two affected primers.
        const std::vector<index_t> colliding{1, 1, 0, 0};
        assert(graph.dimer_cutoff_metrics(colliding, cutoff).affected_primers == 2);
        assert(graph.panel_pair_binding(colliding)[0] > binding[0]);
    }
    // 2. Equal minima: the mean decides.
    {
        KPartiteGraph graph(path);
        graph.set_pair_choices({{{0, 0}, {1, 1}}, {{0, 0}, {1, 0}}}, {{0.4, 0.4}, {0.4, 0.9}});
        const auto best = graph.solve_affected_primers_sa(50, 200, 1, 0.98, cutoff, score);
        assert(graph.dimer_cutoff_metrics(best, cutoff).affected_primers == 0);
        assert(best[2] == 1 && best[3] == 0);
        assert(std::abs(graph.panel_pair_binding(best)[1] - 0.65) < 1e-12);
    }
    // 3. Unscored groups contribute nothing; no scores at all gives {0, 0}.
    {
        KPartiteGraph graph(path);
        graph.set_pair_choices({{{0, 0}, {1, 1}}, {{0, 0}, {1, 0}}}, {{}, {0.2, 0.6}});
        assert(std::abs(graph.panel_pair_binding({0, 0, 1, 0})[0] - 0.6) < 1e-12);
        graph.set_pair_choices({{{0, 0}, {1, 1}}, {{0, 0}, {1, 0}}}, {{}, {}});
        const auto none = graph.panel_pair_binding({0, 0, 0, 0});
        assert(none[0] == 0 && none[1] == 0);
    }
    // 4. Invalid inputs are rejected.
    {
        KPartiteGraph graph(path);
        auto rejects = [&](const std::vector<std::vector<std::pair<index_t, index_t>>>& choices,
                           const std::vector<std::vector<double>>& binding) {
            try {
                graph.set_pair_choices(choices, binding);
            } catch (const std::invalid_argument&) {
                return true;
            }
            return false;
        };
        assert(rejects({{{0, 0}}, {{0, 0}}}, {{0.5, 0.6}, {}}));      // not parallel
        assert(rejects({{{0, 0}}, {{0, 0}}}, {{1.5}, {}}));           // outside [0,1]
        assert(rejects({{{0, 2}}, {{0, 0}}}, {{}, {}}));              // missing candidate
        assert(rejects({{{0, 0}}}, {{}}));                            // one group per amplicon
    }
    std::cout << "PASS: binding breaks affected-primer ties (min, then mean) and never outweighs "
                 "an affected primer\n";
    return 0;
}
