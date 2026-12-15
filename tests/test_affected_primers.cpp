#include "graph.hpp"
#include <cstdio>

int main(int argc, char** argv) {
    assert(argc == 2);
    struct Edge {
        std::size_t p, q;
        int deficit[2][2];
    };
    std::vector<Edge> edges;
    uint32_t state = 42;
    const std::string path = argv[1];
    {
        std::ofstream file(path);
        file << "8 2 112\n";
        for (int i = 0; i < 16; ++i) file << i << " 0\n";
        for (std::size_t p = 0; p < 8; ++p) {
            for (std::size_t q = p + 1; q < 8; ++q) {
                Edge edge{p, q, {}};
                for (std::size_t a = 0; a < 2; ++a) {
                    for (std::size_t b = 0; b < 2; ++b) {
                        state = state * 1664525u + 1013904223u;
                        const int deficit = ((state >> 16) % 100) < 30
                            ? 1 + ((state >> 8) % 2000) : 0;
                        edge.deficit[a][b] = deficit;
                        file << p * 2 + a << ' ' << q * 2 + b << ' '
                             << (deficit ? -3000 - deficit : 0) << '\n';
                    }
                }
                edges.push_back(edge);
            }
        }
    }
    KPartiteGraph graph(path);
    std::array<double, 3> best{9, 9, 1e9};
    for (unsigned mask = 0; mask < 256; ++mask) {
        std::vector<index_t> solution(8);
        for (unsigned p = 0; p < 8; ++p) solution[p] = (mask >> p) & 1;
        std::set<std::size_t> affected_primers, affected_amplicons;
        double severity = 0;
        std::size_t pairs = 0;
        for (const auto& edge : edges) {
            const auto deficit = edge.deficit[solution[edge.p]][solution[edge.q]];
            if (!deficit) continue;
            ++pairs;
            affected_primers.insert(edge.p);
            affected_primers.insert(edge.q);
            affected_amplicons.insert(edge.p / 2);
            affected_amplicons.insert(edge.q / 2);
            severity += deficit;
        }
        const auto metrics = graph.dimer_cutoff_metrics(solution, -3000);
        assert(metrics.affected_primers == affected_primers.size());
        assert(metrics.affected_amplicons == affected_amplicons.size());
        assert(metrics.below_cutoff == pairs && metrics.severity == severity);
        const std::array<double, 3> objective{
            static_cast<double>(affected_primers.size()),
            static_cast<double>(affected_amplicons.size()), severity};
        best = std::min(best, objective);
    }
    // This fixture distinguishes every priority. Amplicons-first selects
    // (6 primers, 3 amps, severity 3298). Ignoring the amplicon tie-breaker
    // selects (5 primers, 4 amps, severity 3603).
    assert((best == std::array<double, 3>{5, 3, 4852}));
    seed_random(42);
    double score;
    const auto selected = graph.solve_affected_primers_sa(100, 500, 1, 0.97, -3000, score);
    const auto result = graph.dimer_cutoff_metrics(selected, -3000);
    assert(result.affected_primers == 5 && score == -5);
    // Equal primer counts must tie even when severity and amplicons differ.
    std::vector<index_t> severe, mild;
    double high = -1, low = 1e30;
    for (unsigned mask = 0; mask < 256; ++mask) {
        std::vector<index_t> panel(8);
        for (unsigned p = 0; p < 8; ++p) panel[p] = (mask >> p) & 1;
        const auto m = graph.dimer_cutoff_metrics(panel, -3000);
        if (m.affected_primers != 5) continue;
        if (m.severity > high) { high = m.severity; severe = panel; }
        if (m.severity < low) { low = m.severity; mild = panel; }
    }
    assert(high > low);
    graph.set_search_seeds({severe, mild});
    assert(graph.solve_affected_primers_sa(1, 0, 1, .97, -3000, score) == severe);
    graph.set_search_seeds({});
    seed_random(42);
    const auto old = graph.solve_affected_amplicons_sa(100, 500, 1, 0.97, -3000, score);
    const auto old_result = graph.dimer_cutoff_metrics(old, -3000);
    assert(old_result.affected_primers == 6 && old_result.affected_amplicons == 3);
    assert(old_result.severity == 3298);
    std::remove(path.c_str());
    graph.enable_landscape({-5000, -3000, -1000});
    graph.enable_adaptive_landscape(-5000, -1000);
    std::vector<std::vector<index_t>> panels;
    for (unsigned mask = 0; mask < 256; ++mask) {
        std::vector<index_t> panel(8);
        for (unsigned p = 0; p < 8; ++p) panel[p] = (mask >> p) & 1;
        panels.push_back(panel);
    }
    graph.set_search_seeds(panels);
    graph.solve_affected_primers_sa(1, 0, 1, .97, -3000, score);
    graph.finalize_landscape();
    assert(graph.landscape().size() > 3);
    for (const auto& point : graph.landscape()) {
        std::size_t best_count = 9;
        for (const auto& panel : panels)
            best_count = std::min(best_count, graph.dimer_cutoff_metrics(panel, point.cutoff).affected_primers);
        assert(point.metrics.affected_primers == best_count);
    }
    graph.set_search_seeds(panels);
    graph.optimize_landscape(10, -5000, -1000, true, 2, 2, 42, -3000);
    assert(graph.landscape().size() == 10);
    double previous = -1e30;
    bool included_selection = false;
    for (const auto& point : graph.landscape()) {
        assert(point.cutoff > previous);
        previous = point.cutoff;
        if (point.cutoff == -3000) included_selection = true;
        std::size_t best_count = 9;
        for (const auto& panel : panels)
            best_count = std::min(best_count, graph.dimer_cutoff_metrics(panel, point.cutoff).affected_primers);
        assert(point.metrics.affected_primers == best_count);
        assert(point.raw_affected_primers == best_count);
    }
    assert(included_selection);
    graph.set_search_seeds(panels);
    graph.optimize_landscape(3, -5000, -1000, false, 2, 2, 42, -3000);
    assert(graph.landscape()[0].cutoff == -5000 && graph.landscape()[1].cutoff == -3000 &&
           graph.landscape()[2].cutoff == -1000);
    std::cout << "PASS: primer-only ties, exhaustive counts and per-cutoff adaptive/grid optimization\n";
}
