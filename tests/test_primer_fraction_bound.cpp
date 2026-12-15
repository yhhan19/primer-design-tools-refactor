#include "graph.hpp"
#include <cstdio>

int main(int argc, char** argv) {
    assert(argc == 2);
    const std::string path = argv[1];
    {
        std::ofstream file(path);
        file << "4 2 24\n";
        for (int i = 0; i < 8; ++i) file << i << " 0\n";
        for (int p = 0; p < 4; ++p) {
            for (int q = p + 1; q < 4; ++q) {
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        const bool both = a == 1 && b == 1;
                        double dg = 0;
                        if (p == 0 && q == 1) dg = both ? -3000 : -5000;
                        if (p == 2 && q == 3) dg = both ? -2000 : -4500;
                        if (p == 1 && q == 2) dg = both ? -2500 : -4000;
                        file << p * 2 + a << ' ' << q * 2 + b << ' ' << dg << '\n';
                    }
                }
            }
        }
    }
    KPartiteGraph graph(path);
    // Even with no proposals, every supplied seed must compete for the incumbent.
    const std::vector<index_t> good(4, 1), bad(4, 0);
    graph.enable_landscape({-5000, -3000, -2000});
    graph.set_search_seeds({bad, good});
    double seeded_score;
    auto seeded = graph.solve_affected_primers_sa(1, 0, 1, .99, -3000, seeded_score);
    assert(seeded == good);
    for (const auto& point : graph.landscape()) {
        assert(!point.solution.empty());
        const auto m = graph.dimer_cutoff_metrics(point.solution, point.cutoff);
        assert(m.affected_primers == point.metrics.affected_primers);
        assert(m.severity == point.metrics.severity);
    }
    bool invalid_seed = false;
    try { graph.set_search_seeds({{0}}); }
    catch (const std::invalid_argument&) { invalid_seed = true; }
    assert(invalid_seed);
    graph.set_search_seeds({});
    graph.enable_landscape({});
    std::vector<std::vector<double>> profiles;
    std::vector<double> best_bounds(4, -std::numeric_limits<double>::infinity());
    std::vector<double> cutoffs;
    for (unsigned mask = 0; mask < 16; ++mask) {
        std::vector<index_t> solution(4);
        for (unsigned p = 0; p < 4; ++p) solution[p] = (mask >> p) & 1;
        auto minima = graph.selected_primer_worst_dg(solution);
        profiles.push_back(minima);
        std::sort(minima.begin(), minima.end());
        for (std::size_t k = 0; k < 4; ++k) {
            const auto bound = graph.primer_fraction_bound_score(solution, k);
            assert(bound == minima[k]);
            assert(graph.dimer_cutoff_metrics(solution, bound).affected_primers <= k);
            const auto above = std::nextafter(bound, std::numeric_limits<double>::infinity());
            assert(graph.dimer_cutoff_metrics(solution, above).affected_primers > k);
            best_bounds[k] = std::max(best_bounds[k], bound);
            cutoffs.push_back(bound);
            cutoffs.push_back(above);
        }
        assert(graph.primer_fraction_bound_score(solution, 0) ==
               graph.rank_bottleneck_score(solution, 0));
        assert(graph.primer_fraction_bound_score(solution, 0) ==
               graph.primer_fraction_bound_score(solution, 1));
    }
    // Exact generalized-inverse identity, checked at every observed boundary
    // and immediately above it. This includes duplicated minima and strict <.
    for (const double cutoff : cutoffs) {
        std::size_t minimum_affected = 4;
        for (const auto& profile : profiles) {
            const auto count = std::count_if(profile.begin(), profile.end(),
                [&](double dg) { return dg < cutoff; });
            minimum_affected = std::min(minimum_affected, static_cast<std::size_t>(count));
        }
        for (std::size_t k = 0; k < 4; ++k)
            assert((minimum_affected <= k) == (best_bounds[k] >= cutoff));
    }
    for (std::size_t k = 0; k < 4; ++k) {
        seed_random(42);
        double bound;
        const auto solution = graph.solve_primer_fraction_bound_sa(30, 200, 1000, 0.95, k, bound);
        assert(bound == best_bounds[k]);
        assert(graph.primer_fraction_bound_score(solution, k) == bound);
        assert(graph.dimer_cutoff_metrics(solution, bound).affected_primers <= k);
    }
    bool rejected = false;
    try { graph.primer_fraction_bound_score({0, 0, 0, 0}, 4); }
    catch (const std::invalid_argument&) { rejected = true; }
    assert(rejected);
    const auto tiny_path = path + ".two";
    {
        std::ofstream file(tiny_path);
        file << "2 1 1\n0 0\n1 0\n0 1 -3000\n";
    }
    KPartiteGraph tiny(tiny_path);
    double tiny_bound;
    const auto tiny_solution = tiny.solve_primer_fraction_bound_sa(2, 10, 1000, 0.95, 1, tiny_bound);
    assert(tiny_bound == -3000);
    assert(tiny.dimer_cutoff_metrics(tiny_solution, tiny_bound).affected_primers == 0);
    std::remove(tiny_path.c_str());
    std::remove(path.c_str());
    std::cout << "PASS: exact cutoff/fraction inverse, ties, strict boundaries, all primer allowances and SA bounds\n";
}
