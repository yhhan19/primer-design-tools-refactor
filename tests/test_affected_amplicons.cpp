#include "graph.hpp"
#include <cstdio>

int main(int argc, char** argv) {
    assert(argc == 2);
    const std::string path = argv[1];
    {
        std::ofstream file(path);
        file << "6 2 60\n";
        for (int i = 0; i < 12; ++i) file << i << " 0\n";
        for (int p = 0; p < 6; ++p) {
            for (int q = p + 1; q < 6; ++q) {
                for (int a = 0; a < 2; ++a) {
                    for (int b = 0; b < 2; ++b) {
                        double weight = 0;
                        if (p == 0 && q == 1)
                            weight = b == 1 ? (a == 1 ? -4000 : -11000)
                                            : (a == 1 ? -12000 : -10000);
                        if (p == 0 && q == 2) weight = -3001;
                        if (p == 1 && q == 4 && a == 1) weight = -3001;
                        file << p * 2 + a << ' ' << q * 2 + b << ' ' << weight << '\n';
                    }
                }
            }
        }
    }
    KPartiteGraph graph(path);
    std::pair<std::size_t, double> optimum{6, std::numeric_limits<double>::infinity()};
    for (unsigned mask = 0; mask < 64; ++mask) {
        std::vector<index_t> solution(6);
        for (unsigned p = 0; p < 6; ++p) solution[p] = (mask >> p) & 1;
        const auto metrics = graph.dimer_cutoff_metrics(solution, -3000);
        const std::size_t extra_bad = solution[1];
        const double first_deficit = solution[1] == 1
            ? (solution[0] == 1 ? 1000 : 8000)
            : (solution[0] == 1 ? 9000 : 7000);
        assert(metrics.below_cutoff == 2 + extra_bad);
        assert(metrics.affected_amplicons == 2 + extra_bad);
        assert(metrics.severity == first_deficit + 1 + extra_bad);
        optimum = std::min(optimum, {metrics.affected_amplicons, metrics.severity});
    }
    // Fewer affected amplicons must win even when their total severity is higher.
    const auto concentrated = graph.dimer_cutoff_metrics({0, 0, 1, 1, 1, 1}, -3000);
    const auto dispersed = graph.dimer_cutoff_metrics({1, 1, 0, 0, 0, 0}, -3000);
    assert(concentrated.affected_amplicons < dispersed.affected_amplicons);
    assert(concentrated.severity > dispersed.severity);
    seed_random(42);
    double score;
    const auto selected = graph.solve_affected_amplicons_sa(30, 200, 1, 0.95, -3000, score);
    const auto metrics = graph.dimer_cutoff_metrics(selected, -3000);
    assert(std::make_pair(metrics.affected_amplicons, metrics.severity) == optimum);
    assert(score == -static_cast<double>(optimum.first));
    const auto equality = graph.dimer_cutoff_metrics({1, 1, 1, 1, 1, 1}, -4000);
    assert(equality.affected_amplicons == 0 && equality.severity == 0);
    std::remove(path.c_str());
    std::cout << "PASS: exhaustive affected-amplicon/severity scores, priority, SA optimum, strict cutoff\n";
}
