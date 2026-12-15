#include "thal.hpp"

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    Thal::init(argv[1], 50, 1.5, 0.6, 200, 37);

    struct Example {
        const char* name;
        std::string first;
        std::string second;
    };
    const std::string sequence = "GGGCGACCTGACGGTCCGCA";
    const std::vector<Example> examples = {
        {"identical", sequence, sequence},
        {"reverse complements", sequence, revcomp(sequence)},
        {"partial complement", sequence, "GATTACGTTTTTGCGGACCG"},
        {"self-complementary", "GCGCATGCGCATGCGCATGCGC", "GCGCATGCGCATGCGCATGCGC"}
    };
    constexpr double min_c = 58;
    constexpr double max_c = 62;
    constexpr double tolerance = 1e-8;
    std::map<std::string, bool> changed;

    std::cout << "stored_sequences\tpair\told_cal_per_mol\tnew_cal_per_mol\tnew_minus_old\n"
              << std::fixed << std::setprecision(2);
    for (const auto& example : examples) {
        for (const std::string sides : {"LL", "LR", "RR", "RL"}) {
            const auto first = sides[0] == 'R' ? revcomp(example.first) : example.first;
            const auto second = sides[1] == 'R' ? revcomp(example.second) : example.second;
            // The old graph passed both stored sequences to a helper that
            // reverse-complemented only its second argument before libthal.
            const double old_score = Thal::compute_dimer_worst_dg(
                example.first, revcomp(example.second), min_c, max_c);
            const double new_score = Thal::compute_dimer_worst_dg(first, second, min_c, max_c);
            const double delta = new_score - old_score;
            if (!std::isfinite(old_score) || !std::isfinite(new_score)) return 3;
            if (sides == "LR" && std::abs(delta) > tolerance) return 4;
            changed[sides] |= std::abs(delta) > tolerance;
            std::cout << example.name << '\t' << sides << '\t' << old_score << '\t'
                      << new_score << '\t' << delta << '\n';
        }
    }
    if (!changed["LL"] || !changed["RR"]) return 5;
}
