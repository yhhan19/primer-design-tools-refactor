// Fraction bound of primer/target duplexes with dpro's thermodynamic model.
//
//   bin/eval-binding [--temp 60] [--dna 6.67] [--mv 50] [--dv 1.5] [--dntp 0.6] < pairs.tsv
//
// stdin: one "primer<TAB>target" per line (both 5'->3'; target = the site strand the primer
// anneals to). stdout: "dg_cal_per_mol<TAB>fraction_bound" per line, from
// Thal::compute_target_fraction_bound (libthal duplex dG at --temp, two-state equilibrium
// at --dna nM each strand): the same function dpro uses for binding at MSA sites.
#include "thal.hpp"

#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <stdexcept>
#include <string>

int main(int argc, char** argv) {
    double temp = 60, dna = 6.67, mv = 50, dv = 1.5, dntp = 0.6;
    for (int i = 1; i < argc; ++i) {
        const std::string flag = argv[i];
        if (i + 1 >= argc) {
            std::cerr << "missing value for " << flag << '\n';
            return 2;
        }
        const double value = std::atof(argv[++i]);
        if (flag == "--temp") temp = value;
        else if (flag == "--dna") dna = value;
        else if (flag == "--mv") mv = value;
        else if (flag == "--dv") dv = value;
        else if (flag == "--dntp") dntp = value;
        else {
            std::cerr << "unknown option " << flag << '\n';
            return 2;
        }
    }
    Thal::init(std::string(PRIMER3_PATH) + "/src/primer3_config", mv, dv, dntp, dna, temp);
    std::string line;
    std::cout << std::setprecision(10);
    while (std::getline(std::cin, line)) {
        const auto tab = line.find('\t');
        if (tab == std::string::npos) {
            std::cerr << "bad line: " << line << '\n';
            return 2;
        }
        try {
            const auto r = Thal::compute_target_fraction_bound(line.substr(0, tab),
                                                               line.substr(tab + 1), temp, dna);
            std::cout << (r.has_structure ? r.dg_cal_per_mol : 0.0) << '\t' << r.fraction1 << '\n';
        } catch (const std::exception& e) {
            std::cerr << e.what() << ": " << line << '\n';
            return 2;
        }
    }
    return 0;
}
