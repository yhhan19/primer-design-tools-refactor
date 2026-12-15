#include "src/thal.hpp"
#include <limits>

std::string reference_revcomp(const std::string& s) {
    std::string r(s.rbegin(), s.rend());
    for (char& c : r) {
        switch(c) { case 'A': c='T'; break; case 'T': c='A'; break;
                    case 'C': c='G'; break; case 'G': c='C'; break; }
    }
    return r;
}

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    Thal::init(argv[1], 50, 1.5, 0.6, 200, 37);
    const std::vector<std::pair<std::string, std::string>> cases = {
        {"ATGCGTACGATCGTACGATC", "ATGCGTACGATCGTACGATC"},
        {"AAAAAAAACCCCCCCC", "GGGGGGGGTTTTTTTT"},
        {"AAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCC"},
        {"ATGCGTACGATCGTACGATC", "GCATGCATGCAT"}
    };
    for (const auto& seqs : cases) {
        const auto& a = seqs.first;
        const auto& b = seqs.second;
        const auto binding_site = reference_revcomp(b);
        const double legacy = Thal::compute_dimer_dg(a,binding_site);
        const double single = Thal::compute_dimer_worst_dg(a,b,37,37);
        if (std::abs(legacy-single) > 1e-8) return 3;
        const double lo = Thal::compute_dimer_worst_dg(a,b,58,58);
        const double hi = Thal::compute_dimer_worst_dg(a,b,62,62);
        const double range = Thal::compute_dimer_worst_dg(a,b,58,62);
        if (std::abs(range-std::min(lo,hi)) > 1e-8) return 4;
        for (double t=58; t<=62; t+=0.25) {
            if (range > Thal::compute_dimer_worst_dg(a,b,t,t)+1e-8) return 5;
        }
        // The range path must not change off-target/legacy temperatures.
        if (std::abs(legacy-Thal::compute_dimer_dg(a,binding_site)) > 1e-8) return 6;
    }
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    for (auto bounds : std::vector<std::pair<double,double>>{
            {62,58}, {nan,62}, {58,inf}, {-273.15,62}}) {
        bool rejected = false;
        try { Thal::compute_dimer_worst_dg("AAAA", "AAAA", bounds.first, bounds.second); }
        catch (const std::invalid_argument&) { rejected = true; }
        if (!rejected) return 7;
    }
    // Exercise the same parallel calling pattern as graph construction.
    const double expected = Thal::compute_dimer_worst_dg(cases[0].first,cases[0].second,58,62);
    std::vector<std::future<double>> pending;
    for (int i=0; i<16; ++i) pending.push_back(std::async(std::launch::async, [&] {
        return Thal::compute_dimer_worst_dg(cases[0].first,cases[0].second,58,62);
    }));
    for (auto& r : pending) if (std::abs(r.get()-expected)>1e-8) return 8;
    std::cout << "PASS: legacy equality, endpoint/grid minimum, no shared mutation, invalid ranges, parallel calls\n";
}
