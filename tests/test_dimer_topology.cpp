// Build: g++ -O2 -std=c++17 -I./primer3/src -pthread -DPRIMER3_PATH=\"./primer3\" \
//   tests/test_dimer_topology.cpp $(ls build/*.o | grep -v main.o) <primer3 objs> -o bin/test_dimer_topology
// Run:   bin/test_dimer_topology ./primer3/src/primer3_config
#include "src/thal.hpp"
#include <iostream>

#define CHECK(cond)                                                                 \
    do {                                                                            \
        if (!(cond)) {                                                              \
            std::cerr << "FAILED line " << __LINE__ << ": " #cond "\n";             \
            return 1;                                                               \
        }                                                                           \
    } while (0)

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    Thal::init(argv[1], 50, 1.5, 0.6, 200, 37);
    const double inf = std::numeric_limits<double>::infinity();
    const double lo = 37, hi = 60;
    const std::string two_a = "TTGATCCAAGTTCCGTCAG", two_b = "AGGTATTCATCCTGACG";
    const std::string one_a = "TTGATCCAAGTTCCGTCAG", one_b = "AGGCTGACGTTATTCATC";
    const std::string int_a = "ATTAGGCCGCGGCCTATTA", int_b = "TTATTCCGCGGCCAATTTA";

    // Off by default: unchanged legacy weight.
    const double legacy_two = Thal::compute_dimer_worst_dg(two_a, two_b, lo, hi);
    const double legacy_int = Thal::compute_dimer_worst_dg(int_a, int_b, lo, hi);

    // Default topology weight: lambda_linear = 1, so dG_eff equals dG_any.
    Thal::DimerTopologyWeight w;
    w.enabled = true;
    Thal::configure_dimer_topology(w);
    CHECK(w.lambda_linear == 1);

    // Two-sided: overlap detection follows the perfect-match rule, so it is off here.
    auto t = Thal::compute_dimer_topology_terms(two_a, two_b, lo, hi);
    std::cout << "two-sided any " << t.any << " one " << t.one_end << " both " << t.both_ends
              << " eff " << t.effective << " k " << t.overlap << "\n";
    CHECK(std::abs(t.any - legacy_two) < 1e-6);
    CHECK(t.overlap == 0 && t.both_ends == inf);
    CHECK(std::abs(t.effective - t.any) < 1e-6);
    CHECK(t.dominant != 2);
    CHECK(std::abs(Thal::compute_dimer_worst_dg(two_a, two_b, lo, hi) - legacy_two) < 1e-6);
    {
        // With the rule at 3 nt the 6-bp exact 3'-3' overlap is detected (reported), and
        // the effective weight is unchanged (the rule, not the weight, forbids it).
        Thal::DimerTopologyWeight detect = w;
        detect.forbid_perfect_3prime = 3;
        Thal::configure_dimer_topology(detect);
        t = Thal::compute_dimer_topology_terms(two_a, two_b, lo, hi);
        CHECK(t.overlap == 6 && std::isfinite(t.both_ends));
        CHECK(std::abs(t.effective - t.any) < 1e-6);
        // Symmetric in argument order.
        auto ts = Thal::compute_dimer_topology_terms(two_b, two_a, lo, hi);
        CHECK(ts.overlap == 6 && std::abs(ts.both_ends - t.both_ends) < 1e-6);
        // A threshold above the overlap length detects nothing.
        detect.forbid_perfect_3prime = 7;
        Thal::configure_dimer_topology(detect);
        CHECK(Thal::compute_dimer_topology_terms(two_a, two_b, lo, hi).overlap == 0);
        Thal::configure_dimer_topology(w);
    }

    // One-sided: no 3'-3' overlap; with lambda_linear = 1 the weight is dG_any.
    auto o = Thal::compute_dimer_topology_terms(one_a, one_b, lo, hi);
    std::cout << "one-sided any " << o.any << " one " << o.one_end << " both " << o.both_ends
              << " eff " << o.effective << "\n";
    CHECK(o.both_ends == inf && o.overlap == 0);
    CHECK(std::isfinite(o.one_end));
    CHECK(std::abs(o.effective - o.any) < 1e-6);

    // Internal-only: effective equals legacy any.
    auto n = Thal::compute_dimer_topology_terms(int_a, int_b, lo, hi);
    std::cout << "internal  any " << n.any << " one " << n.one_end << " both " << n.both_ends
              << " eff " << n.effective << "\n";
    CHECK(std::abs(n.effective - legacy_int) < 1e-6);

    // lambda_linear > 1 weights 3'-anchored structures: effective = min(any, one - RT ln L).
    w.lambda_linear = 10;
    Thal::configure_dimer_topology(w);
    o = Thal::compute_dimer_topology_terms(one_a, one_b, lo, hi);
    CHECK(o.effective < o.any && o.dominant == 1);
    n = Thal::compute_dimer_topology_terms(int_a, int_b, lo, hi);
    CHECK(std::abs(n.effective - legacy_int) < 1e-6);

    // Invalid settings rejected; disabling restores legacy weights.
    w.lambda_linear = 0.5;
    bool threw = false;
    try { Thal::configure_dimer_topology(w); } catch (const std::invalid_argument&) { threw = true; }
    CHECK(threw);
    Thal::configure_dimer_topology(Thal::DimerTopologyWeight{});
    CHECK(std::abs(Thal::compute_dimer_worst_dg(two_a, two_b, lo, hi) - legacy_two) < 1e-6);
    // Hard 3' rules: perfect 3'-3' match >= 3 nt; 3'-3' overlap >= 5 nt with <= 1 mismatch.
    Thal::DimerTopologyWeight rules;
    rules.enabled = true;
    rules.forbid_perfect_3prime = 3;
    rules.forbid_mismatch_window = 5;
    Thal::configure_dimer_topology(rules);
    CHECK(Thal::dimer_forbidden_reason(two_a, two_b).find("perfect 3'-3' match of 6 nt") !=
          std::string::npos);
    CHECK(Thal::compute_dimer_worst_dg(two_a, two_b, lo, hi) == kForbiddenDimerDg);
    // CGTCA vs revcomp(TGACC) = GGTCA: one mismatch in the terminal 5 nt, no perfect >= 3.
    const std::string mm_a = "TTTTTTTTCGTCA", mm_b = "AAAAAAAATGACC";
    std::cout << "mismatch rule: " << Thal::dimer_forbidden_reason(mm_a, mm_b) << "\n";
    CHECK(Thal::dimer_forbidden_reason(mm_a, mm_b).find("with 1 mismatch") != std::string::npos);
    // 6-nt overlap with one mismatch; every other overlap length has >= 2 (k = 5 has 4)
    // and no perfect overlap >= 3, so only the k >= 5 extension catches it.
    const std::string mm6_a = "CCCCCCCTTTGCG", mm6_b = "CCCCCCCCGCAGA";
    CHECK(Thal::dimer_forbidden_reason(mm6_a, mm6_b).find("overlap of 6 nt with 1 mismatch") !=
          std::string::npos);
    rules.forbid_mismatch_window = 0;
    Thal::configure_dimer_topology(rules);
    CHECK(Thal::dimer_forbidden_reason(mm_a, mm_b).empty());
    CHECK(Thal::compute_dimer_worst_dg(mm_a, mm_b, lo, hi) > kForbiddenDimerDg);
    // Rules off: nothing forbidden.
    Thal::configure_dimer_topology(Thal::DimerTopologyWeight{});
    CHECK(Thal::dimer_forbidden_reason(two_a, two_b).empty());
    CHECK(std::abs(Thal::compute_dimer_worst_dg(two_a, two_b, lo, hi) - legacy_two) < 1e-6);
    std::cout << "ok\n";
    return 0;
}
