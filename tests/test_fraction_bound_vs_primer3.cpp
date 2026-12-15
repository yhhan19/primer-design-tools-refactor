// Side-by-side comparison of our duplex fraction bound with Primer3's
// oligotm() "bound", on identical inputs (primer + its perfect complement,
// same salts, same oligo concentration, same temperature).
//
// Columns are split so the two sources of disagreement can be read apart:
//   dG_p3     : free energy implied by Primer3's bound (oligotm NN stack)
//   dG_thal   : free energy of libthal's selected structure (what we use)
//   p3(C)     : Primer3 bound, PRIMER_DNA_CONC = C          (as Primer3 would run)
//   p3(2C)    : Primer3 bound, PRIMER_DNA_CONC = 2C         (midpoint-matched)
//   ours/p3dG : our mass-action formula fed Primer3's dG    (formula difference only)
//   ours      : Thal::compute_target_fraction_bound          (formula + energy)
//
// Usage: test_fraction_bound_vs_primer3 <primer3_config> [conc_nM]
// Writes a TSV table to stdout; asserts only properties that must hold.

#include "thal.hpp"
extern "C" {
#include "oligotm.h"
}
#include <cassert>
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

namespace {
constexpr double R = 1.9872;

double p3_bound(const std::string& s, double conc_nM, double mv, double dv, double dntp,
                double t) {
    const tm_ret r = oligotm(s.c_str(), conc_nM, mv, dv, dntp, 0, 0.6, 0, santalucia_auto,
                             santalucia, t);
    assert(r.bound != OLIGOTM_ERROR);
    return r.bound / 100.0;
}

double p3_tm(const std::string& s, double conc_nM, double mv, double dv, double dntp) {
    return oligotm(s.c_str(), conc_nM, mv, dv, dntp, 0, 0.6, 0, santalucia_auto, santalucia, 60)
        .Tm;
}

// Invert Primer3's x = 1/(1+sqrt(1/(K*C/4))) for dG (cal/mol, 1 M standard state).
double p3_implied_dg(double x, double conc_nM, double t) {
    const double ratio = x / (1 - x);
    const double k = 4.0 / (conc_nM * 1e-9) * ratio * ratio;
    return -R * (t + 273.15) * std::log(k);
}
} // namespace

int main(int argc, char** argv) {
    assert(argc == 2 || argc == 3);
    const double c = argc == 3 ? std::stod(argv[2]) : 200.0; // pipeline default dna_conc
    const double mv = 50.0, dv = 1.5, dntp = 0.6;              // pipeline defaults
    Thal::init(argv[1], mv, dv, dntp, c, 60.0);

    // Non-self-complementary primers. First 8 hand-picked, 18-26 nt, ~35-65% GC.
    const std::vector<std::string> primers = {
        "ACGTTGGAGCTGACCATGAC",   "TTGCAGATGAACCTGTCAGTGA", "GGCATCGTGCTCAAAGGTTC",
        "AAAGATGCTGAAGCAACAAGGTA", "CCAGCAGTGTCGTTCACCTG",  "ATTCATGTTGCAGGAGTCTTACAG",
        "GCGGTCAGGCAGCAGAAGAG",   "TGAACATCAAGAGAAAAGATGGAT",
        // Seeded random, 18-28 nt, ~30-70% GC, no homopolymer runs >= 4.
        "GCTCGACCTACCCGTCCG",       "TCTATTGTAATGTATAGT",        "ATACGTGTCTGGCACAAAG",
        "TCAAACATTGGAAAGGTCAT",     "AACGTCATGAACGCTGGACG",      "CGGACGGTCAGGGCGGCTTG",
        "AAGCAGGAGAATTTAGTACAC",    "AAAGCTAAGGAATGAACCCAG",     "TAGATCTAAAGTTGGCATTCAC",
        "TGCCCAATGGCAGTACCCTTAA",   "TATACCCGCGCTTGGGCGTGCTC",   "GGCCACTTCTAAGTGGGTTCACG",
        "AACTAAATGTGTGTTCAGGGCCAA", "AAGGCTATCCTGCCAGCTCCCTCC",  "GAGTCACTGGCTTAACATTGTAATC",
        "AGCCGGATCCGGGCGAAACATCGGT", "ATACCACGTTCGTGAATTTATATTAT",
        "CTCCAGCCTCGTTACTCTGGACCACT", "TAAGTCTACGATGTTATTTGGAGGGTA",
        "AGTATTCGGCTTTGGGATCGTATATTAA"};
    const std::vector<double> temps = {50, 55, 60, 65, 70};

    std::printf("# conc=%.0f nM each strand, mv=%.1f mM, dv=%.1f mM, dntp=%.1f mM\n", c, mv, dv,
                dntp);
    std::printf("primer\tlen\tTm_p3(C)\tT\tdG_p3\tdG_thal\tp3(C)\tp3(2C)\tours/p3dG\tours\n");

    double worst_formula_mid = 0, worst_dg = 0;
    for (const auto& p : primers) {
        const auto target = revcomp(p);
        const double tm = p3_tm(p, c, mv, dv, dntp);
        for (double t : temps) {
            const double x_c = p3_bound(p, c, mv, dv, dntp, t);
            const double x_2c = p3_bound(p, 2 * c, mv, dv, dntp, t);
            const auto ours = Thal::compute_target_fraction_bound(p, target, t, c);
            assert(ours.has_structure);
            const bool invertible = x_c > 1e-9 && x_c < 1 - 1e-9;
            const double dg_p3 = invertible ? p3_implied_dg(x_c, c, t) : NAN;
            const double ours_p3dg =
                invertible ? duplex_binding_from_dg(dg_p3, t, c, c).fraction1 : NAN;
            std::printf("%s\t%zu\t%.2f\t%.0f\t%.0f\t%.0f\t%.4f\t%.4f\t%.4f\t%.4f\n", p.c_str(),
                        p.size(), tm, t, dg_p3, ours.dg_cal_per_mol, x_c, x_2c, ours_p3dg,
                        ours.fraction1);
            if (invertible) {
                worst_dg = std::max(worst_dg, std::abs(dg_p3 - ours.dg_cal_per_mol));
                // Same dG: the two formulas must agree exactly at the 50% point
                // once Primer3's concentration is doubled.
                if (std::abs(x_2c - 0.5) < 0.02)
                    worst_formula_mid = std::max(worst_formula_mid, std::abs(ours_p3dg - x_2c));
            }
        }
    }

    // Analytic identity: the dG that puts Primer3(2C) at exactly 0.5
    // (K*(2C)/4 = 1) must put our equal-concentration formula at 0.5 too.
    for (double t : temps) {
        const double dg_mid = -R * (t + 273.15) * std::log(4.0 / (2 * c * 1e-9));
        assert(std::abs(duplex_binding_from_dg(dg_mid, t, c, c).fraction1 - 0.5) < 1e-9);
    }

    // Anchor check at the one point where Primer3's bound is exact by
    // construction: at T = Tm_p3(C), Primer3 gives 0.5. Primer3's DNA_nM is the
    // total strand concentration (C/4 term), i.e. each strand at C/2, so our
    // mass-action result at C/2 per strand must also be 0.5 there.
    std::printf("\n# anchor: T = Tm_p3(C), ours at C/2 per strand vs Primer3 = 0.5\n");
    std::printf("primer\tTm_p3\tp3_at_Tm\tours_at_Tm\n");
    double worst_anchor = 0;
    for (const auto& p : primers) {
        const double tm = p3_tm(p, c, mv, dv, dntp);
        const double x_p3 = p3_bound(p, c, mv, dv, dntp, tm);
        const double x_ours =
            Thal::compute_target_fraction_bound(p, revcomp(p), tm, c / 2).fraction1;
        std::printf("%s\t%.2f\t%.4f\t%.4f\n", p.c_str(), tm, x_p3, x_ours);
        assert(std::abs(x_p3 - 0.5) < 1e-6);
        worst_anchor = std::max(worst_anchor, std::abs(x_ours - 0.5));
    }
    // Residual (0.4913 for every primer) is initiation entropy: libthal uses
    // SantaLucia 2004 (-5.7 e.u. + AT-end penalty); oligotm santalucia_auto uses
    // 1998 per-end terminal init; for every end combination the 1998 total is
    // 0.1 e.u. higher. 0.1 e.u. * T ~= 34 cal/mol ~= 0.1 C in Tm.
    assert(worst_anchor < 0.01);

    std::printf("# max |ours_at_Tm - 0.5| = %.4f\n", worst_anchor);
    std::printf("# max |dG_p3 - dG_thal| = %.0f cal/mol\n", worst_dg);
    std::printf("# max |ours/p3dG - p3(2C)| near 50%% = %.4f\n", worst_formula_mid);
    return 0;
}
