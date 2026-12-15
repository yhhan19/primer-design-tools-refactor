#include "thal.hpp"
#include <cassert>
#include <limits>

int main(int argc, char** argv) {
    assert(argc == 2 || argc == 3);
    const double configured_concentration = argc == 3 ? std::stod(argv[2]) : 200.0;
    bool uninitialized = false;
    try { Thal::compute_fraction_bound("AAAACCCC", "GGGGTTTT", 60); }
    catch (const std::runtime_error&) { uninitialized = true; }
    assert(uninitialized);
    const double t = 60, rt = 1.9872 * (t + 273.15);
    // Fraction -> dG -> fraction round trip, including unequal concentrations.
    for (double x : {1e-9, 1e-6, 1e-3, 0.01, 0.5, 0.9, 0.999999}) {
        for (double c2 : {100.0, 200.0, 1000.0}) {
            const double dg_x = dg_for_fraction_bound(x, t, 100, c2);
            const double back = duplex_binding_from_dg(dg_x, t, 100, c2).fraction1;
            assert(std::abs(back - x) <= 1e-9 * x + 1e-15);
        }
    }
    // 0.1% bound at 58 C, 200 nM each is about -5606 cal/mol.
    assert(std::abs(dg_for_fraction_bound(0.001, 58, 200, 200) + 5606) < 1);
    for (double bad : {0.0, 1.0, -0.1, std::numeric_limits<double>::quiet_NaN()}) {
        bool rejected = false;
        try { dg_for_fraction_bound(bad, t, 200, 200); }
        catch (const std::invalid_argument&) { rejected = true; }
        assert(rejected);
    }
    const double dg = -rt * std::log(1e7); // Kd = 100 nM
    auto equal = duplex_binding_from_dg(dg, t, 100, 100);
    assert(std::abs(equal.fraction1 - (3-std::sqrt(5.0))/2) < 1e-14);
    auto unequal = duplex_binding_from_dg(dg, t, 100, 200);
    // Check mass balance and mass action against the independently known Kd.
    const double x = unequal.duplex_nM;
    assert(std::abs(100*x - (100-x)*(200-x)) < 1e-9);
    assert(std::abs(unequal.fraction1 - 2*unequal.fraction2) < 1e-14);
    auto swapped = duplex_binding_from_dg(dg, t, 200, 100);
    assert(swapped.fraction1 == unequal.fraction2);
    auto homo = duplex_binding_from_dg(dg, t, 100, 100, true);
    assert(std::abs(homo.fraction1 - 0.5) < 1e-14);
    assert(std::abs(homo.duplex_nM - 25) < 1e-12);
    for (bool homodimer : {false, true}) {
        auto strong = duplex_binding_from_dg(-1e300, t, 100, 100, homodimer);
        auto weak = duplex_binding_from_dg(1e300, t, 100, 100, homodimer);
        assert(strong.fraction1 == 1 && weak.fraction1 == 0);
        assert(duplex_binding_from_dg(dg, t, 0, 0, homodimer).duplex_nM == 0);
    }
    // Huge concentration ratios should not cause cancellation or overflow.
    auto dilute = duplex_binding_from_dg(-1e300, t, 1e-250, 1e250);
    assert(dilute.fraction1 == 1 && dilute.duplex_nM == 1e-250);
    Thal::init(argv[1], 50, 1.5, 0.6, configured_concentration, 37);
    const std::string a = "AAAAAAAACCCCCCCC", b = "GGGGGGGGTTTTTTTT";
    const auto defaults = Thal::compute_fraction_bound(a, b, t);
    const auto explicit_defaults = Thal::compute_fraction_bound(
        a, b, t, configured_concentration, configured_concentration);
    assert(defaults.fraction1 == explicit_defaults.fraction1);
    assert(defaults.fraction2 == explicit_defaults.fraction2);
    assert(defaults.duplex_nM == explicit_defaults.duplex_nM);
    const auto default_self = Thal::compute_fraction_bound("GCGCGCGC", "GCGCGCGC", t);
    const auto explicit_self = Thal::compute_fraction_bound("GCGCGCGC", "GCGCGCGC",
        t, configured_concentration, configured_concentration);
    assert(default_self.fraction1 == explicit_self.fraction1);
    assert(default_self.duplex_nM == explicit_self.duplex_nM);
    auto actual = Thal::compute_fraction_bound(a, b, t, 100, 200);
    assert(actual.has_structure && !actual.homodimer);
    assert(actual.fraction1 > 0 && actual.fraction1 <= 1);
    assert(std::abs(actual.dg_cal_per_mol -
        Thal::compute_dimer_worst_dg(a, b, t, t)) < 1e-9);
    auto lower = Thal::compute_fraction_bound("aaaaaaaacccccccc", b, t, 100, 200);
    assert(actual.fraction1 == lower.fraction1);
    auto no_structure = Thal::compute_fraction_bound("AAAAAAAA", "CCCCCCCC", t, 100, 200);
    assert(!no_structure.has_structure && no_structure.fraction1 == 0);
    auto absent = Thal::compute_fraction_bound(a, b, t, 0, 200);
    assert(absent.duplex_nM == 0 && absent.fraction1 == 0 && absent.fraction2 == 0);
    auto self = Thal::compute_fraction_bound("GCGCGCGC", "gcgcgcgc", t, 100, 100);
    assert(self.homodimer && self.has_structure);
    assert(self.duplex_nM <= 50 && self.fraction1 == self.fraction2);
    // A palindromic target site represents a distinct template species, not
    // an extra aliquot of primer undergoing self-dimerization.
    auto target = Thal::compute_target_fraction_bound("GCGCGCGC", "GCGCGCGC", t, 100);
    auto target_expected = duplex_binding_from_dg(target.dg_cal_per_mol, t, 100, 100);
    assert(!target.homodimer && target.has_structure);
    assert(target.fraction1 == target_expected.fraction1);
    const double nan = std::numeric_limits<double>::quiet_NaN();
    const double inf = std::numeric_limits<double>::infinity();
    int rejected = 0;
    auto invalid = [&](const std::string& s1, const std::string& s2,
                       double temp, double c1, double c2) {
        try { Thal::compute_fraction_bound(s1, s2, temp, c1, c2); }
        catch (const std::invalid_argument&) { ++rejected; }
    };
    invalid("", b, t, 100, 200);
    invalid("ACNT", b, t, 100, 200);
    invalid(a, b, -273.15, 100, 200);
    invalid(a, b, nan, 100, 200);
    invalid(a, b, t, -1, 200);
    invalid(a, b, t, 100, inf);
    invalid(a, a, t, 100, 200);
    assert(rejected == 7);
    // Input validation applies even when there is no structure.
    bool bad_energy = false;
    try { duplex_binding_from_dg(nan, t, 100, 200); }
    catch (const std::invalid_argument&) { bad_energy = true; }
    assert(bad_energy);

    // Synthetic sequences only: compare structure energies with binding under
    // matched conditions, then vary concentration without changing the energy.
    const std::string mixed = "ACGTTGCAAGTCGATGCTAC";
    const auto complement = revcomp(mixed);
    auto two_mismatches = complement;
    for (std::size_t i : {5u, 14u})
        two_mismatches[i] = two_mismatches[i] == 'A' ? 'C' : 'A';
    auto six_mismatches = complement;
    for (std::size_t i : {2u, 5u, 8u, 11u, 14u, 17u})
        six_mismatches[i] = six_mismatches[i] == 'A' ? 'C' : 'A';
    struct Pair { std::string name, a, b; };
    const std::string gc = "GCGGCCGCGGCCGCGGCCGA";
    const std::string at = "AAAATTTTAAAATTTTAAAA";
    const std::vector<Pair> pairs = {
        {"mixed_perfect", mixed, complement},
        {"mixed_two_substitutions", mixed, two_mismatches},
        {"mixed_six_substitutions", mixed, six_mismatches},
        {"partial_10bp", mixed, complement.substr(0,10)},
        {"gc_perfect", gc, revcomp(gc)},
        {"at_perfect", at, revcomp(at)},
        {"no_complement", "AAAAAAAAAAAAAAAAAAAA", "CCCCCCCCCCCCCCCCCCCC"},
        {"self_dimer", mixed, mixed}
    };
    std::cout << "case\tseq1\tseq2\ttemperature_C\tconc1_nM\tconc2_nM"
                 "\tdg_cal_per_mol\tbound1_percent\tbound2_percent\tduplex_nM"
                 "\thas_structure\thomodimer\n" << std::setprecision(12);
    auto compare = [&](const Pair& pair, double temp, double c1, double c2) {
        const auto r = Thal::compute_fraction_bound(pair.a, pair.b, temp, c1, c2);
        const auto energy = Thal::compute_dimer_worst_dg(pair.a, pair.b, temp, temp);
        assert(std::abs(r.dg_cal_per_mol-energy) < 1e-9);
        assert(r.fraction1 >= 0 && r.fraction1 <= 1);
        assert(r.fraction2 >= 0 && r.fraction2 <= 1);
        const double copies = r.homodimer ? 2 : 1;
        assert(std::abs(c1*r.fraction1-copies*r.duplex_nM) < 1e-9);
        assert(std::abs(c2*r.fraction2-copies*r.duplex_nM) < 1e-9);
        std::cout << pair.name << '\t' << pair.a << '\t' << pair.b << '\t'
                  << temp << '\t' << c1 << '\t' << c2 << '\t' << energy << '\t'
                  << 100*r.fraction1 << '\t' << 100*r.fraction2 << '\t'
                  << r.duplex_nM << '\t' << r.has_structure << '\t' << r.homodimer << '\n';
        return r;
    };
    for (double temp : {37.0, 60.0}) {
        std::vector<DuplexBindingResult> ranked;
        for (const auto& pair : pairs) {
            const auto r = compare(pair, temp, 200, 200);
            if (r.has_structure && !r.homodimer) ranked.push_back(r);
        }
        std::sort(ranked.begin(), ranked.end(), [](const auto& lhs, const auto& rhs) {
            return lhs.dg_cal_per_mol < rhs.dg_cal_per_mol;
        });
        for (std::size_t i=1; i<ranked.size(); ++i)
            assert(ranked[i-1].fraction1 >= ranked[i].fraction1);
    }
    double previous = -1;
    for (double concentration : {20.0, 200.0, 2000.0}) {
        const auto r = compare(pairs[0], 60, concentration, concentration);
        assert(r.fraction1 > previous);
        previous = r.fraction1;
    }
    compare(pairs[0], 60, 100, 200);
    std::cout << "# PASS: analytic equilibrium, mass balance, homodimers, extreme values, validation, sequence comparisons and energy/concentration ordering\n";
}
