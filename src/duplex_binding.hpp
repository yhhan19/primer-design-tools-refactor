#pragma once

#include <algorithm>
#include <cmath>
#include <stdexcept>

// Isolated, single-duplex equilibrium estimate, not a structural ensemble or
// a pool/PCR simulation. Fractions are in [0,1], concentrations in nM.
struct DuplexBindingResult {
    double fraction1 = 0;
    double fraction2 = 0;
    double duplex_nM = 0;
    double dg_cal_per_mol = 0;
    bool homodimer = false;
    bool has_structure = false;
};

// dg is a standard association free energy with a 1 M standard state.
// Heterodimer: Kd*x = (A0-x)*(B0-x).
// Homodimer: Kd*x = (C0-2*x)^2; c1 == c2 denotes ONE species at C0,
// not two aliquots to add together. No extra symmetry factor is applied here:
// any symmetry correction belongs to the supplied association free energy.
inline DuplexBindingResult duplex_binding_from_dg(double dg, double temperature_c, double c1_nM,
                                                  double c2_nM, bool homodimer = false) {
    if (!std::isfinite(dg) || !std::isfinite(temperature_c) || temperature_c <= -273.15 ||
        !std::isfinite(c1_nM) || !std::isfinite(c2_nM) || c1_nM < 0 || c2_nM < 0) {
        throw std::invalid_argument("Binding requires finite energy/temperature, T > -273.15 C, "
                                    "and nonnegative finite concentrations");
    }
    if (homodimer && c1_nM != c2_nM) {
        throw std::invalid_argument(
            "Identical strands represent one species: supply the same total concentration twice");
    }

    DuplexBindingResult result;
    result.dg_cal_per_mol = dg;
    result.homodimer = homodimer;
    result.has_structure = true;
    if (c1_nM == 0 || c2_nM == 0) {
        return result;
    }

    const double large = std::max(c1_nM, c2_nM);
    const double small = std::min(c1_nM, c2_nM);
    // log(Kd / large_concentration_M). Log space avoids overflow in K.
    const double log_q =
        (dg / 1.9872) / (temperature_c + 273.15) - (std::log(large) - std::log(1e9));
    double fraction_small;
    if (log_q > 350) {
        // Weak-binding limit; correction is below double precision here.
        fraction_small = (homodimer ? 2.0 : 1.0) * std::exp(-log_q);
    } else {
        const double q = std::exp(std::max(-350.0, log_q));
        if (homodimer) {
            fraction_small = 4.0 / (q + 4.0 + std::sqrt(q * q + 8.0 * q));
        } else {
            const double ratio = small / large;
            const double sum = 1.0 + ratio;
            // Rationalized smaller quadratic root avoids cancellation.
            fraction_small =
                2.0 / (sum + q + std::sqrt((1.0 - ratio) * (1.0 - ratio) + 2.0 * q * sum + q * q));
        }
    }
    fraction_small = std::clamp(fraction_small, 0.0, 1.0);
    if (homodimer) {
        result.fraction1 = result.fraction2 = fraction_small;
        result.duplex_nM = (c1_nM * 0.5) * fraction_small;
    } else {
        const double fraction_large = fraction_small * (small / large);
        result.fraction1 = c1_nM <= c2_nM ? fraction_small : fraction_large;
        result.fraction2 = c2_nM <= c1_nM ? fraction_small : fraction_large;
        result.duplex_nM = small * fraction_small;
    }
    return result;
}

// Inverse of duplex_binding_from_dg for a heterodimer: the standard association
// free energy (cal/mol, 1 M standard state) at which the limiting strand is
// `fraction` bound. The mapping is one-to-one: of the quadratic's two roots only
// one lies in [0, min(c1, c2)], and fraction bound strictly decreases with dG.
inline double dg_for_fraction_bound(double fraction, double temperature_c, double c1_nM,
                                    double c2_nM) {
    if (!std::isfinite(fraction) || fraction <= 0 || fraction >= 1 ||
        !std::isfinite(temperature_c) || temperature_c <= -273.15 || !std::isfinite(c1_nM) ||
        !std::isfinite(c2_nM) || c1_nM <= 0 || c2_nM <= 0) {
        throw std::invalid_argument("Fraction bound must be in (0,1), with finite T > -273.15 C "
                                    "and positive finite concentrations");
    }
    const double small = std::min(c1_nM, c2_nM) * 1e-9;
    const double large = std::max(c1_nM, c2_nM) * 1e-9;
    const double duplex = fraction * small;
    // K = [D] / ([A][B]) in 1/M; logs keep fractions near 0 or 1 accurate.
    const double log_k =
        std::log(duplex) - (std::log(small) + std::log1p(-fraction)) - std::log(large - duplex);
    return -1.9872 * (temperature_c + 273.15) * log_k;
}
