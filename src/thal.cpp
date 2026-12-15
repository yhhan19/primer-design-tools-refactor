#include "thal.hpp"

void Thal::init(const std::string& config_path, double mv, double dv, double dntp, double dna_conc,
                double T_anneal, double T_denature, double T_extend) {

    if (initialized_) {
        return;
    }

    if (thal_set_null_parameters(&tp_) != 0) {
        throw std::runtime_error("thal_set_null_parameters failed");
    }

    thal_results o{};
    if (thal_load_parameters(config_path.c_str(), &tp_, &o) != 0) {
        throw std::runtime_error(std::string("thal_load_parameters failed: ") + o.msg);
    }

    set_thal_oligo_default_args(&base_args_);
    base_args_.type = thal_any;
    base_args_.mv = mv;
    base_args_.dv = dv;
    base_args_.dntp = dntp;
    base_args_.dna_conc = dna_conc;
    base_args_.temp = T_anneal - (KELVIN_ZERO); // libthal uses Kelvin
    base_args_.dimer = 1;

    // Bump the scoring revision when libthal or the range-score algorithm
    // changes. Store actual loaded parameter contents, not just their path.
    std::ostringstream context;
    context << "dpro-libthal-range-v1"
#ifdef DPRO_DIMER_ENGINE_ID
            << '|' << DPRO_DIMER_ENGINE_ID
#else
            << "|custom-build|" << __DATE__ << '|' << __TIME__
#endif
            << std::setprecision(std::numeric_limits<double>::max_digits10) << '|'
            << base_args_.type << '|' << base_args_.maxLoop << '|' << mv << '|' << dv << '|' << dntp
            << '|' << dna_conc << '|' << base_args_.dimer;
    for (const char* parameter :
         {tp_.dangle_dh, tp_.dangle_ds, tp_.loops_dh, tp_.loops_ds, tp_.stack_dh, tp_.stack_ds,
          tp_.stackmm_dh, tp_.stackmm_ds, tp_.tetraloop_dh, tp_.tetraloop_ds, tp_.triloop_dh,
          tp_.triloop_ds, tp_.tstack_tm_inf_ds, tp_.tstack_dh, tp_.tstack2_dh, tp_.tstack2_ds}) {
        context << '|';
        if (!parameter) {
            context << "null";
            continue;
        }
        for (const unsigned char* c = reinterpret_cast<const unsigned char*>(parameter); *c; ++c) {
            context << std::hex << std::setw(2) << std::setfill('0') << unsigned(*c);
        }
    }
    dimer_cache_base_context_ = context.str();
    dimer_cache_context_ = dimer_cache_base_context_;
    topology_ = DimerTopologyWeight{};

    // Store salt and temperatures for SantaLucia path
    na_mM_ = mv;
    mg_mM_ = dv;
    dntp_mM_ = dntp;
    T_anneal_ = T_anneal;
    T_denature_ = T_denature;
    T_extend_ = T_extend;

    initialized_ = true;
}

double Thal::compute_dimer_dg(const std::string& s1, const std::string& s2) {
    if (!initialized_) {
        throw std::runtime_error("Thal not initialized. Call Thal::init()");
    }

    thal_results r{};

    // std::lock_guard<std::mutex> lk(call_mutex_);

    thal((const unsigned char*)s1.c_str(), (const unsigned char*)revcomp(s2).c_str(), &base_args_,
         THL_FAST, &r);

    if (r.temp == THAL_ERROR_SCORE) {
        throw std::runtime_error(std::string("thal error: ") + r.msg);
    }

    return r.dg;
}

void Thal::validate_dimer_range(double min_c, double max_c) {
    if (!std::isfinite(min_c) || !std::isfinite(max_c) || min_c <= KELVIN_ZERO ||
        max_c <= KELVIN_ZERO || min_c > max_c) {
        throw std::invalid_argument(
            "Dimer temperatures must be finite, above absolute zero, and min <= max");
    }
}

double Thal::compute_dimer_worst_dg(const std::string& s1, const std::string& s2, double min_c,
                                    double max_c) {
    validate_dimer_range(min_c, max_c);
    if (!initialized_) {
        throw std::runtime_error("Thal not initialized. Call Thal::init()");
    }
    if (!dimer_cache_) {
        return calculate_dimer_worst_dg(s1, s2, min_c, max_c);
    }
    return dimer_cache_->get(s1, s2, min_c, max_c,
                             [&] { return calculate_dimer_worst_dg(s1, s2, min_c, max_c); });
}

void Thal::configure_dimer_cache(const std::string& directory) {
    if (!initialized_) {
        throw std::runtime_error("Thal not initialized. Call Thal::init()");
    }
    if (directory == "off") {
        flush_dimer_cache();
        dimer_cache_.reset();
        dimer_cache_directory_.clear();
        return;
    }
    const auto path = fs::absolute(directory).lexically_normal().string();
    if (dimer_cache_ && path == dimer_cache_directory_) {
        return;
    }
    flush_dimer_cache();
    auto cache = std::make_shared<DimerInteractionCache>(dimer_cache_context_, path);
    dimer_cache_ = std::move(cache);
    dimer_cache_directory_ = path;
}

void Thal::flush_dimer_cache() {
    if (dimer_cache_) {
        dimer_cache_->flush();
    }
}

DimerInteractionCache::Stats Thal::dimer_cache_stats() {
    return dimer_cache_ ? dimer_cache_->stats() : DimerInteractionCache::Stats{};
}

double Thal::calculate_dimer_worst_dg(const std::string& s1, const std::string& s2, double min_c,
                                      double max_c) {
    validate_dimer_range(min_c, max_c);
    if ((topology_.forbid_perfect_3prime || topology_.forbid_mismatch_window) &&
        !dimer_forbidden_reason(s1, s2).empty()) {
        return kForbiddenDimerDg;
    }
    if (topology_.enabled) {
        return compute_dimer_topology_terms(s1, s2, min_c, max_c).effective;
    }
    const auto r = calculate_dimer_thermodynamics(s1, s2, min_c);
    // Fixed-structure endpoint score; keep existing no-structure zero behavior.
    const double dg_min = r.dh - (min_c - KELVIN_ZERO) * r.ds;
    const double dg_max = r.dh - (max_c - KELVIN_ZERO) * r.ds;
    return std::min(dg_min, dg_max);
}

thal_results Thal::calculate_dimer_thermodynamics(const std::string& s1, const std::string& s2,
                                                  double temperature_c, thal_alignment_type type) {
    if (!initialized_) {
        throw std::runtime_error("Thal not initialized. Call Thal::init()");
    }
    auto args = base_args_; // Never mutate shared thermodynamic arguments.
    args.type = type;
    args.temp = temperature_c - KELVIN_ZERO;
    thal_results r{};
    thal((const unsigned char*)s1.c_str(), (const unsigned char*)s2.c_str(), &args, THL_FAST, &r);
    if (r.temp == THAL_ERROR_SCORE) {
        throw std::runtime_error(std::string("thal error: ") + r.msg);
    }
    if (!std::isfinite(r.dh) || !std::isfinite(r.ds)) {
        throw std::runtime_error("Non-finite dimer thermodynamics");
    }
    // Salt-corrected dS in cal/(mol K), dH in cal/mol. libthal searches at
    // its fixed reference temperature; changing args.temp evaluates the
    // selected structure rather than recalculating a structural ensemble.
    return r;
}

namespace {
constexpr double kGasConstant = 1.98720425864083; // cal/(mol K)

std::string upper_dna(const std::string& s) {
    std::string out(s);
    for (char& c : out) {
        c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));
    }
    return out;
}

char complement_base(char c) {
    switch (c) {
    case 'A': return 'T';
    case 'T': return 'A';
    case 'C': return 'G';
    case 'G': return 'C';
    default: return 'N';
    }
}

// True when the last k bases of a pair antiparallel and perfectly with the last k
// bases of b (a[-k:] == revcomp(b[-k:])).
bool exact_3prime_overlap(const std::string& a, const std::string& b, std::size_t k) {
    for (std::size_t t = 0; t < k; ++t) {
        const char x = a[a.size() - k + t];
        const char y = b[b.size() - 1 - t];
        if (x == 'N' || complement_base(y) != x) {
            return false;
        }
    }
    return true;
}
} // namespace

void Thal::configure_dimer_topology(const DimerTopologyWeight& weight) {
    if (!initialized_) {
        throw std::runtime_error("Thal not initialized. Call Thal::init()");
    }
    if (weight.enabled) {
        if (!std::isfinite(weight.lambda_linear) || weight.lambda_linear < 1) {
            throw std::invalid_argument("Dimer topology weight requires lambda_linear >= 1");
        }
    }
    if (weight == topology_) {
        return;
    }
    topology_ = weight;
    std::ostringstream context;
    context << dimer_cache_base_context_;
    if (topology_.enabled) {
        // Cached values are effective weights: key them by every setting.
        context << "|topology-v2|" << std::setprecision(std::numeric_limits<double>::max_digits10)
                << topology_.lambda_linear;
    }
    if (topology_.forbid_perfect_3prime || topology_.forbid_mismatch_window) {
        context << "|forbid3-v2|" << topology_.forbid_perfect_3prime << '|'
                << topology_.forbid_mismatch_window;
    }
    dimer_cache_context_ = context.str();
    if (dimer_cache_) {
        dimer_cache_->flush();
        dimer_cache_ =
            std::make_shared<DimerInteractionCache>(dimer_cache_context_, dimer_cache_directory_);
    }
}

std::string Thal::dimer_forbidden_reason(const std::string& s1, const std::string& s2) {
    const auto a = upper_dna(s1), b = upper_dna(s2);
    const std::size_t shortest = std::min(a.size(), b.size());
    if (topology_.forbid_perfect_3prime) {
        std::size_t longest = 0;
        for (std::size_t k = topology_.forbid_perfect_3prime; k <= shortest; ++k) {
            if (exact_3prime_overlap(a, b, k)) {
                longest = k;
            }
        }
        if (longest) {
            return "perfect 3'-3' match of " + std::to_string(longest) + " nt (rule: >= " +
                   std::to_string(topology_.forbid_perfect_3prime) + " nt)";
        }
    }
    // Any 3'-3' overlap of k >= w nt with at most one mismatch, i.e. f(k) = 1 for k >= w.
    const std::size_t w = topology_.forbid_mismatch_window;
    std::size_t longest = 0, longest_mismatches = 0;
    for (std::size_t k = w; w && k <= shortest; ++k) {
        std::size_t mismatches = 0;
        for (std::size_t t = 0; t < k && mismatches <= 1; ++t) {
            // Antiparallel: a's (k-t)-th base from the 3' end against b's t-th from its 3' end.
            const char x = a[a.size() - k + t];
            const char y = b[b.size() - 1 - t];
            mismatches += x == 'N' || complement_base(y) != x;
        }
        if (mismatches <= 1) {
            longest = k;
            longest_mismatches = mismatches;
        }
    }
    if (longest) {
        return "3'-3' overlap of " + std::to_string(longest) + " nt with " +
               std::to_string(longest_mismatches) + " mismatch" +
               (longest_mismatches == 1 ? "" : "es") + " (rule: >= " + std::to_string(w) +
               " nt, <= 1 mismatch)";
    }
    return "";
}

Thal::DimerTopologyTerms Thal::compute_dimer_topology_terms(const std::string& s1,
                                                            const std::string& s2, double min_c,
                                                            double max_c) {
    validate_dimer_range(min_c, max_c);
    if (!initialized_) {
        throw std::runtime_error("Thal not initialized. Call Thal::init()");
    }
    const double inf = std::numeric_limits<double>::infinity();
    // Window minimum of dH - T (dS + extra_ds); linear in T, so an endpoint.
    // extra_ds = R ln(lambda) applies the weight at each endpoint temperature.
    auto worst = [&](const thal_results& r, double extra_ds) {
        if (r.align_end_1 <= 0 || r.align_end_2 <= 0) {
            return inf; // No structure of this kind.
        }
        const double lo = r.dh - (min_c - KELVIN_ZERO) * (r.ds + extra_ds);
        const double hi = r.dh - (max_c - KELVIN_ZERO) * (r.ds + extra_ds);
        return std::min(lo, hi);
    };
    const double ds_lin = kGasConstant * std::log(topology_.lambda_linear);

    DimerTopologyTerms terms;
    const auto any = calculate_dimer_thermodynamics(s1, s2, min_c, thal_any);
    // Keep the legacy no-structure convention (dH = dS = 0 -> dG 0) for G_any.
    terms.any = std::min(any.dh - (min_c - KELVIN_ZERO) * any.ds,
                         any.dh - (max_c - KELVIN_ZERO) * any.ds);
    terms.effective = terms.any;

    const auto end1 = calculate_dimer_thermodynamics(s1, s2, min_c, thal_end1);
    const auto end2 = calculate_dimer_thermodynamics(s1, s2, min_c, thal_end2);
    terms.one_end = std::min(worst(end1, 0), worst(end2, 0));
    const double one_effective = std::min(worst(end1, ds_lin), worst(end2, ds_lin));
    if (one_effective < terms.effective) {
        terms.effective = one_effective;
        terms.dominant = 1;
    }

    const auto a = upper_dna(s1), b = upper_dna(s2);
    terms.both_ends = inf;
    // Detect exactly the overlaps the perfect-match rule forbids; none when it is off.
    const std::size_t min_k = topology_.forbid_perfect_3prime;
    const std::size_t kmax = std::min(a.size(), b.size());
    for (std::size_t k = min_k; min_k && k <= kmax; ++k) {
        if (!exact_3prime_overlap(a, b, k)) {
            continue;
        }
        const auto r = calculate_dimer_thermodynamics(a.substr(a.size() - k),
                                                      b.substr(b.size() - k), min_c, thal_any);
        double raw = worst(r, 0);
        // The bare k-mer duplex omits stacking from the flanking (dangling) bases.
        // libthal's END structures include them; use them when both place their 3'
        // terminal pair at this overlap: END1's align_end_2 indexes reversed s2 and
        // END2's indexes reversed s1, so both equal k exactly for a k-base overlap.
        if (end1.align_end_2 == static_cast<int>(k) && end2.align_end_2 == static_cast<int>(k)) {
            raw = std::min({raw, worst(end1, 0), worst(end2, 0)});
        }
        if (raw < terms.both_ends) {
            terms.both_ends = raw;
            terms.overlap = k;
        }
    }
    return terms;
}

DuplexBindingResult Thal::compute_fraction_bound(const std::string& s1, const std::string& s2,
                                                 double temperature_c) {
    if (!initialized_) {
        throw std::runtime_error("Thal not initialized. Call Thal::init()");
    }
    return compute_fraction_bound(s1, s2, temperature_c, base_args_.dna_conc, base_args_.dna_conc);
}

DuplexBindingResult Thal::compute_fraction_bound(const std::string& s1, const std::string& s2,
                                                 double temperature_c, double concentration1_nM,
                                                 double concentration2_nM) {
    return compute_fraction_bound_impl(s1, s2, temperature_c, concentration1_nM, concentration2_nM,
                                       true);
}

DuplexBindingResult Thal::compute_target_fraction_bound(const std::string& primer,
                                                        const std::string& target,
                                                        double temperature_c,
                                                        double concentration_nM) {
    return compute_fraction_bound_impl(primer, target, temperature_c, concentration_nM,
                                       concentration_nM, false);
}

DuplexBindingResult Thal::compute_fraction_bound_impl(const std::string& s1, const std::string& s2,
                                                      double temperature_c,
                                                      double concentration1_nM,
                                                      double concentration2_nM,
                                                      bool allow_homodimer) {
    auto normalize = [](std::string sequence) {
        if (sequence.size() < 2) {
            throw std::invalid_argument("Binding requires DNA sequences of at least two bases");
        }
        for (char& base : sequence) {
            switch (base) {
            case 'a':
                base = 'A';
                break;
            case 'c':
                base = 'C';
                break;
            case 'g':
                base = 'G';
                break;
            case 't':
                base = 'T';
                break;
            }
            if (base != 'A' && base != 'C' && base != 'G' && base != 'T') {
                throw std::invalid_argument("Binding sequences must contain only A, C, G, T");
            }
        }
        return sequence;
    };
    const auto first = normalize(s1), second = normalize(s2);
    const bool homodimer = allow_homodimer && first == second;
    // Validate all equilibrium inputs even if libthal finds no structure.
    auto result =
        duplex_binding_from_dg(0, temperature_c, concentration1_nM, concentration2_nM, homodimer);
    const auto thermo = calculate_dimer_thermodynamics(first, second, temperature_c);
    if (thermo.align_end_1 <= 0 || thermo.align_end_2 <= 0) {
        result.fraction1 = result.fraction2 = result.duplex_nM = 0;
        result.has_structure = false;
        return result;
    }
    const double dg = thermo.dh - (temperature_c - KELVIN_ZERO) * thermo.ds;
    return duplex_binding_from_dg(dg, temperature_c, concentration1_nM, concentration2_nM,
                                  homodimer);
}
