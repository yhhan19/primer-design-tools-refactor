#include "primer_quality.hpp"
#include "thal.hpp"

PrimerQualityEvaluator::PrimerQualityEvaluator(const std::vector<std::string>& sequences,
                                               const Args& args, bool binding)
    : sequences_(sequences), args_(args), binding_(binding) {
    if (sequences.empty()) {
        throw std::invalid_argument("Primer quality requires aligned sequences");
    }
    if (!args.pair_3prime_window) {
        throw std::invalid_argument("Primer quality requires a positive terminal window");
    }
    if (binding) {
        Thal::validate_dimer_range(args.binding_temp, args.binding_temp);
        if (!std::isfinite(args.dna_conc) || args.dna_conc <= 0) {
            throw std::invalid_argument("Primer quality requires positive finite --dna");
        }
    }
}

PDRPrimerProfile PrimerQualityEvaluator::profile(const Oligo& primer, bool right) {
    PDRPrimerProfile result;
    result.start = primer.start;
    result.end = primer.start + primer.length;
    result.binding_evaluated = binding_;
    result.sites.resize(sequences_.size());
    const auto physical = binding_ ? (right ? revcomp(primer.seq) : primer.seq) : std::string{};
    for (std::size_t i = 0; i < sequences_.size(); ++i) {
        const auto& sequence = sequences_[i];
        auto& site = result.sites[i];
        const auto match = assess_primer_variant(primer, sequence, right, args_.pair_3prime_window);
        if (!match.known) {
            continue;
        }
        site.known = true;
        site.exact_3prime_match = match.terminal_mismatches == 0;
        site.passing = match.mismatches <= args_.pair_max_mismatches &&
                       match.terminal_mismatches <= args_.pair_max_3prime_mismatches;
        site.coverage_score = mismatch_tier_score(match, args_);
        result.mean_coverage_score += site.coverage_score;
        // A 3-prime-window mismatch blocks extension, which duplex stability cannot
        // capture: such sites bind zero, matching pair MSA retention.
        if (binding_ && match.terminal_mismatches <= args_.pair_max_3prime_mismatches) {
            const auto variant = sequence.substr(primer.start, primer.length);
            const auto target = right ? variant : revcomp(variant);
            const auto key = std::make_pair(physical, target);
            auto found = binding_cache_.find(key);
            if (found == binding_cache_.end()) {
                const auto binding = Thal::compute_target_fraction_bound(
                    physical, target, args_.binding_temp, args_.dna_conc);
                found = binding_cache_.emplace(key, binding.fraction1).first;
            }
            site.bound_fraction = found->second;
            result.mean_bound_fraction += site.bound_fraction;
        }
    }
    result.mean_bound_fraction /= sequences_.size();
    result.mean_coverage_score /= sequences_.size();
    return result;
}

PrimerQuality joint_primer_quality(const PDRPrimerProfile& left, const PDRPrimerProfile& right) {
    if (left.sites.empty() || left.sites.size() != right.sites.size()) {
        throw std::invalid_argument("Pair quality requires matching nonempty alignment profiles");
    }
    if (left.binding_evaluated != right.binding_evaluated) {
        throw std::invalid_argument("Pair quality requires matching binding evaluation modes");
    }
    PrimerQuality out;
    out.binding_evaluated = left.binding_evaluated;
    for (std::size_t i = 0; i < left.sites.size(); ++i) {
        const auto& l = left.sites[i];
        const auto& r = right.sites[i];
        if (!l.known || !r.known) {
            continue;
        }
        out.known_fraction += 1;
        out.coverage += l.passing && r.passing;
        out.exact_3prime_match += l.exact_3prime_match && r.exact_3prime_match;
        out.mean_bound_fraction += std::min(l.bound_fraction, r.bound_fraction);
        out.coverage_score += std::min(l.coverage_score, r.coverage_score);
    }
    const double n = left.sites.size();
    out.coverage /= n;
    out.exact_3prime_match /= n;
    out.mean_bound_fraction /= n;
    out.coverage_score /= n;
    out.known_fraction /= n;
    return out;
}

PrimerQuality PrimerQualityEvaluator::evaluate(const Oligo& primer, bool right) {
    const auto p = profile(primer, right);
    return joint_primer_quality(p, p);
}

PDRCandidateSummary summarize_pdr_candidates(std::vector<PrimerQuality> candidates,
                                             std::size_t count, const std::string& objective) {
    if (!count || (objective != "primer-coverage" && objective != "primer-binding" &&
                   objective != "coverage")) {
        throw std::invalid_argument("Invalid PDR candidate summary settings");
    }
    const bool binding = objective == "primer-binding";
    const bool tiered = objective == "coverage";
    auto value = [&](const PrimerQuality& q) {
        return binding ? q.mean_bound_fraction : tiered ? q.coverage_score : q.coverage;
    };
    for (const auto& q : candidates) {
        if (binding && !q.binding_evaluated) {
            throw std::invalid_argument("PDR binding quality was not evaluated");
        }
        for (double v : {q.coverage, q.exact_3prime_match, q.mean_bound_fraction, q.known_fraction,
                         q.coverage_score}) {
            if (!std::isfinite(v) || v < 0 || v > 1) {
                throw std::invalid_argument("Primer quality must be in [0,1]");
            }
        }
    }
    const auto used = std::min(count, candidates.size());
    std::partial_sort(candidates.begin(), candidates.begin() + used, candidates.end(),
                      [&](const auto& a, const auto& b) {
                          if (value(a) != value(b)) {
                              return value(a) > value(b);
                          }
                          if (binding || tiered) {
                              return false; // Primary score only, including ties.
                          }
                          if (a.coverage != b.coverage) {
                              return a.coverage > b.coverage;
                          }
                          if (a.exact_3prime_match != b.exact_3prime_match) {
                              return a.exact_3prime_match > b.exact_3prime_match;
                          }
                          return a.known_fraction > b.known_fraction;
                      });
    PDRCandidateSummary out;
    out.candidates = candidates.size();
    out.used = used;
    out.binding_evaluated = binding;
    for (std::size_t i = 0; i < used; ++i) {
        const auto& q = candidates[i];
        out.quality += value(q);
        out.coverage += q.coverage;
        out.exact_3prime_match += q.exact_3prime_match;
        out.bound_fraction += q.mean_bound_fraction;
        out.known_fraction += q.known_fraction;
        out.coverage_score += q.coverage_score;
    }
    const double n = count;
    out.quality /= n;
    out.coverage /= n;
    out.exact_3prime_match /= n;
    out.bound_fraction /= n;
    out.known_fraction /= n;
    out.coverage_score /= n;
    return out;
}

risk_t joint_pdr_tail_score(std::vector<risk_t> losses, risk_t alpha) {
    if (!std::isfinite(alpha) || alpha < 0 || alpha > 1) {
        throw std::invalid_argument("Joint PDR alpha must be in [0,1]");
    }
    for (const auto loss : losses) {
        if (!std::isfinite(loss) || loss < 0 || loss > 1) {
            throw std::invalid_argument("Joint PDR loss must be in [0,1]");
        }
    }
    std::sort(losses.rbegin(), losses.rend());
    const double mass = alpha * losses.size();
    const auto whole = std::min(losses.size(), std::size_t(std::floor(mass)));
    risk_t total = std::accumulate(losses.begin(), losses.begin() + whole, risk_t(0));
    if (whole < losses.size()) {
        total += (mass - whole) * losses[whole];
    }
    return total;
}
