#include "utility.hpp"
#include "thal.hpp"

namespace {
struct Site : PrimerVariantMatch {
    double bound_fraction = 0;
};

bool acgt(char base) {
    return base == 'A' || base == 'C' || base == 'G' || base == 'T';
}

std::string site_key(const Oligo& oligo) {
    return std::to_string(oligo.start) + ":" + std::to_string(oligo.length) + ":" + oligo.seq;
}

} // namespace

bool pair_msa_ranks_before(const PrimerResult& a, const PrimerResult& b,
                           const std::string& objective) {
    const bool a_eligible = a.msa.joint_bound_fraction > 0;
    const bool b_eligible = b.msa.joint_bound_fraction > 0;
    if (a_eligible != b_eligible) {
        return a_eligible;
    }
    const auto& x = a.msa;
    const auto& y = b.msa;
    // Retention follows the PDR objective so placement and pair choice use one score.
    if (objective == "pair-binding") {
        if (x.joint_bound_fraction != y.joint_bound_fraction) {
            return x.joint_bound_fraction > y.joint_bound_fraction;
        }
        return x.joint_coverage_score > y.joint_coverage_score;
    }
    if (objective == "coverage") {
        if (x.joint_coverage_score != y.joint_coverage_score) {
            return x.joint_coverage_score > y.joint_coverage_score;
        }
        return x.joint_bound_fraction > y.joint_bound_fraction;
    }
    if (x.joint_coverage != y.joint_coverage) {
        return x.joint_coverage > y.joint_coverage;
    }
    if (x.joint_3prime_match != y.joint_3prime_match) {
        return x.joint_3prime_match > y.joint_3prime_match;
    }
    return x.joint_bound_fraction > y.joint_bound_fraction;
}

PrimerVariantMatch assess_primer_variant(const Oligo& oligo, const std::string& sequence,
                                         bool right, std::size_t terminal_window) {
    if (!terminal_window) {
        throw std::invalid_argument("Terminal mismatch window must be positive");
    }
    PrimerVariantMatch site;
    if (oligo.start < 0 || oligo.length <= 0 || oligo.seq.size() != std::size_t(oligo.length) ||
        std::size_t(oligo.start) > sequence.size() ||
        std::size_t(oligo.length) > sequence.size() - std::size_t(oligo.start)) {
        site.known = false;
        return site;
    }
    for (std::size_t j = 0; j < std::size_t(oligo.length); ++j) {
        const char a = oligo.seq[j], b = sequence[oligo.start + j];
        if (!acgt(a) || !acgt(b)) {
            site.known = false;
            continue;
        }
        if (a != b) {
            ++site.mismatches;
            const auto distance = right ? j : oligo.length - 1 - j;
            if (distance < terminal_window) {
                ++site.terminal_mismatches;
            }
        }
    }
    return site;
}

double mismatch_tier_score(const PrimerVariantMatch& match, const Args& args) {
    if (!match.known || match.mismatches > args.pair_max_mismatches ||
        match.terminal_mismatches > args.pair_max_3prime_mismatches) {
        return 0;
    }
    if (match.mismatches == 0) {
        return 1;
    }
    const double weight = 0.05 * std::pow(4.0, double(match.mismatches) - 1);
    return 1 - std::min(1.0, weight);
}

void score_candidate_pairs_msa(PrimerOutput& output, const std::vector<std::string>& sequences,
                               const Args& args) {
    if (sequences.empty()) {
        throw std::invalid_argument("Pair MSA scoring requires aligned sequences");
    }
    if (args.pair_3prime_window == 0) {
        throw std::invalid_argument("Pair MSA 3-prime window must be positive");
    }
    if (!std::isfinite(args.dna_conc) || args.dna_conc <= 0) {
        throw std::invalid_argument(
            "Pair MSA binding concentration (--dna) must be positive and finite");
    }
    Thal::validate_dimer_range(args.binding_temp, args.binding_temp);
    // Cache each site's per-sequence assessment once, then join partner
    // assessments by MSA sequence index. Do not multiply marginal coverage.
    std::unordered_map<std::string, std::vector<Site>> left_cache, right_cache;
    // Each alignment often contains repeated binding sites. Reuse the physical
    // primer/target calculation across rows and coordinates in this scoring call.
    std::map<std::pair<std::string, std::string>, double> binding_cache;
    auto assess = [&](const Oligo& oligo, bool right) -> const std::vector<Site>& {
        auto& cache = right ? right_cache : left_cache;
        const auto key = site_key(oligo);
        auto found = cache.find(key);
        if (found != cache.end()) {
            return found->second;
        }
        std::vector<Site> sites(sequences.size());
        for (std::size_t i = 0; i < sequences.size(); ++i) {
            auto& site = sites[i];
            static_cast<PrimerVariantMatch&>(site) =
                assess_primer_variant(oligo, sequences[i], right, args.pair_3prime_window);
            if (site.known && site.terminal_mismatches <= args.pair_max_3prime_mismatches) {
                // Oligos and MSA sites are stored in reference orientation.
                // Left: primer=reference, target=revcomp(variant site).
                // Right: primer=revcomp(reference), target=variant site.
                const std::string primer = right ? revcomp(oligo.seq) : oligo.seq;
                const std::string variant = sequences[i].substr(oligo.start, oligo.length);
                const std::string target = right ? variant : revcomp(variant);
                const auto binding_key = std::make_pair(primer, target);
                auto cached = binding_cache.find(binding_key);
                if (cached == binding_cache.end()) {
                    const auto binding = Thal::compute_target_fraction_bound(
                        primer, target, args.binding_temp, args.dna_conc);
                    cached = binding_cache.emplace(binding_key, binding.fraction1).first;
                }
                site.bound_fraction = cached->second;
            }
        }
        return cache.emplace(key, std::move(sites)).first->second;
    };
    for (auto& pair : output.pairs) {
        const auto& left = assess(pair.left, false);
        const auto& right = assess(pair.right, true);
        std::size_t passing = 0, perfect = 0, terminal = 0, unknown = 0;
        double bound_sum = 0, coverage_score_sum = 0;
        for (std::size_t i = 0; i < sequences.size(); ++i) {
            const auto& l = left[i];
            const auto& r = right[i];
            if (!l.known || !r.known) {
                ++unknown;
                continue;
            }
            if (l.mismatches <= args.pair_max_mismatches &&
                r.mismatches <= args.pair_max_mismatches &&
                l.terminal_mismatches <= args.pair_max_3prime_mismatches &&
                r.terminal_mismatches <= args.pair_max_3prime_mismatches) {
                ++passing;
            }
            if (l.mismatches == 0 && r.mismatches == 0) {
                ++perfect;
            }
            if (l.terminal_mismatches == 0 && r.terminal_mismatches == 0) {
                ++terminal;
            }
            // Both sites must be usable on this SAME variant. Terminal failures
            // have bound_fraction=0 even if a shifted duplex could be stable.
            bound_sum += std::min(l.bound_fraction, r.bound_fraction);
            coverage_score_sum +=
                std::min(mismatch_tier_score(l, args), mismatch_tier_score(r, args));
        }
        const double n = sequences.size();
        pair.msa.joint_coverage = passing / n;
        pair.msa.joint_perfect_match = perfect / n;
        pair.msa.joint_3prime_match = terminal / n;
        pair.msa.unknown_fraction = unknown / n;
        pair.msa.joint_bound_fraction = bound_sum / n;
        pair.msa.joint_coverage_score = coverage_score_sum / n;
        pair.msa.binding_temperature_c = args.binding_temp;
        pair.msa.binding_concentration_nM = args.dna_conc;
        pair.msa.sequence_count = sequences.size();
    }
    const double cutoff = pair_msa_bound_cutoff(output.pairs, args);
    std::stable_sort(output.pairs.begin(), output.pairs.end(),
                     [cutoff, &args](const auto& a, const auto& b) {
                         const bool ae = pair_msa_bound_eligible(a, cutoff),
                                    be = pair_msa_bound_eligible(b, cutoff);
                         return ae != be ? ae : pair_msa_ranks_before(a, b, args.pdr_objective);
                     });
}

double pair_msa_bound_cutoff(const std::vector<PrimerResult>& pairs, const Args& args) {
    if (!std::isfinite(args.pair_bound_relative_min) || args.pair_bound_relative_min < 0 ||
        args.pair_bound_relative_min > 1) {
        throw std::invalid_argument("--pair-min-relative-bound must be finite and in [0,1]");
    }
    double best = 0;
    for (const auto& pair : pairs) {
        const double bound = pair.msa.joint_bound_fraction;
        if (!std::isfinite(bound) || bound < 0 || bound > 1) {
            throw std::invalid_argument("Pair joint bound fraction must be finite and in [0,1]");
        }
        best = std::max(best, bound);
    }
    return args.pair_bound_relative_min * best;
}

bool pair_msa_bound_eligible(const PrimerResult& pair, double cutoff) {
    return pair.msa.joint_bound_fraction > 0 && pair.msa.joint_bound_fraction >= cutoff;
}

std::size_t retain_candidate_pairs_msa(PrimerOutput& output, const Args& args) {
    if (!std::isfinite(args.pair_keep_percent) || args.pair_keep_percent < 0 ||
        args.pair_keep_percent > 100 || args.pair_min_return == 0) {
        throw std::invalid_argument("Invalid pair MSA retention settings");
    }
    if (output.pairs.empty()) {
        return 0;
    }
    for (const auto& pair : output.pairs) {
        if (pair.msa.sequence_count == 0) {
            throw std::invalid_argument("Pair MSA scores must be computed before retention");
        }
        if (!std::isfinite(pair.msa.joint_bound_fraction) || pair.msa.joint_bound_fraction < 0 ||
            pair.msa.joint_bound_fraction > 1) {
            throw std::invalid_argument("Pair joint bound fraction must be finite and in [0,1]");
        }
    }
    const double cutoff = pair_msa_bound_cutoff(output.pairs, args);
    const auto eligible_end =
        std::find_if(output.pairs.begin(), output.pairs.end(),
                     [cutoff](const auto& pair) { return !pair_msa_bound_eligible(pair, cutoff); });
    if (std::any_of(eligible_end, output.pairs.end(),
                    [cutoff](const auto& pair) { return pair_msa_bound_eligible(pair, cutoff); })) {
        throw std::invalid_argument(
            "Pair MSA candidates must be ranked with relative-bound-eligible pairs first");
    }
    const std::size_t eligible = std::distance(output.pairs.begin(), eligible_end);
    const auto percent_count = static_cast<std::size_t>(
        std::ceil(static_cast<long double>(output.pairs.size()) * args.pair_keep_percent / 100.0L));
    std::size_t keep = std::min(eligible, std::max(args.pair_min_return, percent_count));
    // Minimum counts and boundary ties must never resurrect ineligible pairs.
    while (keep > 0 && keep < eligible &&
           !pair_msa_ranks_before(output.pairs[keep - 1], output.pairs[keep], args.pdr_objective)) {
        ++keep;
    }
    output.pairs.resize(keep);
    auto remove_orphans = [&](std::vector<Oligo>& oligos, bool right) {
        std::set<std::string> used;
        for (const auto& pair : output.pairs) {
            used.insert(site_key(right ? pair.right : pair.left));
        }
        oligos.erase(std::remove_if(oligos.begin(), oligos.end(),
                                    [&](const Oligo& o) { return !used.count(site_key(o)); }),
                     oligos.end());
    };
    remove_orphans(output.left_oligos, false);
    remove_orphans(output.right_oligos, true);
    return keep;
}

std::string pair_msa_retention_reason(const std::vector<PrimerResult>& ranked, std::size_t kept,
                                      std::size_t rank, double relative_cutoff,
                                      const std::string& objective) {
    if (kept > ranked.size() || rank >= ranked.size()) {
        throw std::invalid_argument("Invalid pair ranking/retention indices");
    }
    if (rank < kept) {
        return "kept";
    }
    if (ranked[rank].msa.joint_bound_fraction == 0) {
        return "zero_joint_bound_fraction";
    }
    if (!pair_msa_bound_eligible(ranked[rank], relative_cutoff)) {
        return "below_relative_bound_fraction";
    }
    if (kept == 0) {
        return "below_retention_budget";
    }
    const auto& boundary = ranked[kept - 1].msa;
    const auto& candidate = ranked[rank].msa;
    if (objective == "pair-binding" || objective == "coverage") {
        const bool binding = objective == "pair-binding";
        const double c1 = binding ? candidate.joint_bound_fraction : candidate.joint_coverage_score;
        const double b1 = binding ? boundary.joint_bound_fraction : boundary.joint_coverage_score;
        if (c1 < b1) {
            return binding ? "lower_joint_bound_fraction" : "lower_joint_coverage_score";
        }
        const double c2 = binding ? candidate.joint_coverage_score : candidate.joint_bound_fraction;
        const double b2 = binding ? boundary.joint_coverage_score : boundary.joint_bound_fraction;
        if (c1 == b1 && c2 < b2) {
            return binding ? "lower_joint_coverage_score" : "lower_joint_bound_fraction";
        }
        return "below_retention_budget";
    }
    if (candidate.joint_coverage < boundary.joint_coverage) {
        return "lower_joint_coverage";
    }
    if (candidate.joint_3prime_match < boundary.joint_3prime_match) {
        return "lower_joint_3prime_match";
    }
    if (candidate.joint_bound_fraction < boundary.joint_bound_fraction) {
        return "lower_joint_bound_fraction";
    }
    return "below_retention_budget";
}

void print_pair_msa_ranking(std::ostream& out, const std::vector<PrimerResult>& ranked,
                            std::size_t kept, const Args& args, const std::string& report_path) {
    if (kept > ranked.size()) {
        throw std::invalid_argument("Invalid pair retention count");
    }
    // Format locally so diagnostics never change the caller's stream settings.
    std::ostringstream log;
    const double cutoff = pair_msa_bound_cutoff(ranked, args);
    const double best =
        ranked.empty()
            ? 0
            : std::max_element(ranked.begin(), ranked.end(), [](const auto& a, const auto& b) {
                  return a.msa.joint_bound_fraction < b.msa.joint_bound_fraction;
              })->msa.joint_bound_fraction;
    log << "  Eligibility: joint bound fraction > 0 and >= " << args.pair_bound_relative_min
        << " times best pair\n"
        << std::setprecision(10) << "  Relative binding floor: " << 100 * cutoff << "% (best "
        << 100 * best << "%); minimum count never overrides\n"
        << "  Rank priorities: "
        << (args.pdr_objective == "pair-binding" ? "joint bound fraction > joint coverage score"
            : args.pdr_objective == "coverage"
                ? "joint coverage score > joint bound fraction"
                : "joint coverage > joint exact 3-prime match > joint bound fraction")
        << " (follows --pdr-objective)\n"
        << "  Coverage limits per primer: total mismatches <= " << args.pair_max_mismatches
        << "; 3-prime mismatches <= " << args.pair_max_3prime_mismatches << " in last "
        << args.pair_3prime_window << " bases\n"
        << "  Binding reference: " << args.binding_temp << " C, " << args.dna_conc << " nM each\n"
        << "  Retained " << kept << '/' << ranked.size() << " pairs (top " << args.pair_keep_percent
        << "%, minimum " << args.pair_min_return
        << ", complete boundary ties among eligible pairs)\n";
    log << "  Excluded zero-binding pairs: "
        << std::count_if(ranked.begin(), ranked.end(),
                         [](const auto& pair) { return pair.msa.joint_bound_fraction == 0; })
        << '\n';
    log << "  Excluded below relative floor: "
        << std::count_if(ranked.begin(), ranked.end(),
                         [cutoff](const auto& pair) {
                             return pair.msa.joint_bound_fraction > 0 &&
                                    !pair_msa_bound_eligible(pair, cutoff);
                         })
        << '\n';
    std::set<std::size_t> shown;
    for (std::size_t i = 0; i < std::min<std::size_t>(3, ranked.size()); ++i) {
        shown.insert(i);
    }
    if (kept) {
        shown.insert(kept - 1);
    }
    if (kept < ranked.size()) {
        shown.insert(kept);
    }
    std::vector<std::vector<std::string>> rows{{"Rank", "Left start", "Right start", "Coverage (%)",
                                                "3-prime match (%)", "Bound (%)",
                                                "Retention reason"}};
    auto percent = [](double value) {
        std::ostringstream text;
        text << std::setprecision(10) << 100 * value;
        return text.str();
    };
    for (const auto i : shown) {
        const auto& pair = ranked[i];
        const auto& m = pair.msa;
        rows.push_back({std::to_string(i + 1), std::to_string(pair.left.start),
                        std::to_string(pair.right.start), percent(m.joint_coverage),
                        percent(m.joint_3prime_match), percent(m.joint_bound_fraction),
                        pair_msa_retention_reason(ranked, kept, i, cutoff)});
    }
    std::vector<std::size_t> widths(rows.front().size(), 0);
    for (const auto& row : rows) {
        for (std::size_t i = 0; i < row.size(); ++i) {
            widths[i] = std::max(widths[i], row[i].size());
        }
    }
    for (const auto& row : rows) {
        log << "  ";
        for (std::size_t i = 0; i < row.size(); ++i) {
            log << (i ? "  " : "") << std::setw(int(widths[i])) << row[i];
        }
        log << '\n';
    }
    if (shown.size() < ranked.size()) {
        log << "  Showing top 3, last kept and first dropped (duplicates omitted).\n";
    }
    log << "  Among eligible pairs, lower-ranked metrics are relative to the last retained pair, "
           "not absolute rejection thresholds.\n"
        << "  Full ranking (fractions 0-1, full precision): " << report_path << '\n';
    out << log.str();
}
