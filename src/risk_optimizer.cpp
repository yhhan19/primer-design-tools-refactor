#include "risk_optimizer.hpp"
#include "thermo.hpp"
#include "pdr_layout.hpp"
#include "thal.hpp"

RiskOptimizer::RiskOptimizer(std::vector<std::string>& labels, std::vector<std::string>& data,
                             index_t len, index_t min, index_t max, index_t fumax, index_t rumax,
                             const Args& args) {
    this->args = args;
    if (args.pdr_objective == "pair-coverage") {
        throw std::invalid_argument("PDR objective pair-coverage is retired; use pair-binding for "
                                    "ungated fraction-bound scoring");
    }
    if (args.pdr_objective != "site-variation" && args.pdr_objective != "primer-coverage" &&
        args.pdr_objective != "primer-binding" && args.pdr_objective != "pair-binding" &&
        args.pdr_objective != "coverage") {
        throw std::invalid_argument("Unknown PDR objective");
    }
    if (!args.pdr_top_pairs) {
        throw std::invalid_argument("PDR top-pair count must be positive");
    }
    if (!args.pdr_top_primers) {
        throw std::invalid_argument("PDR top-primer count must be positive");
    }
    if (args.pdr_objective != "site-variation" && !args.rate_file.empty()) {
        throw std::invalid_argument(
            "Candidate PDR objectives cannot use precomputed site-risk scores");
    }
    std::vector<risk_t> input =
        args.pdr_objective == "site-variation"
            ? compute_risk(data)
            : std::vector<risk_t>(data.empty() ? 0 : data.front().size(), 0);
    this->tmpl = msa_consensus(data);
    size = input.size();
    risk = new risk_t[size];
    prefix_sum = new risk_t[size + 1];
    prefix_sum[0] = 0;
    for (index_t i = 0; i < input.size(); i++) {
        risk[i] = input[i];
        prefix_sum[i + 1] = prefix_sum[i] + risk[i];
    }
    this->len = len;
    this->min = min;
    this->max = max;
    this->fumax = fumax;
    this->rumax = rumax;
    solution_vector = new std::vector<std::pair<index_t, risk_t>>[size];
    solutions = new BST*[size];
    build_primer3_candidate_counts(data);
}

RiskOptimizer::RiskOptimizer(std::vector<risk_t> input, index_t len, index_t min, index_t max) {
    size = input.size();
    risk = new risk_t[size];
    prefix_sum = new risk_t[size + 1];
    prefix_sum[0] = 0;
    for (index_t i = 0; i < input.size(); i++) {
        risk[i] = input[i];
        prefix_sum[i + 1] = prefix_sum[i] + risk[i];
    }
    this->len = len;
    this->min = min;
    this->max = max;
    solution_vector = new std::vector<std::pair<index_t, risk_t>>[size];
    solutions = new BST*[size];
}

risk_t RiskOptimizer::window_cost(index_t p, bool right) const {
    if (args.pdr_objective != "site-variation") {
        const auto& quality = (right ? right_quality_ : left_quality_).at(p);
        return risk_t(double(len) * double(len) * (1.0 - quality.quality));
    }
    risk_t sum = prefix_sum[p + len] - prefix_sum[p];
    return sum * sum;
}

risk_t RiskOptimizer::legacy_region_cost(index_t p, risk_t u, risk_t alpha, bool right) {
    risk_t sum2 = window_cost(p, right) - u;
    if (sum2 < 0) {
        return u * alpha;
    }
    return sum2 + u * alpha;
}

risk_t RiskOptimizer::joint_cost(index_t f, index_t r, risk_t u, risk_t alpha, risk_t accumulated) {
    if (uses_joint_objective()) {
        return accumulated + std::max(risk_t(0), joint_region_cost(f, r) - u) + alpha * u;
    }
    // Preserve the existing per-region thresholding and balancing for old modes.
    // The accumulator preserves addition order in the two-pair base cases.
    return accumulated + legacy_region_cost(f, u, alpha) + legacy_region_cost(r, u, alpha, true);
}

bool RiskOptimizer::uses_joint_objective() const {
    return args.pdr_objective == "pair-binding" || args.pdr_objective == "coverage";
}

const PDRCandidateSummary& RiskOptimizer::joint_summary(index_t f, index_t r) const {
    const auto key = std::make_pair(f, r);
    const auto cached = joint_quality_cache_.find(key);
    if (cached != joint_quality_cache_.end()) {
        return cached->second;
    }
    // Region-pair quality: mean over MSA rows of the pair's per-sequence value, for the
    // best N valid pairs. pair-binding uses min(left, right) bound fraction (3-prime
    // gated); coverage uses min(left, right) mismatch-tier score.
    const bool tiered = args.pdr_objective == "coverage";
    auto value = [tiered](const PrimerQuality& q) {
        return tiered ? q.coverage_score : q.mean_bound_fraction;
    };
    auto profile_bound = [tiered](const PDRPrimerProfile& p) {
        return tiered ? p.mean_coverage_score : p.mean_bound_fraction;
    };
    auto better = [&value](const PrimerQuality& a, const PrimerQuality& b) {
        return value(a) > value(b);
    };
    std::vector<PrimerQuality> best;
    std::size_t candidates = 0;
    for (const auto left : left_profile_ids_.at(f)) {
        const auto& l = primer_profiles_[left];
        for (const auto right : right_profile_ids_.at(r)) {
            const auto& rr = primer_profiles_[right];
            if (rr.end <= l.start) {
                continue;
            }
            const auto product = rr.end - l.start;
            // Match build_candidate_pairs: fixed mode does not filter products.
            if (args.pdr_search == "midpoint" &&
                (product < args.len_amp_min || product > args.len_amp)) {
                continue;
            }
            ++candidates;
            // mean(min(left[v],right[v])) <= min(mean(left),mean(right)).
            // Strict inequality preserves the old top-N boundary tie behavior.
            if (best.size() == args.pdr_top_pairs &&
                std::min(profile_bound(l), profile_bound(rr)) < value(best.back())) {
                ++pair_bounds_pruned_;
                continue;
            }
            const auto pair_key = std::make_pair(left, right);
            auto found = pair_quality_cache_.find(pair_key);
            if (found == pair_quality_cache_.end()) {
                found = pair_quality_cache_.emplace(pair_key, joint_primer_quality(l, rr)).first;
            }
            const auto& q = found->second;
            const auto position = std::lower_bound(best.begin(), best.end(), q, better);
            if (position != best.end() || best.size() < args.pdr_top_pairs) {
                best.insert(position, q);
                if (best.size() > args.pdr_top_pairs) {
                    best.pop_back();
                }
            }
        }
    }
    auto summary = summarize_pdr_candidates(std::move(best), args.pdr_top_pairs,
                                            tiered ? "coverage" : "primer-binding");
    summary.candidates = candidates;
    return joint_quality_cache_.emplace(key, summary).first->second;
}

risk_t RiskOptimizer::joint_region_cost(index_t f, index_t r) const {
    return 1.0 - joint_summary(f, r).quality;
}

void RiskOptimizer::build_primer3_candidate_counts(const std::vector<std::string>& sequences) {
    const auto preprocessing_started = std::chrono::steady_clock::now();
    std::cout << "Enumerating exact Primer3 candidates for all PDRs...\n";
    if (tmpl.size() < len) {
        throw std::runtime_error("template shorter than PDR length");
    }
    const bool experimental = args.pdr_objective != "site-variation";
    const bool binding =
        args.pdr_objective == "primer-binding" || args.pdr_objective == "pair-binding";
    if (binding) {
        Thal::init(std::string(PRIMER3_PATH) + "/src/primer3_config", args.mv, args.dv, args.dntp,
                   args.dna_conc, args.temp);
    }
    // Hard 3' dimer rules: oligos whose self-dimer breaks them are never candidates.
    configure_dimer_weight(args);
    std::size_t self_forbidden = 0;
    std::unique_ptr<PrimerQualityEvaluator> quality_evaluator;
    if (experimental) {
        quality_evaluator = std::make_unique<PrimerQualityEvaluator>(sequences, args, binding);
    }

    p3_global_settings* pa = p3_create_global_settings();
    if (pa == nullptr) {
        throw std::runtime_error("could not create Primer3 global settings");
    }

    p3_set_gs_primer_opt_size(pa, args.p3_opt_size);
    p3_set_gs_primer_min_size(pa, args.p3_min_size);
    p3_set_gs_primer_max_size(pa, args.p3_max_size);
    p3_set_gs_primer_opt_tm(pa, args.p3_opt_tm);
    p3_set_gs_primer_min_tm(pa, args.p3_min_tm);
    p3_set_gs_primer_max_tm(pa, args.p3_max_tm);
    p3_set_gs_primer_min_gc(pa, args.p3_min_gc);
    p3_set_gs_primer_max_gc(pa, args.p3_max_gc);
    pa->p_args.salt_conc = args.mv;
    pa->p_args.divalent_conc = args.dv;
    pa->p_args.dntp_conc = args.dntp;
    pa->p_args.dna_conc = args.dna_conc;
    pa->primer_task = pick_primer_list;
    pa->pick_left_primer = 1;
    pa->pick_right_primer = 1;
    pa->pick_internal_oligo = 0;

    seq_args* sa = create_seq_arg();
    sa->sequence = strdup(tmpl.c_str());
    sa->sequence_name = strdup("pdr_candidate_preprocessing");

    p3retval* retval = choose_primers(pa, sa);
    if (retval == nullptr) {
        destroy_seq_args(sa);
        p3_destroy_global_settings(pa);
        throw std::runtime_error("Primer3 returned null during PDR preprocessing");
    }
    std::cout << "  Primer3 enumeration: "
              << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                               preprocessing_started)
                     .count()
              << " s\n";

    std::string error;
    if (retval->glob_err.data) {
        error += retval->glob_err.data;
    }
    if (retval->per_sequence_err.data) {
        if (!error.empty()) {
            error += "; ";
        }
        error += retval->per_sequence_err.data;
    }
    if (!error.empty()) {
        destroy_p3retval(retval);
        destroy_seq_args(sa);
        p3_destroy_global_settings(pa);
        throw std::runtime_error("Primer3 PDR preprocessing error: " + error);
    }
    if (retval->warnings.data) {
        std::cerr << "Primer3 PDR preprocessing warning: " << retval->warnings.data << "\n";
    }

    const std::size_t num_pdrs = tmpl.size() - len + 1;
    std::vector<long long> left_diff(num_pdrs + 1, 0);
    std::vector<long long> right_diff(num_pdrs + 1, 0);
    std::vector<std::vector<PrimerQuality>> left_windows, right_windows;
    if (uses_joint_objective()) {
        left_profile_ids_.resize(num_pdrs);
        right_profile_ids_.resize(num_pdrs);
    } else if (experimental) {
        left_windows.resize(num_pdrs);
        right_windows.resize(num_pdrs);
    }
    const bool midpoint = args.pdr_search == "midpoint";
    if (midpoint) {
        left_starts_by_pdr.resize(num_pdrs);
        right_ends_by_pdr.resize(num_pdrs);
    }

    // Progress of per-oligo quality/binding profiling (the slow part with binding
    // objectives): one line per 10% of oligos.
    const std::size_t oligo_total =
        std::size_t(std::max(0, retval->fwd.num_elem)) + std::size_t(std::max(0, retval->rev.num_elem));
    std::size_t oligos_seen = 0, next_report = 1;
    const auto profiling_started = std::chrono::steady_clock::now();
    auto report_progress = [&]() {
        ++oligos_seen;
        if (!experimental || !oligo_total || oligos_seen * 10 < next_report * oligo_total) {
            return;
        }
        const double elapsed = std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                                             profiling_started)
                                   .count();
        // Format into a local stream: std::cout's precision is sticky and would leak
        // into later tables.
        std::ostringstream line;
        line << "  Profiling candidate oligos: " << next_report * 10 << "% (" << oligos_seen << "/"
             << oligo_total << "), " << std::fixed << std::setprecision(1) << elapsed << " s";
        std::cout << line.str() << std::endl;
        while (oligos_seen * 10 >= next_report * oligo_total) {
            ++next_report;
        }
    };
    auto add_to_containing_pdrs =
        [&](std::vector<long long>& diff, std::vector<std::vector<std::size_t>>& endpoints,
            std::size_t endpoint, std::size_t primer_start, std::size_t primer_end, bool right) {
            if (primer_end <= primer_start || primer_end - primer_start > len) {
                return;
            }
            const std::size_t first = primer_end > len ? primer_end - len : 0;
            const std::size_t last = std::min(primer_start, num_pdrs - 1);
            if (first > last) {
                return;
            }
            ++diff[first];
            --diff[last + 1];
            if (midpoint) {
                for (std::size_t p = first; p <= last; ++p) {
                    endpoints[p].push_back(endpoint);
                }
            }
            if (experimental) {
                Oligo oligo{};
                oligo.start = primer_start;
                oligo.length = primer_end - primer_start;
                oligo.seq = tmpl.substr(primer_start, oligo.length);
                if (uses_joint_objective()) {
                    const auto id = primer_profiles_.size();
                    primer_profiles_.push_back(quality_evaluator->profile(oligo, right));
                    auto& windows = right ? right_profile_ids_ : left_profile_ids_;
                    for (std::size_t p = first; p <= last; ++p) {
                        windows[p].push_back(id);
                    }
                    return;
                }
                const auto quality = quality_evaluator->evaluate(oligo, right);
                auto& windows = right ? right_windows : left_windows;
                for (std::size_t p = first; p <= last; ++p) {
                    windows[p].push_back(quality);
                }
            }
        };

    for (int i = 0; i < retval->fwd.num_elem; ++i) {
        const primer_rec& primer = retval->fwd.oligo[i];
        if (primer.start < 0 || primer.length <= 0) {
            continue;
        }
        const std::size_t start = static_cast<std::size_t>(primer.start);
        if (self_dimer_forbidden(tmpl.substr(start, primer.length))) {
            ++self_forbidden;
            report_progress();
            continue;
        }
        add_to_containing_pdrs(left_diff, left_starts_by_pdr, start, start, start + primer.length,
                               false);
        report_progress();
    }
    for (int i = 0; i < retval->rev.num_elem; ++i) {
        const primer_rec& primer = retval->rev.oligo[i];
        if (primer.start < 0 || primer.length <= 0 || primer.start - primer.length + 1 < 0) {
            continue;
        }
        const std::size_t start = static_cast<std::size_t>(primer.start - primer.length + 1);
        const auto end = start + primer.length;
        if (self_dimer_forbidden(revcomp(tmpl.substr(start, primer.length)))) {
            ++self_forbidden;
            report_progress();
            continue;
        }
        add_to_containing_pdrs(right_diff, right_ends_by_pdr, end, start, end, true);
        report_progress();
    }

    for (auto* by_pdr : {&left_starts_by_pdr, &right_ends_by_pdr}) {
        for (auto& endpoints : *by_pdr) {
            std::sort(endpoints.begin(), endpoints.end());
            endpoints.erase(std::unique(endpoints.begin(), endpoints.end()), endpoints.end());
        }
    }

    left_valid_results.resize(num_pdrs);
    right_valid_results.resize(num_pdrs);
    long long left_running = 0;
    long long right_running = 0;
    for (std::size_t p = 0; p < num_pdrs; ++p) {
        left_running += left_diff[p];
        right_running += right_diff[p];
        left_valid_results[p] = static_cast<index_t>(left_running);
        right_valid_results[p] = static_cast<index_t>(right_running);
    }

    auto adaptive_minimum = [](const std::vector<index_t>& counts) {
        std::vector<index_t> nonzero;
        nonzero.reserve(counts.size());
        std::copy_if(counts.begin(), counts.end(), std::back_inserter(nonzero),
                     [](index_t count) { return count > 0; });
        if (nonzero.empty()) {
            return static_cast<index_t>(1);
        }
        const std::size_t middle = nonzero.size() / 2;
        std::nth_element(nonzero.begin(), nonzero.begin() + middle, nonzero.end());
        const index_t median = nonzero[middle];
        return static_cast<index_t>(
            std::max<double>(1.0, std::ceil(std::sqrt(static_cast<double>(median)))));
    };

    left_min_candidates = adaptive_minimum(left_valid_results);
    right_min_candidates = adaptive_minimum(right_valid_results);
    const bool user_minimum = args.pdr_min_candidates > 0;
    if (user_minimum) {
        left_min_candidates = static_cast<index_t>(args.pdr_min_candidates);
        right_min_candidates = static_cast<index_t>(args.pdr_min_candidates);
    }

    auto print_stats = [&](const char* label, const std::vector<index_t>& counts) {
        std::vector<index_t> sorted = counts;
        std::sort(sorted.begin(), sorted.end());
        const index_t minimum = sorted.front();
        const index_t median = sorted[sorted.size() / 2];
        const index_t maximum = sorted.back();
        const double average =
            static_cast<double>(std::accumulate(sorted.begin(), sorted.end(), 0ULL)) /
            static_cast<double>(sorted.size());
        const std::size_t zeros = std::count(sorted.begin(), sorted.end(), 0);
        std::cout << "  " << label << " min/median/avg/max: " << minimum << " / " << median << " / "
                  << average << " / " << maximum << "  | zero: " << zeros << "\n";
    };

    std::cout << "Dropped " << self_forbidden
              << " oligos with a 3' self-dimer that breaks the hard 3' rules\n";
    std::cout << "Primer3 accepted " << retval->fwd.num_elem << " left and " << retval->rev.num_elem
              << " right oligos across " << num_pdrs << " possible PDRs\n";
    print_stats("LEFT ", left_valid_results);
    print_stats("RIGHT", right_valid_results);
    std::cout << "  " << (user_minimum ? "User" : "Adaptive")
              << " feasibility minimum: left >= " << left_min_candidates
              << ", right >= " << right_min_candidates << " candidates\n";
    std::cout << "\n";

    destroy_p3retval(retval);
    destroy_seq_args(sa);
    p3_destroy_global_settings(pa);
    if (uses_joint_objective()) {
        std::cout << "PDR binding preprocessing: " << primer_profiles_.size()
                  << " primer profiles, " << quality_evaluator->binding_calculation_count()
                  << " unique duplex calculations; "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                                   preprocessing_started)
                         .count()
                  << " s\n";
        std::cout << "Joint PDR objective: " << args.pdr_objective << "; mean best "
                  << args.pdr_top_pairs << " primer pairs, missing slots score zero"
                  << "; R(f,r)=1-Q, Q averaged over MSA rows of "
                  << (args.pdr_objective == "coverage"
                          ? "min(left,right) mismatch-tier score"
                          : "min(left,right) bound fraction, 3-prime gated")
                  << "\n";
    } else if (experimental) {
        left_quality_.reserve(num_pdrs);
        right_quality_.reserve(num_pdrs);
        for (std::size_t p = 0; p < num_pdrs; ++p) {
            left_quality_.push_back(summarize_pdr_candidates(
                std::move(left_windows[p]), args.pdr_top_primers, args.pdr_objective));
            right_quality_.push_back(summarize_pdr_candidates(
                std::move(right_windows[p]), args.pdr_top_primers, args.pdr_objective));
        }
        std::cout << "Experimental PDR objective: " << args.pdr_objective << "; mean best "
                  << args.pdr_top_primers
                  << " individual primers, missing slots score zero; no MSA feasibility gate\n";
    }
}

void RiskOptimizer::write_objective_report(const std::string& path,
                                           const std::vector<index_t>& selected) const {
    if (args.pdr_objective == "site-variation") {
        return;
    }
    std::ofstream out(path);
    if (!out) {
        throw std::runtime_error("Cannot write " + path);
    }
    if (uses_joint_objective()) {
        out << "objective\tleft_start\tleft_end\tright_start\tright_end\tcandidate_pairs\ttop_"
               "requested\ttop_used\tmean_quality\tmean_joint_coverage\tmean_joint_exact_3prime_"
               "match\tmean_joint_bound_fraction\tmean_joint_known_fraction\tjoint_"
               "cost\tselected\tbinding_temperature_c\tbinding_concentration_nM\tmean_joint_"
               "coverage_score\n";
        out << std::setprecision(std::numeric_limits<double>::max_digits10);
        std::set<std::pair<index_t, index_t>> chosen;
        for (std::size_t i = 0; i + 1 < selected.size(); i += 2) {
            chosen.emplace(selected[i], selected[i + 1]);
            joint_summary(selected[i], selected[i + 1]);
        }
        // Only evaluated region pairs are reported; do not evaluate unused states for reporting.
        for (const auto& entry : joint_quality_cache_) {
            const auto f = entry.first.first, r = entry.first.second;
            const auto& q = entry.second;
            out << args.pdr_objective << '\t' << f << '\t' << f + len << '\t' << r << '\t'
                << r + len << '\t' << q.candidates << '\t' << args.pdr_top_pairs << '\t' << q.used
                << '\t' << q.quality << '\t' << q.coverage << '\t' << q.exact_3prime_match << '\t';
            if (q.binding_evaluated) {
                out << q.bound_fraction;
            } else {
                out << '.';
            }
            out << '\t' << q.known_fraction << '\t' << 1 - q.quality << '\t'
                << chosen.count(entry.first) << '\t';
            if (q.binding_evaluated) {
                out << args.binding_temp << '\t' << args.dna_conc;
            } else {
                out << ".\t.";
            }
            out << '\t' << q.coverage_score << '\n';
        }
        if (!out) {
            throw std::runtime_error("Failed writing " + path);
        }
        std::cout << "Experimental joint PDR objective audit: " << path << '\n';
        return;
    }
    out << "objective\tside\tstart\tend\tcandidates\ttop_requested\ttop_used\tmean_quality\tmean_"
           "coverage\tmean_exact_3prime_match\tmean_bound_fraction\tmean_known_fraction\twindow_"
           "cost\tselected\tbinding_temperature_c\tbinding_concentration_nM\n";
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (bool right : {false, true}) {
        const auto& summaries = right ? right_quality_ : left_quality_;
        std::set<index_t> chosen;
        for (std::size_t i = right ? 1 : 0; i < selected.size(); i += 2) {
            chosen.insert(selected[i]);
        }
        for (std::size_t p = 0; p < summaries.size(); ++p) {
            const auto& q = summaries[p];
            out << args.pdr_objective << '\t' << (right ? "RIGHT" : "LEFT") << '\t' << p << '\t'
                << p + len << '\t' << q.candidates << '\t' << args.pdr_top_primers << '\t' << q.used
                << '\t' << q.quality << '\t' << q.coverage << '\t' << q.exact_3prime_match << '\t';
            if (q.binding_evaluated) {
                out << q.bound_fraction;
            } else {
                out << '.';
            }
            out << '\t' << q.known_fraction << '\t' << window_cost(p, right) << '\t'
                << chosen.count(p) << '\t';
            if (q.binding_evaluated) {
                out << args.binding_temp << '\t' << args.dna_conc;
            } else {
                out << ".\t.";
            }
            out << '\n';
        }
    }
    if (!out) {
        throw std::runtime_error("Failed writing " + path);
    }
    std::cout << "Experimental PDR objective audit: " << path << '\n';
}

bool RiskOptimizer::left_valid(index_t p) const {
    return p < left_valid_results.size() && left_valid_results[p] >= left_min_candidates;
}

bool RiskOptimizer::right_valid(index_t p) const {
    return p < right_valid_results.size() && right_valid_results[p] >= right_min_candidates;
}

bool RiskOptimizer::has_in_range_pair(index_t left_pdr, index_t right_pdr) const {
    if (args.pdr_search != "midpoint") {
        return true;
    }
    const auto& ends = right_ends_by_pdr[right_pdr];
    auto end = ends.begin();
    for (const auto start : left_starts_by_pdr[left_pdr]) {
        end = std::lower_bound(end, ends.end(), start + args.len_amp_min);
        if (end == ends.end()) {
            return false;
        }
        if (*end - start <= args.len_amp) {
            return true;
        }
    }
    return false;
}

RiskOptimizer::~RiskOptimizer() {
    delete[] risk;
    delete[] prefix_sum;
    delete[] solutions;
    delete[] solution_vector;
}

std::vector<index_t> RiskOptimizer::random_PDR() {
    std::vector<index_t> PDR;
    while (true) {
        index_t k = PDR.size();
        index_t cmin, cmax;
        if (k % 2 == 0) {
            if (k == 0) {
                cmin = 0;
                cmax = 3 * len - 1;
            } else if (k == 2) {
                if (max <= PDR[k - 1] + 3 * len) {
                    cmin = std::max(PDR[k - 2] + len, PDR[k - 1] + 3 * len - max);
                } else {
                    cmin = PDR[k - 2] + len;
                }
                cmax = PDR[k - 1] - 1;
            } else {
                if (max <= PDR[k - 1] + 3 * len) {
                    cmin = std::max(PDR[k - 3] + len, PDR[k - 1] + 3 * len - max);
                } else {
                    cmin = PDR[k - 3] + len;
                }
                cmax = PDR[k - 1] - 1;
            }
        } else {
            if (k == 1) {
                cmin = PDR[k - 1] + min - len;
                cmax = PDR[k - 1] + max - 1;
            } else {
                cmin = std::max(PDR[k - 1] - len + min, PDR[k - 2] + 2 * len);
                cmax = PDR[k - 1] + max - 1;
            }
            if (cmax >= size) {
                PDR.pop_back();
                break;
            }
        }
        PDR.push_back(greedy_random_between(cmin, cmax - len + 2));
    }
    return PDR;
}

std::vector<index_t> RiskOptimizer::random_search(std::size_t limit) {
    risk_t min = -1;
    std::vector<index_t> min_PDR;
    std::cout << std::setw(8) << "i" << std::setw(12) << "loss" << std::endl;
    for (std::size_t i = 0; i < limit; i++) {
        std::vector<index_t> PDR = random_PDR();
        risk_t temp = score(PDR, ALPHA);
        if (min < 0 || temp < min) {
            min = temp;
            min_PDR = PDR;
            std::cout << std::setw(8) << i << std::setw(12) << min << std::endl;
        }
    }
    return min_PDR;
}

index_t RiskOptimizer::greedy_random_between(index_t cmin, index_t cmax) {
    std::vector<std::pair<index_t, risk_t>> all_sum;
    for (index_t i = cmin; i < cmax; i++) {
        risk_t sum = 0;
        for (index_t j = i; j < i + len; j++) {
            sum += risk[j];
        }
        all_sum.push_back(std::make_pair(i, sum * sum));
    }
    std::sort(all_sum.begin(), all_sum.end(),
              [](const std::pair<index_t, risk_t>& a, const std::pair<index_t, risk_t>& b) {
                  return a.second < b.second;
              });
    index_t bound = (index_t)((cmax - cmin) * 0.3);
    if (bound == 0) {
        bound = 1;
    }
    return all_sum[random_between(0, bound)].first;
}

void RiskOptimizer::validate_PDR(std::vector<index_t> PDR) {
    if (args.pdr_search == "midpoint") {
        if (PDR.empty() || PDR.size() % 2) {
            throw std::runtime_error("Invalid PDR chain size");
        }
        std::vector<PDRLayoutWindow> windows;
        for (std::size_t i = 0; i < PDR.size(); i += 2) {
            windows.push_back(
                {PDR[i], std::int64_t(PDR[i]) + len, PDR[i + 1], std::int64_t(PDR[i + 1]) + len});
            const auto length = std::int64_t(PDR[i + 1]) + len - PDR[i];
            if (length < min || length > max || !left_valid(PDR[i]) || !right_valid(PDR[i + 1]) ||
                !has_in_range_pair(PDR[i], PDR[i + 1])) {
                throw std::runtime_error("PDR length/Primer3 feasibility constraint");
            }
        }
        const auto error = pdr_layout_error(windows, size, fumax, rumax);
        if (!error.empty()) {
            throw std::runtime_error("Invalid midpoint layout: " + error);
        }
        std::cout << "PDRs: " << PDR.size() << "\nuncovered: " << PDR.front() << " (front), "
                  << size - PDR.back() - len << " (rear)\n";
        return;
    }
    for (index_t i = 0; i < PDR.size(); i++) {
        const bool has_candidates = (i % 2 == 0) ? left_valid(PDR[i]) : right_valid(PDR[i]);
        if (!has_candidates) {
            std::cout << i << " " << PDR[i] << "\n";
        }
        assert(has_candidates);
        if (i % 2 == 0) {
            if (i == 0) {
                continue;
            } else if (i == 2) {
                assert(PDR[i] - PDR[i - 2] >= len);
            } else {
                assert(PDR[i] - PDR[i - 3] >= len);
            }
            index_t l = PDR[i + 1] - PDR[i];
            assert(l + len <= max);
            assert(l + len >= min);
        } else {
            if (i == PDR.size() - 1) {
                if (i >= 2) {
                    assert(PDR[i] - PDR[i - 2] >= len);
                }
            } else {
                assert(PDR[i] - PDR[i + 1] >= len);
            }
        }
    }
    std::cout << "PDRs: " << PDR.size() << std::endl;
    std::cout << "uncovered: " << PDR[0] << " (front), " << size - PDR[PDR.size() - 1] - len
              << " (rear)" << std::endl;
    assert(PDR[0] <= len * 2);
    // assert(size - PDR[PDR.size() - 1] <= 3 * len);
    assert(size - PDR[PDR.size() - 1] >= len);
}

risk_t RiskOptimizer::score(std::vector<index_t> PDR, risk_t alpha) {
    std::vector<risk_t> all_sum;
    if (uses_joint_objective()) {
        if (PDR.size() % 2) {
            throw std::invalid_argument("Joint PDR score requires complete left/right pairs");
        }
        for (std::size_t i = 0; i < PDR.size(); i += 2) {
            all_sum.push_back(joint_region_cost(PDR[i], PDR[i + 1]));
        }
        return joint_pdr_tail_score(std::move(all_sum), alpha);
    }
    for (index_t i = 0; i < PDR.size(); i++) {
        if (args.pdr_objective != "site-variation") {
            all_sum.push_back(window_cost(PDR[i], i % 2));
            continue;
        }
        risk_t sum = 0;
        for (index_t j = PDR[i]; j < PDR[i] + len; j++) {
            sum += risk[j];
        }
        all_sum.push_back(sum * sum);
    }
    std::sort(all_sum.begin(), all_sum.end());
    risk_t total = 0;
    for (index_t i = 0; i < std::ceil(alpha * PDR.size()); i++) {
        total += all_sum[PDR.size() - i - 1];
    }
    return total;
}

risk_t RiskOptimizer::opt(index_t f, index_t r, index_t f_, index_t r_, risk_t u, risk_t alpha) {
    if (r < r_ + len || r_ < f + len || f < f_ + len) {
        return INF;
    }
    key_t k = to_key(f, r, f_, r_);
    if (memo_umap.find(k) == memo_umap.end()) {
        risk_t min_risk;
        key_t min_key;
        if (f_ <= len * 2) {
            min_risk = joint_cost(f, r, u, alpha);
            min_risk = joint_cost(f_, r_, u, alpha, min_risk);
            min_key = 0;
        } else {
            min_risk = INF;
            for (index_t r__ = f_ + len; f >= r__ + len; r__++) {
                for (index_t f__ = (r__ >= max ? r__ - max : 0); r__ >= f__ + min; f__++) {
                    risk_t temp = opt(f_, r_, f__, r__, u, alpha);
                    if (temp < min_risk) {
                        min_risk = temp;
                        min_key = to_key(f_, r_, f__, r__);
                    }
                }
            }
            min_risk += joint_cost(f, r, u, alpha);
        }
        memo_umap[k] = min_risk;
        prev_umap[k] = min_key;
    }
    return memo_umap[k];
}

risk_t RiskOptimizer::top_k_opt(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha) {
    min_PDR.clear();
    memo_umap.clear();
    prev_umap.clear();
    risk_t min_risk = INF;
    key_t min_key = 0;
    for (index_t r = size - len * 3; r <= size - len; r++) {
        for (index_t f = (r >= max ? r - max : 0); r >= f + min; f++) {
            for (index_t r_ = f + len; r >= r_ + len; r_++) {
                for (index_t f_ = (r_ >= max ? r_ - max : 0); r_ >= f_ + min; f_++) {
                    risk_t temp = opt(f, r, f_, r_, u, alpha);
                    if (temp < min_risk) {
                        min_risk = temp;
                        min_key = to_key(f, r, f_, r_);
                    }
                }
            }
        }
    }
    while (min_key != 0) {
        index_t a, b, c, d;
        to_index(min_key, a, b, c, d);
        min_PDR.push_back(b);
        min_PDR.push_back(a);
        min_key = prev_umap[min_key];
        if (min_key == 0) {
            min_PDR.push_back(d);
            min_PDR.push_back(c);
        }
    }
    std::reverse(min_PDR.begin(), min_PDR.end());
    return min_risk;
}

risk_t RiskOptimizer::top_k_opt_fast(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha) {
    min_PDR.clear();
    prev_umap.clear();
    for (index_t i = 0; i < size; i++) {
        solution_vector[i].clear();
    }
    risk_t all_min_risk = INF;
    key_t all_min_key = 0;
    for (index_t r = max; r <= size - len; r++) {
        index_t f = r - max;
        for (index_t r_ = f + len; r_ <= r - len; r_++) {
            if (r_ < max) {
                continue;
            }
            index_t f_ = r_ - max;
            if (r < r_ + len || r_ < f + len || f < f_ + len) {
                continue;
            }
            if (!right_valid(r) || !right_valid(r_) || !left_valid(f) || !left_valid(f_) ||
                !has_in_range_pair(f, r) || !has_in_range_pair(f_, r_)) {
                continue;
            }
            key_t k = to_key_2(r, r_);
            risk_t min_risk;
            key_t min_key = 0;
            if (f_ <= fumax) {
                min_risk = joint_cost(f, r, u, alpha);
                min_risk = joint_cost(f_, r_, u, alpha, min_risk);
                min_key = 0;
            } else {
                min_risk = INF;
                index_t r__min = f_ + len, r__max = f - len;
                if (r__min < max) {
                    r__min = max;
                }
                if (r__min < f_ + len) {
                    r__min = f_ + len;
                }
                if (r__max > r_ - len) {
                    r__max = r_ - len;
                }
                if (r__min <= r__max) {
                    std::pair<index_t, risk_t> temp = solutions[r_]->range_query(r__min, r__max);
                    min_risk = temp.second;
                    min_key = to_key_2(r_, temp.first);
                }
                /*
                for (auto elem : solution_vector[r_]) {
                    index_t r__ = elem.first;
                    if (r__min <= r__ && r__ <= r__max) {
                        risk_t temp_risk = elem.second;
                        key_t temp_key = to_key_2(r_, r__);
                        if (temp_risk < min_risk) {
                            min_risk = temp_risk;
                            min_key = temp_key;
                        }
                    }
                }
                */
                min_risk += joint_cost(f, r, u, alpha);
            }
            solution_vector[r].push_back(std::make_pair(r_, min_risk));
            prev_umap[k] = min_key;
            if (r >= size - rumax) {
                if (min_risk < all_min_risk) {
                    all_min_risk = min_risk;
                    all_min_key = k;
                }
            }
        }
        solutions[r] = new BST(solution_vector[r]);
    }
    risk_t min_risk = all_min_risk;
    key_t min_key = all_min_key;
    while (min_key != 0) {
        index_t a, b, c, d;
        to_index_2(min_key, b, d);
        a = b - max;
        c = d - max;
        min_PDR.push_back(b);
        min_PDR.push_back(a);
        min_key = prev_umap.at(min_key);
        if (min_key == 0) {
            min_PDR.push_back(d);
            min_PDR.push_back(c);
        }
    }
    std::reverse(min_PDR.begin(), min_PDR.end());
    index_t i = min_PDR.size();
    for (index_t r = max; r <= size - len; r++) {
        delete solutions[r];
    }
    return min_risk;
}

risk_t RiskOptimizer::opt_m(index_t f, index_t r, risk_t u, risk_t alpha) {
    key_t k = to_key_2(r, f);
    if (memo_umap.find(k) == memo_umap.end()) {
        risk_t min_risk = INF;
        key_t min_key;
        if (f <= len * 2) {
            min_risk = min_key = 0;
        } else {
            index_t r_min = std::max(max, f + len), r_max = (f + r + len) / 2 - len;
            for (index_t r_ = r_min; r_ <= r_max; r_++) {
                index_t f_min = (r_ >= max ? r_ - max : 0);
                index_t f_max = std::min((r_ >= min ? r_ - min : 0),
                                         (2 * f >= len + r_ ? 2 * f - len - r_ : 0));
                for (index_t f_ = f_min; f_ <= f_max; f_++) {
                    key_t k_ = to_key_2(r_, f_);
                    risk_t temp = opt_m(f_, r_, u, alpha);
                    if (temp < min_risk) {
                        min_risk = temp;
                        min_key = k_;
                    }
                }
            }
        }
        min_risk += joint_cost(f, r, u, alpha);
        memo_umap[k] = min_risk;
        prev_umap[k] = min_key;
    }
    return memo_umap[k];
}

risk_t RiskOptimizer::top_k_opt_m(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha) {
    min_PDR.clear();
    memo_umap.clear();
    prev_umap.clear();
    risk_t min_risk = INF;
    key_t min_key = 0;
    for (index_t r = size - len * 3; r <= size - len; r++) {
        for (index_t f = (r >= max ? r - max : 0); r >= f + min; f++) {
            risk_t temp = opt_m(f, r, u, alpha);
            if (temp < min_risk) {
                min_risk = temp;
                min_key = to_key_2(r, f);
            }
        }
    }
    while (min_key != 0) {
        index_t a, b;
        to_index_2(min_key, b, a);
        min_PDR.push_back(b);
        min_PDR.push_back(a);
        min_key = prev_umap[min_key];
    }
    std::reverse(min_PDR.begin(), min_PDR.end());
    return min_risk;
}

risk_t RiskOptimizer::top_k_opt_mi(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha) {
    min_PDR.clear();
    memo_umap.clear();
    prev_umap.clear();
    risk_t all_min_risk = INF;
    key_t all_min_key = 0;
    for (index_t r = max; r <= size - len; r++) {
        for (index_t f = (r >= max ? r - max : 0); r >= f + min; f++) {
            risk_t min_risk = INF;
            key_t min_key = 0, k = to_key_2(r, f);
            if (f <= len * 2) {
                min_risk = min_key = 0;
            } else {
                index_t r_min = std::max(max, f + len), r_max = (f + r + len) / 2 - len;
                for (index_t r_ = r_min; r_ <= r_max; r_++) {
                    index_t f_min = (r_ >= max ? r_ - max : 0);
                    index_t f_max = std::min((r_ >= min ? r_ - min : 0),
                                             (2 * f >= len + r_ ? 2 * f - len - r_ : 0));
                    for (index_t f_ = f_min; f_ <= f_max; f_++) {
                        key_t k_ = to_key_2(r_, f_);
                        const auto previous = memo_umap.find(k_);
                        risk_t temp = previous == memo_umap.end() ? INF : previous->second;
                        if (temp < min_risk) {
                            min_risk = temp;
                            min_key = k_;
                        }
                    }
                }
            }
            min_risk += joint_cost(f, r, u, alpha);
            memo_umap[k] = min_risk;
            prev_umap[k] = min_key;
            if (r >= size - len * 3) {
                if (min_risk < all_min_risk) {
                    all_min_risk = min_risk;
                    all_min_key = k;
                }
            }
        }
    }
    risk_t min_risk = all_min_risk;
    key_t min_key = all_min_key;
    while (min_key != 0) {
        index_t a, b;
        to_index_2(min_key, b, a);
        min_PDR.push_back(b);
        min_PDR.push_back(a);
        min_key = prev_umap.at(min_key);
    }
    std::reverse(min_PDR.begin(), min_PDR.end());
    return min_risk;
}

risk_t RiskOptimizer::top_k_opt_mi_fast(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha) {
    min_PDR.clear();
    prev_umap.clear();

    const index_t r_first = max;
    const index_t r_last = size >= len ? size - len : 0;
    if (r_first > r_last) {
        return INF;
    }

    if (!midpoint_rmq_) {
        midpoint_rmq_ = std::make_unique<MidpointRMQ2D<risk_t, key_t>>(r_first, r_last, min, max);
    }
    midpoint_rmq_->reset();

    risk_t all_min_risk = INF;
    key_t all_min_key = 0;

    const index_t terminal_r = size > rumax ? size - rumax : 0;
    for (index_t r = r_first; r <= r_last; ++r) {
        const index_t f_first = r - max;
        const index_t f_last = r - min;

        for (index_t f = f_first; f <= f_last; ++f) {
            if (!right_valid(r) || !left_valid(f) || !has_in_range_pair(f, r)) {
                continue;
            }

            risk_t min_risk = INF;
            key_t min_key = 0;
            key_t k = to_key_2(r, f);

            if (f <= fumax) {
                min_risk = 0;
            } else {
                const index_t pred_r_min = std::max(max, f + len);
                const index_t half_sum = (f + r + len) / 2;
                if (half_sum >= len && 2 * f >= len) {
                    const index_t pred_r_max = half_sum - len;
                    const index_t midpoint_sum_max = 2 * f - len;
                    const auto best =
                        midpoint_rmq_->query(pred_r_min, pred_r_max, midpoint_sum_max);
                    if (best.valid) {
                        min_risk = best.value;
                        min_key = best.key;
                    }
                }
            }

            if (min_risk >= INF) {
                continue;
            }
            min_risk += joint_cost(f, r, u, alpha);
            prev_umap[k] = min_key;

            midpoint_rmq_->insert(r, r + f, min_risk, k);

            if (r >= terminal_r) {
                if (min_risk < all_min_risk) {
                    all_min_risk = min_risk;
                    all_min_key = k;
                }
            }
        }
    }

    // traceback
    key_t min_key = all_min_key;
    while (min_key != 0) {
        index_t a, b;
        to_index_2(min_key, b, a);
        min_PDR.push_back(b);
        min_PDR.push_back(a);
        min_key = prev_umap.at(min_key);
    }
    std::reverse(min_PDR.begin(), min_PDR.end());
    return all_min_risk;
}

std::vector<index_t> RiskOptimizer::search(risk_t lower, risk_t upper, risk_t eps) {
    const auto search_started = std::chrono::steady_clock::now();
    if (uses_joint_objective()) {
        lower = 0;
        upper = 1;
        eps = 1e-6;
        std::cout
            << "Joint PDR threshold search: [0,1], tolerance 1e-6; one loss per region pair\n";
    }
    const int TW = 8 + 12 + 12 + 12 + 12; // = 56
    std::cout << "Search for optimal PDR...\n"
              << std::string(TW, '-') << "\n"
              << std::right << std::setw(8) << "iter" << std::setw(12) << "u'" << std::setw(12)
              << "loss'" << std::setw(12) << "loss" << std::setw(12) << "amplicons"
              << "\n"
              << std::string(TW, '-') << "\n";

    max -= len;
    min -= len;
    midpoint_rmq_.reset();
    std::vector<index_t> min_PDR, final_PDR, temp_PDR;
    risk_t alpha = ALPHA, l = lower, r = upper;

    // A global count statistic does not guarantee that a complete alternating
    // left/right PDR chain is feasible at that minimum. Test graph feasibility
    // once before the numerical search. Adaptive minima may be relaxed, but an
    // explicit user minimum remains a strict constraint.
    auto find_feasible_chain = [&]() {
        min_PDR.clear();
        const risk_t probe_u = (lower + upper) / 2;
        if (min == max) {
            top_k_opt_fast(probe_u, min_PDR, alpha);
        } else {
            top_k_opt_mi_fast(probe_u, min_PDR, alpha);
        }
        return !min_PDR.empty();
    };

    bool feasible = find_feasible_chain();
    if (!feasible && args.pdr_min_candidates == 0) {
        const index_t initial_left = left_min_candidates;
        const index_t initial_right = right_min_candidates;
        while (!feasible && (left_min_candidates > 1 || right_min_candidates > 1)) {
            if (left_min_candidates > 1) {
                --left_min_candidates;
            }
            if (right_min_candidates > 1) {
                --right_min_candidates;
            }
            feasible = find_feasible_chain();
        }
        if (feasible) {
            std::cout << "Adaptive feasibility minimum relaxed for a complete PDR "
                         "chain: left "
                      << initial_left << " -> " << left_min_candidates << ", right "
                      << initial_right << " -> " << right_min_candidates << "\n\n";
        }
    }

    if (!feasible) {
        max += len;
        min += len;
        std::string message = "no complete PDR chain satisfies the Primer3 candidate "
                              "constraints (left >= " +
                              std::to_string(left_min_candidates) +
                              ", right >= " + std::to_string(right_min_candidates) + ")";
        if (args.pdr_min_candidates > 0) {
            message += "; reduce --pdr-min-candidates or use 0 for adaptive mode";
        } else {
            message += "; no complete chain exists even with one candidate per side";
        }
        throw std::runtime_error(message);
    }

    // Feasibility probes must not compete with the logged search iterations.
    min_PDR.clear();
    index_t retained_iteration = 0;
    risk_t retained_u = 0;

    for (index_t i = 1; r - l > eps; i++) {
        risk_t u = (l + r) / 2, temp;
        if (min == max) {
            temp = top_k_opt_fast(u, min_PDR, alpha);
        } else {
            temp = top_k_opt_mi_fast(u, min_PDR, alpha);
        }

        if (final_PDR.size() == 0 || score(min_PDR, alpha) < score(final_PDR, alpha)) {
            final_PDR = min_PDR;
            retained_iteration = i;
            retained_u = u;
        }

        risk_t grad;
        if (uses_joint_objective()) {
            grad = alpha * (min_PDR.size() / 2);
            for (std::size_t j = 0; j < min_PDR.size(); j += 2) {
                if (u < joint_region_cost(min_PDR[j], min_PDR[j + 1])) {
                    grad--;
                }
            }
        } else {
            grad = alpha * min_PDR.size();
            for (index_t j = 0; j < min_PDR.size(); ++j) {
                if (u < legacy_region_cost(min_PDR[j], 0, 0, j % 2)) {
                    grad--;
                }
            }
        }
        (grad < 0 ? l : r) = u;

        std::cout << std::right << std::setw(8) << i << std::setw(12) << u << std::setw(12) << temp
                  << std::setw(12) << score(min_PDR, alpha) << std::setw(12) << min_PDR.size() / 2
                  << "\n";
    }

    std::cout << std::string(TW, '-') << "\n";
    max += len;
    min += len;
    std::cout << "Search completed!\n\n";
    if (retained_iteration) {
        std::ostringstream retained;
        retained << std::setprecision(std::numeric_limits<double>::max_digits10)
                 << "Retained PDR solution: iteration " << retained_iteration << "; u "
                 << retained_u << "; amplicons " << final_PDR.size() / 2 << "; loss "
                 << score(final_PDR, alpha) << "\n";
        std::cout << retained.str();
    }
    if (uses_joint_objective()) {
        std::cout << "Joint PDR scoring: " << joint_quality_cache_.size() << " region pairs, "
                  << pair_quality_cache_.size() << " unique primer-pair evaluations, "
                  << pair_bounds_pruned_ << " candidate combinations skipped by exact bounds; "
                  << std::chrono::duration<double>(std::chrono::steady_clock::now() -
                                                   search_started)
                         .count()
                  << " s\n";
    }
    return final_PDR;
}
