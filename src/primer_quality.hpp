#pragma once
#include "utility.hpp"

struct PrimerSiteQuality {
    bool known = false, passing = false, exact_3prime_match = false;
    double bound_fraction = 0; // 0 when the 3-prime window fails its mismatch limit.
    double coverage_score = 0; // mismatch_tier_score for this sequence.
};

struct PDRPrimerProfile {
    std::size_t start = 0, end = 0;
    bool binding_evaluated = false;
    double mean_bound_fraction = 0; // Exact upper bound on any partner score.
    double mean_coverage_score = 0; // Same bound for the coverage objective.
    std::vector<PrimerSiteQuality> sites;
};

struct PrimerQuality {
    double coverage = 0;
    double exact_3prime_match = 0;
    double mean_bound_fraction = 0;
    double known_fraction = 0;
    bool binding_evaluated = false;
    // Last, so existing aggregate initializers keep their field order.
    double coverage_score = 0; // Mean over MSA rows of min(left, right) tier score.
};

// Individual-primer MSA metrics. Binding is deliberately ungated by mismatch
// counts so it remains a continuous experimental score, not a pass probability.
class PrimerQualityEvaluator {
public:
    PrimerQualityEvaluator(const std::vector<std::string>& sequences, const Args& args,
                           bool binding);
    PrimerQuality evaluate(const Oligo& primer, bool right);
    PDRPrimerProfile profile(const Oligo& primer, bool right);

    std::size_t binding_calculation_count() const { return binding_cache_.size(); }

private:
    const std::vector<std::string>& sequences_;
    const Args& args_;
    bool binding_;
    std::map<std::pair<std::string, std::string>, double> binding_cache_;
};

struct PDRCandidateSummary {
    std::size_t candidates = 0, used = 0;
    double quality = 0, coverage = 0, exact_3prime_match = 0, bound_fraction = 0,
           known_fraction = 0, coverage_score = 0;
    bool binding_evaluated = false;
};

// Mean of the best N candidates under `objective`: primer-coverage, primer-binding,
// pair-binding (joint bound fraction) or coverage (joint tier score). Missing slots
// contribute zero quality; enough
// Primer3 candidates are still required separately by PDR feasibility.
PDRCandidateSummary summarize_pdr_candidates(std::vector<PrimerQuality> candidates,
                                             std::size_t count, const std::string& objective);

// Join on the same alignment row; binding is deliberately ungated.
PrimerQuality joint_primer_quality(const PDRPrimerProfile& left, const PDRPrimerProfile& right);

// Fractional worst tail: exactly min_u sum(max(R-u,0)+alpha*u).
risk_t joint_pdr_tail_score(std::vector<risk_t> losses, risk_t alpha);
