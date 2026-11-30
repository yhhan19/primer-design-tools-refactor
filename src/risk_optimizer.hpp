#pragma once
#include "utility.hpp"
#include "bst.hpp"
#include "rmq2d.hpp"
#include "primer_quality.hpp"

class RiskOptimizer {
public:
    RiskOptimizer(std::vector<std::string>& labels, std::vector<std::string>& data, index_t len,
                  index_t min, index_t max, index_t fumax, index_t rumax, const Args& args);
    RiskOptimizer(std::vector<risk_t> input, index_t len, index_t min, index_t max);
    ~RiskOptimizer();
    std::vector<index_t> random_search(std::size_t limit);
    std::vector<index_t> search(risk_t l, risk_t r, risk_t eps);
    void validate_PDR(std::vector<index_t>);
    risk_t score(std::vector<index_t> PDR, risk_t alpha);
    void write_objective_report(const std::string& path,
                                const std::vector<index_t>& selected) const;

private:
    // Core risk component calculation functions
    double calculate_nucleotide_diversity(const std::vector<char>& bases);
    double calculate_gap_penalty(const std::vector<char>& position_data);
    double calculate_ambiguity_penalty(const std::vector<char>& position_data);
    double calculate_shannon_entropy(const std::vector<char>& bases);
    double calculate_conservation_score(const std::vector<char>& bases);

    // Window-based risk component calculation functions
    double calculate_gc_content_deviation(const std::vector<std::string>& sequences,
                                          size_t position, int window_size);
    double calculate_local_complexity(const std::vector<std::string>& sequences, size_t position,
                                      int window_size);
    double calculate_indel_risk(const std::vector<std::string>& sequences, size_t position,
                                int window_size);

    // Advanced primer-specific risk component calculation functions
    double calculate_tm_stability_risk(const std::vector<char>& valid_bases,
                                       const std::vector<std::string>& sequences, size_t position,
                                       int window_size);
    double calculate_secondary_structure_risk(const std::vector<char>& valid_bases,
                                              const std::vector<std::string>& sequences,
                                              size_t position, int window_size);

    // Main comprehensive risk computation function
    std::vector<risk_t> compute_risk(const std::vector<std::string>& sequences);

    // Risk weights structure
    struct RiskWeights {
        double diversity = 1.0;
        double gaps = 1.0;
        double ambiguity = 1.0;
        double entropy = 0.0;
        double conservation = 0.0;
        double gc_deviation = 0.0;
        double complexity = 0.5;
        double indels = 0.0;
        double tm_stability = 0.0;
        double secondary_structure = 0.0;
    };

    std::string tmpl;
    std::unordered_map<key_t, risk_t> memo_umap;
    std::unordered_map<key_t, key_t> prev_umap;
    std::vector<std::pair<index_t, risk_t>>* solution_vector;
    std::vector<index_t> left_valid_results;
    std::vector<index_t> right_valid_results;
    std::vector<std::vector<std::size_t>> left_starts_by_pdr;
    std::vector<std::vector<std::size_t>> right_ends_by_pdr;
    index_t left_min_candidates = 1;
    index_t right_min_candidates = 1;
    std::vector<PDRCandidateSummary> left_quality_, right_quality_;
    std::vector<PDRPrimerProfile> primer_profiles_;
    std::vector<std::vector<std::size_t>> left_profile_ids_, right_profile_ids_;

    struct PrimerPairKeyHash {
        std::size_t operator()(const std::pair<std::size_t, std::size_t>& key) const noexcept {
            const auto h = std::hash<std::size_t>{}(key.first);
            return h ^ (std::hash<std::size_t>{}(key.second) + 0x9e3779b9U + (h << 6) + (h >> 2));
        }
    };

    mutable std::unordered_map<std::pair<std::size_t, std::size_t>, PrimerQuality,
                               PrimerPairKeyHash>
        pair_quality_cache_;
    mutable std::size_t pair_bounds_pruned_ = 0;
    mutable std::map<std::pair<index_t, index_t>, PDRCandidateSummary> joint_quality_cache_;
    bool uses_joint_objective() const;
    const PDRCandidateSummary& joint_summary(index_t f, index_t r) const;
    risk_t joint_region_cost(index_t f, index_t r) const;
    BST** solutions;
    index_t size, len, min, max, fumax, rumax;
    risk_t *risk, *prefix_sum;
    Args args;
    void build_primer3_candidate_counts(const std::vector<std::string>& sequences);
    std::vector<index_t> random_PDR();
    index_t greedy_random_between(index_t cmin, index_t cmax);
    risk_t opt(index_t f, index_t r, index_t pf, index_t pr, risk_t u, risk_t alpha);
    risk_t window_cost(index_t p, bool right) const;
    // Deprecated single-region scoring; DP transitions must use joint_cost().
    // Retained for behavior-compatible joint scoring and threshold gradients.
    risk_t legacy_region_cost(index_t p, risk_t u, risk_t alpha, bool right = false);
    risk_t joint_cost(index_t f, index_t r, risk_t u, risk_t alpha, risk_t accumulated = 0);
    bool left_valid(index_t p) const;
    bool right_valid(index_t p) const;
    bool has_in_range_pair(index_t left_pdr, index_t right_pdr) const;
    risk_t top_k_opt(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha);
    risk_t top_k_opt_fast(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha);
    risk_t opt_m(index_t f, index_t r, risk_t u, risk_t alpha);
    risk_t top_k_opt_m(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha);
    bool valid(index_t f, index_t r, index_t f_, index_t r_);
    risk_t top_k_opt_mi(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha);

    std::unique_ptr<MidpointRMQ2D<risk_t, key_t>> midpoint_rmq_;
    risk_t top_k_opt_mi_fast(risk_t u, std::vector<index_t>& min_PDR, risk_t alpha);
};
