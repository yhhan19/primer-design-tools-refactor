#pragma once

#include <cstring>
#include <string>
#include <vector>
#include <fstream>
#include <iostream>
#include <sstream>
#include <unordered_map>
#include <unordered_set>
#include <cassert>
#include <chrono>
#include <algorithm>
#include <condition_variable>
#include <cstddef>
#include <deque>
#include <mutex>
#include <thread>
#include <stdexcept>
#include <cmath>
#include <ctime>
#include <cctype>
#include <iomanip>
#include <iterator>
#include <limits>
#include <numeric>
#include <atomic>
#include <set>
#include <map>
#include <future>
#include <filesystem>
#include <memory>
#include <cstdint>
#include <random>
#include <optional>

namespace fs = std::filesystem;

extern "C" {
#include "thal.h"
#include "libprimer3.h"
#include "p3_seq_lib.h"
#include "oligotm.h"
}

#define key_t    uint64_t
#define index_t  uint32_t
#define risk_t   double
#define weight_t double

#define ALPHA 0.1
#define INF   1e18

#define ALPHABET_SIZE 128
#define KELVIN_ZERO   -273.15

#ifndef PRIMER3_PATH
#define PRIMER3_PATH "./primer3"
#endif

struct DimerPartner {
    std::string primer_name;
    double dg;
    bool self = false;  // The primer's own self-dimer: listed once, not at two endpoints.
};

struct PrimerDimerRisk {
    std::optional<double> cutoff;
    std::vector<DimerPartner> partners;
    std::optional<double> worst_dg; // All selected same-pool partners, independent of cutoff.
    std::string worst_partner;
    // worst_dg and cutoff as bound fractions at --dimer-min-temp and --dna (as
    // --dimer-bound-cutoff); set with worst_dg.
    std::optional<double> worst_fraction;
    std::optional<double> cutoff_fraction;
    // This primer's share of its pool's dimer load (sum of bound fractions over all
    // same-pool interactions) and forbidden 3' count: half of each pair, all of its
    // self-dimer. Summed over a pool they give the selection's tie-break terms.
    double load_share = 0;
    double forbidden_share = 0;
};

// Dimer-load tie-break of min-affected-primers: load compared in log10 bands.
constexpr double kDimerLoadBandDecades = 0.5;
inline double dimer_load_band(double load) {
    return std::floor(std::log10(std::max(load, 1e-12)) / kDimerLoadBandDecades);
}

struct Oligo {
    std::string seq;
    int start;
    int length;
    double tm;
    double gc;

    PrimerDimerRisk dimer_risk;
};

struct PairMsaMetrics {
    double joint_coverage = 0;
    double joint_3prime_match = 0;
    // Mean over all MSA rows of min(left fraction, right fraction).
    // Unknown rows or rows failing either terminal mismatch limit contribute 0.
    double joint_bound_fraction = 0;
    double binding_temperature_c = 0;
    double binding_concentration_nM = 0;
    double unknown_fraction = 1;
    std::size_t sequence_count = 0;
    // Mean over all MSA rows of min(left, right) mismatch-tier score
    // (see mismatch_tier_score); unknown rows contribute 0. Last, so aggregate
    // initializers of the fields above keep their order.
    double joint_coverage_score = 0;
    // Mean over all MSA rows of each primer's own bound fraction (same 3-prime gating
    // and unknown handling as joint_bound_fraction). Reported only; ranking uses the
    // per-row minimum above.
    double left_bound_fraction = 0;
    double right_bound_fraction = 0;
    // Best values among the target's candidate pairs offered to the dimer selection
    // (set on the selected pair only): what the selection could have had.
    double best_left_bound_fraction = 0;
    double best_right_bound_fraction = 0;
    double best_joint_bound_fraction = 0;
};

struct PrimerResult {
    PairMsaMetrics msa;
    Oligo left, right;
    std::size_t product_size = 0;
    index_t pdr_left = 0;
    index_t pdr_right = 0;
    std::size_t segment_id = 0;
    std::size_t pool = 0;
};

struct PrimerOutput {
    bool pairs_required = false; // When set, only combinations in pairs may be selected.
    std::vector<PrimerResult> pairs;
    std::vector<Oligo> left_oligos;
    std::vector<Oligo> right_oligos;
    index_t pdr_left = 0;
    index_t pdr_right = 0;
    std::size_t segment_id = 0;
};

struct Result {
    std::string label;
    std::string data;
    std::string ref_label;
    std::string ref_seq;
    std::size_t ref_index;
    std::size_t flag;
    double dg;
};

struct Args {
    std::string log_file;
    std::string console_mode = "auto";
    bool separate_svgs = false;  // Keep per-figure SVGs instead of only <output>.svg
    // std::string mode;

    std::string input_file;
    std::string output_file;
    std::string ref_file;
    std::string rate_file;

    std::size_t len_amp = 420;
    std::size_t len_amp_min = 252;
    std::size_t len_PDR = 40;
    std::size_t pdr_min_candidates = 0;  // 0 = adaptive
    std::string pdr_search = "midpoint"; // fixed or midpoint
    std::string pdr_objective = "pair-binding";
    std::size_t pdr_top_primers = 5;
    std::size_t pdr_top_pairs = 5;
    std::size_t len_ru = 80;
    std::size_t len_fu = 80;
    double u_max = 10000;
    double u_min = 0.1;

    std::size_t iter = 5000; // main dimer SA proposals per restart (--dimer-iterations)
    std::size_t dimer_restarts = 400;
    std::size_t seed = 42;

    std::string off_target_mode = "paired";
    std::size_t off_target_amp_min = 1;
    std::size_t off_target_amp_max = 1000;
    std::size_t kmer_len = 8;
    std::size_t threshold = 4;
    std::size_t nthreads = 8;
    std::size_t block_size = 1 << 27;
    std::size_t chunk_size = (std::size_t)1e8;

    std::size_t p3_opt_size = 20;
    std::size_t p3_min_size = 18;
    std::size_t p3_max_size = 25;
    double p3_opt_tm = 60.0;
    double p3_min_tm = 57.0;
    double p3_max_tm = 63.0;
    double p3_min_gc = 40.0;
    double p3_max_gc = 60.0;
    std::size_t num_return = 5;
    double pair_bound_relative_min = 0.5;
    // Optional safety cap on pairs retained per PDR after the relative-bound filter;
    // 0 = no cap (all eligible pairs). Replaces pair_keep_percent/pair_min_return.
    std::size_t pair_max_return = 0;
    std::size_t pair_max_mismatches = 2;
    std::size_t pair_max_3prime_mismatches = 0;
    std::size_t pair_3prime_window = 5;

    double mv = 50.0;
    double dv = 1.5;
    double dntp = 0.6;
    double dna_conc = 200.0;

    double dg_thres = -15000;
    double temp = 37.0;
    // Primer/target binding temperature (annealing) for pair MSA scoring and the
    // binding PDR objectives; --off-target-temp keeps its off-target uses.
    double binding_temp = 60.0;
    // Dimer window defaults to 58-62 C, independently of non-dimer temp.
    static constexpr double default_dimer_dg_cutoff = -3000.0; // cal/mol
    // Default cutoff objectives threshold, as equilibrium fraction bound (0.01%).
    static constexpr double default_dimer_bound_cutoff = 0.0001;
    std::string dimer_methods = "min-affected-primers";
    bool expand_affected_pdrs = true;
    std::size_t pdr_expansion_bases = 20;
    std::size_t pdr_expansion_rounds = 1;
    // Binding search after the dimer rounds (0 = off): binary-search the largest relative
    // binding floor tau with a clean panel, then widen the PDRs blocking tau + resolution;
    // this many widenings at most.
    std::size_t pdr_expansion_binding_rounds = 0;
    // Binary-search resolution of tau (stop when hi - lo <= this; also the blocking probe).
    double pdr_expansion_binding_resolution = 0.05;
    // Non-optimized benchmark panel instead of the design stages: "off" or "greedy"
    // (benchmark/naive_panel.py's greedy walk, Primer3's top pair at each step).
    std::string baseline = "off";
    std::size_t dimer_landscape_points = 0;
    bool dimer_landscape_adaptive = false;
    bool landscape_only = false;
    std::size_t dimer_landscape_restarts = 200;
    std::size_t dimer_landscape_iterations = 1000;
    double dimer_landscape_min = -5000;
    double dimer_landscape_max = -2000;
    std::string dimer_start_prefix;
    std::string dimer_cache = "auto";
    std::string dimer_select;              // Empty selects the first listed method.
    std::optional<double> dimer_dg_cutoff; // cal/mol
    // Fraction bound in (0,1). When set, dimer_dg_cutoff is derived from it after
    // validation; the later of the two options given wins.
    std::optional<double> dimer_bound_cutoff;
    double dimer_bad_percent =
        1.0; // Percentage of selected pool edges allowed below the rank threshold.
    // Dimer edge weight: "topology" (default) = min(dG_any, dG_3'-anchored - RT ln
    // lambda_linear), equal to dG_any at lambda_linear = 1; "best-structure" = libthal
    // best-structure dG only (experimental; formerly "any"). Amplifiable 3' matches
    // are excluded by the hard rules below. See Thal.
    std::string dimer_weight = "topology";
    double dimer_lambda_linear = 1.0;
    // Hard 3' sequence rules (0 = off): forbid perfect 3'-3' matches of >= N nt, and
    // 3'-3' overlaps of >= W nt with <= 1 mismatch. Forbidden pairs get an infinite-like
    // penalty in selection; self-matches drop the candidate.
    std::size_t dimer_forbid_3prime_match = 3;
    std::size_t dimer_forbid_3prime_mismatch = 5;
    std::optional<double> dimer_temp_min = 58.0;
    std::optional<double> dimer_temp_max = 62.0;

    // Experimental/ablation settings (comparison objectives, legacy layouts,
    // landscape analysis, internal tuning) are rejected unless this is set.
    bool experimental = false;

    bool help = false;
    bool help_all = false;
};

struct SegmentContext {
    std::string name;
    std::vector<std::string> labels, sequences;
    std::string tmpl;
    std::vector<index_t> pdr_regions;
    std::vector<std::size_t> pdr_region_lengths;
    std::vector<PrimerOutput> candidate_primers, filtered_primers;
    std::vector<Result> off_target_hits;
};

struct PipelineContext {
    Args args;
    std::vector<SegmentContext> segments;

    // flat members — stages use these directly, unchanged
    std::string tmpl;
    std::vector<std::string> labels, sequences;
    std::vector<index_t> pdr_regions;
    std::vector<PrimerOutput> candidate_primers, filtered_primers;
    std::vector<Result> off_target_hits;

    // global
    std::vector<index_t> dimer_solution;
    std::vector<std::size_t> pdr_region_lengths; // Optional per-window generation lengths.
    std::vector<PrimerResult> solution_primers;

    void load_segment(std::size_t i) {
        current_seg_ = i;
        auto& seg = segments[i];
        tmpl = seg.tmpl;
        labels = seg.labels;
        sequences = seg.sequences;
        pdr_regions = seg.pdr_regions;
        pdr_region_lengths = seg.pdr_region_lengths;
        candidate_primers = seg.candidate_primers;
        filtered_primers = seg.filtered_primers;
        off_target_hits = seg.off_target_hits;
    }

    void save_segment() {
        auto& seg = segments[current_seg_];
        seg.tmpl = tmpl;
        seg.labels = labels;
        seg.sequences = sequences;
        seg.pdr_regions = pdr_regions;
        seg.pdr_region_lengths = pdr_region_lengths;
        seg.candidate_primers = candidate_primers;
        seg.filtered_primers = filtered_primers;
        seg.off_target_hits = off_target_hits;
    }

    std::size_t current_seg_id() const { return current_seg_; }

private:
    std::size_t current_seg_ = 0;
};

std::size_t read_fasta(const std::string& file_name, std::vector<std::string>& labels,
                       std::vector<std::string>& data);

void write_fasta(const std::string& filename, const std::vector<std::string>& headers,
                 const std::vector<std::string>& sequences, int line_width);

void char_freq(const std::string& seq);

std::size_t read_rate(std::string filename, std::vector<risk_t>& input);

std::size_t read_rate_2(std::string filename, std::vector<risk_t>& input, std::string& ref);

std::size_t read_rate_ref(std::string filename, std::vector<risk_t>& input, std::string& ref);

void write_results(const std::string& output_file, const std::vector<Result>& results,
                   const std::vector<std::string>& labels);

void test_primer3();

key_t to_key(index_t f, index_t r, index_t f_, index_t r_);
void to_index(key_t k, index_t& f, index_t& r, index_t& f_, index_t& r_);

key_t to_key_2(index_t r, index_t r_);
void to_index_2(key_t k, index_t& r, index_t& r_);

bool is_ws(char c);
char comp(char c);
std::string revcomp(const std::string& s);
bool is_gc(char c);

std::string display_PDR(std::vector<index_t> PDR);

std::unordered_map<std::string, std::vector<Result>>
group_by_label(const std::vector<Result>& results);

std::vector<risk_t> random_risk(std::size_t size);

// Process-wide pseudo-random stream (std::mt19937_64). The engine and the
// derivations below are fully specified, so a seed reproduces the same draws
// on every compiler and standard library. Not thread-safe: use from one thread.
void seed_random(std::uint64_t seed);
std::uint64_t random_u64();
// Uniform integer in the inclusive range [min, max]; requires min <= max.
std::size_t random_between(std::size_t min, std::size_t max);
// Uniform double in [0, 1) with 53 random bits.
double random_unit();

std::string msa_consensus(const std::vector<std::string>& msa);

void display_primer_output(const PrimerOutput& out);

void convert(const std::vector<PrimerOutput>& primer_output, std::vector<std::string>& labels,
             std::vector<std::string>& sequences);

Oligo extract_oligo(const primer_rec& p, const char* sequence, bool is_right);

PrimerOutput extract_all(const p3retval* retval, const seq_args* sa);

void print_solution(const std::vector<PrimerResult>& solution);

void save_solution(std::vector<SegmentContext>& seg, std::vector<PrimerResult>& solution,
                   const std::string& filename);
void annotate_solution_dimers(const std::vector<SegmentContext>& segments,
                              std::vector<PrimerResult>& solution, double cutoff, double min_c,
                              double max_c, const std::string& output_prefix);

void save_coverage_report(const std::vector<SegmentContext>& segments,
                          const std::vector<PrimerResult>& solution,
                          const std::string& output_prefix);

// Stack every <output_prefix>.*.svg written at or after `since` into one
// <output_prefix>.svg. The per-figure files are removed unless keep_parts is set.
void bundle_svgs(const std::string& output_prefix, fs::file_time_type since, bool keep_parts);

bool same_oligo(const Oligo& a, const Oligo& b);

struct PairingStats {
    std::size_t combinations = 0;
    std::size_t accepted = 0;
};

PairingStats build_candidate_pairs(PrimerOutput& output, const std::string& target,
                                   const Args& args);
void retain_surviving_pairs(PrimerOutput& output);
void score_candidate_pairs_msa(PrimerOutput& output, const std::vector<std::string>& sequences,
                               const Args& args);

struct PrimerVariantMatch {
    bool known = true;
    std::size_t mismatches = 0, terminal_mismatches = 0;
};

PrimerVariantMatch assess_primer_variant(const Oligo& primer, const std::string& variant,
                                         bool right, std::size_t terminal_window);
// Per-sequence primer score for the coverage objective: 0 when the site fails the
// mismatch limits (--pair-max-mismatches, --pair-max-3prime-mismatches), otherwise
// 1 - w(m) with w(0) = 0 and w(m) = min(1, 0.05 * 4^(m-1)): 1, 0.95, 0.8 for m = 0, 1, 2.
// Larger m (0.2 at 3, 0 from 4) is reached only if --pair-max-mismatches is raised.
// Primary score for --pdr-objective coverage; pair-binding uses it only as a tie-break.
double mismatch_tier_score(const PrimerVariantMatch& match, const Args& args);
// Pair ranking key used by retention, chosen by --pdr-objective: pair-binding ranks by
// joint bound fraction, coverage by joint coverage score, other objectives by joint
// coverage, then joint bound fraction (exact 3-prime match is reported, not ranked).
bool pair_msa_ranks_before(const PrimerResult& a, const PrimerResult& b,
                           const std::string& objective);
double pair_msa_bound_cutoff(const std::vector<PrimerResult>& pairs, const Args& args);
bool pair_msa_bound_eligible(const PrimerResult& pair, double cutoff);
std::size_t retain_candidate_pairs_msa(PrimerOutput& output, const Args& args);
std::string pair_msa_retention_reason(const std::vector<PrimerResult>& ranked, std::size_t kept,
                                      std::size_t rank, double relative_cutoff = 0,
                                      const std::string& objective = "site-variation");
void print_pair_msa_ranking(std::ostream& out, const std::vector<PrimerResult>& ranked,
                            std::size_t kept, const Args& args, const std::string& report_path);

struct RemovalSets {
    std::set<int> remove_pair_F, remove_pair_R, remove_left, remove_right;
    std::size_t num_return;

    bool all_removed(const PrimerOutput& original) const {
        size_t kept_left = original.left_oligos.size() - remove_left.size();
        size_t kept_right = original.right_oligos.size() - remove_right.size();
        if (original.pairs_required) {
            bool any_pair = false;
            for (const auto& pair : original.pairs) {
                bool left = false, right = false;
                for (std::size_t i = 0; i < original.left_oligos.size(); ++i) {
                    if (!remove_left.count(i) && same_oligo(pair.left, original.left_oligos[i])) {
                        left = true;
                    }
                }
                for (std::size_t i = 0; i < original.right_oligos.size(); ++i) {
                    if (!remove_right.count(i) &&
                        same_oligo(pair.right, original.right_oligos[i])) {
                        right = true;
                    }
                }
                any_pair = any_pair || (left && right);
            }
            if (!any_pair) {
                return true;
            }
        }
        return kept_left < num_return || kept_right < num_return;
    }
};

RemovalSets computeRemoval(const std::vector<const Result*>& output_results, double threshold,
                           std::size_t num_return);

std::vector<PrimerOutput> filterByDG_relax(const std::vector<Result>& results, double dg_threshold,
                                           const std::vector<PrimerOutput>& original_primers,
                                           std::size_t num_return);
