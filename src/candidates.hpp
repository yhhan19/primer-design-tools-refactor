#pragma once
#include "utility.hpp"

// One amplicon slot: explicit left and right primer-design windows on a template.
struct WindowSpec {
    index_t left_start = 0;
    std::size_t left_length = 0;
    index_t right_start = 0;
    std::size_t right_length = 0;
};

// Candidates generated for one window, with the counts used by the stage summary.
struct WindowCandidates {
    PrimerOutput output;
    std::size_t left_raw = 0, right_raw = 0;
    std::size_t left_paired = 0, right_paired = 0;
    PairingStats pairing;
    std::size_t msa_kept = 0;
    double best_bound = 0;     // Best joint bound fraction among the window's pairs.
    double relative_floor = 0; // Retention cutoff (--pair-min-relative-bound x best).
};

// Candidate generation for windows on one template: Primer3 oligo enumeration,
// forward/reverse pairing and MSA-based pair retention. Owns the Primer3 settings
// for that template. Each generate() call also writes the window's
// <prefix>.segment<S>.pdr<R>.pair-msa.tsv and .pairs.tsv audit files, and prints the
// pair ranking with --log-detail full.
class CandidateGenerator {
public:
    CandidateGenerator(const Args& args, const std::string& tmpl,
                       const std::vector<std::string>& sequences, std::size_t segment_id);
    ~CandidateGenerator();
    CandidateGenerator(const CandidateGenerator&) = delete;
    CandidateGenerator& operator=(const CandidateGenerator&) = delete;

    // Throws if the window is outside the template or no usable pair remains.
    WindowCandidates generate(const WindowSpec& window, int region_index,
                              const std::string& output_prefix);

private:
    const Args& args_;
    const std::string& tmpl_;
    const std::vector<std::string>& sequences_;
    std::size_t segment_id_;
    p3_global_settings* pa_ = nullptr;
    seq_args* sa_ = nullptr;
};
