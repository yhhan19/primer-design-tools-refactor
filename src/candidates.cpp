#include "candidates.hpp"
#include <algorithm>
#include "run_log.hpp"
#include "thermo.hpp"

namespace {
struct RetvalDeleter {
    void operator()(p3retval* r) const { destroy_p3retval(r); }
};
using RetvalPtr = std::unique_ptr<p3retval, RetvalDeleter>;
} // namespace

CandidateGenerator::CandidateGenerator(const Args& args, const std::string& tmpl,
                                       const std::vector<std::string>& sequences,
                                       std::size_t segment_id)
    : args_(args), tmpl_(tmpl), sequences_(sequences), segment_id_(segment_id) {
    init_thermo(args);

    // Primer3 global settings
    pa_ = p3_create_global_settings();

    p3_set_gs_primer_opt_size(pa_, args.p3_opt_size);
    p3_set_gs_primer_min_size(pa_, args.p3_min_size);
    p3_set_gs_primer_max_size(pa_, args.p3_max_size);

    p3_set_gs_primer_opt_tm(pa_, args.p3_opt_tm);
    p3_set_gs_primer_min_tm(pa_, args.p3_min_tm);
    p3_set_gs_primer_max_tm(pa_, args.p3_max_tm);

    p3_set_gs_primer_min_gc(pa_, args.p3_min_gc);
    p3_set_gs_primer_max_gc(pa_, args.p3_max_gc);

    pa_->p_args.salt_conc = args.mv;
    pa_->p_args.divalent_conc = args.dv;
    pa_->p_args.dntp_conc = args.dntp;
    pa_->p_args.dna_conc = args.dna_conc;

    // Primer3 validates SEQUENCE_PRIMER_PAIR_OK_REGION_LIST against the
    // product interval even in pick_primer_list mode. We do not construct
    // pairs here, so a biological product-size interval would incorrectly
    // reject valid independent oligo regions (especially a minimum-length
    // midpoint PDR). The PDR optimizer already enforces the requested
    // amplicon range. Use the broadest legal interval for validation:
    // Primer3 requires its lower bound to be at least PRIMER_MAX_SIZE.
    pa_->pr_min[0] = static_cast<int>(args.p3_max_size);
    pa_->pr_max[0] = static_cast<int>(std::min<std::size_t>(
        tmpl.size(), static_cast<std::size_t>(std::numeric_limits<int>::max())));
    pa_->num_intervals = 1;

    // Generate complete oligo lists first. Retained candidates are explicitly
    // paired and validated afterwards. Assign the enum directly: the
    // string task setter treats pick_primer_list as a legacy shortcut and
    // may also enable internal oligos.
    pa_->primer_task = pick_primer_list;
    pa_->pick_left_primer = 1;
    pa_->pick_right_primer = 1;
    pa_->pick_internal_oligo = 0;

    // Primer3 sequence arguments (one template, windows set per call)
    sa_ = create_seq_arg();
    sa_->sequence = strdup(tmpl.c_str());
    sa_->sequence_name = strdup("my_template");
    sa_->ok_regions.any_left = 0;
    sa_->ok_regions.any_right = 0;
    sa_->ok_regions.any_pair = 0;
    sa_->ok_regions.count = 1;
    sa_->ok_regions.left_pairs[0][1] = args.len_PDR;
    sa_->ok_regions.right_pairs[0][1] = args.len_PDR;
}

CandidateGenerator::~CandidateGenerator() {
    if (sa_) {
        destroy_seq_args(sa_);
    }
    if (pa_) {
        p3_destroy_global_settings(pa_);
    }
}

WindowCandidates CandidateGenerator::generate(const WindowSpec& window, int region_idx,
                                              const std::string& output_prefix) {
    const auto inside = [&](index_t start, std::size_t length) {
        return length && std::size_t(start) <= tmpl_.size() &&
               length <= tmpl_.size() - std::size_t(start);
    };
    if (!inside(window.left_start, window.left_length) ||
        !inside(window.right_start, window.right_length)) {
        throw std::invalid_argument("Explicit PDR window is outside the template");
    }

    // _adjust_seq_args() may optimize these intervals in place, so
    // restore the requested PDR lengths before every Primer3 call.
    sa_->ok_regions.left_pairs[0][0] = window.left_start;
    sa_->ok_regions.left_pairs[0][1] = window.left_length;
    sa_->ok_regions.right_pairs[0][0] = window.right_start;
    sa_->ok_regions.right_pairs[0][1] = window.right_length;

    RetvalPtr retval(choose_primers(pa_, sa_));
    if (!retval) {
        // Previously printed and returned silently from the stage, leaving a partial
        // candidate set; now an error.
        throw std::runtime_error("choose_primers() returned NULL for region " +
                                 std::to_string(region_idx));
    }
    if (retval->glob_err.data) {
        std::cerr << "Global error: " << retval->glob_err.data << "\n";
    }
    if (retval->per_sequence_err.data) {
        std::cerr << "Sequence error: " << retval->per_sequence_err.data << "\n";
    }
    if (retval->warnings.data) {
        std::cerr << "Primer3 warning: " << retval->warnings.data << "\n";
    }

    // Extract Primer3 candidates
    WindowCandidates result;
    PrimerOutput& out = result.output;
    out = extract_all(retval.get(), sa_);
    out.pdr_left = window.left_start;
    out.pdr_right = window.right_start;
    out.segment_id = segment_id_;
    result.left_raw = out.left_oligos.size();
    result.right_raw = out.right_oligos.size();

    // A primer whose self-dimer breaks the hard 3' rules can never be in a clean panel.
    // Right oligos are stored in template orientation: the ordered oligo is the revcomp.
    {
        auto forbidden = [](const Oligo& o, bool right) {
            return self_dimer_forbidden(right ? revcomp(o.seq) : o.seq);
        };
        auto keep_left = out.left_oligos, keep_right = out.right_oligos;
        keep_left.erase(std::remove_if(keep_left.begin(), keep_left.end(),
                                       [&](const Oligo& o) { return forbidden(o, false); }),
                        keep_left.end());
        keep_right.erase(std::remove_if(keep_right.begin(), keep_right.end(),
                                        [&](const Oligo& o) { return forbidden(o, true); }),
                         keep_right.end());
        if (keep_left.empty() || keep_right.empty()) {
            std::cerr << "PDR " << region_idx << ": every " << (keep_left.empty() ? "left" : "right")
                      << " candidate has a forbidden 3' self-dimer; keeping them (the panel "
                         "cannot be clean in this window)\n";
        } else {
            out.left_oligos = std::move(keep_left);
            out.right_oligos = std::move(keep_right);
            out.pairs.erase(std::remove_if(out.pairs.begin(), out.pairs.end(),
                                           [&](const PrimerResult& p) {
                                               return forbidden(p.left, false) ||
                                                      forbidden(p.right, true);
                                           }),
                            out.pairs.end());
        }
    }

    // Keep all individual candidates; rank and retain validated pairs below.
    if (out.left_oligos.empty() || out.right_oligos.empty()) {
        throw std::runtime_error("Primer3 returned no candidates on at least one side "
                                 "for PDR " +
                                 std::to_string(region_idx));
    }
    auto report_shortage = [&](const char* side, std::size_t count) {
        if (count < args_.num_return) {
            std::cerr << "PDR " << region_idx << " " << side << " available candidates: " << count
                      << " < requested " << args_.num_return << "\n";
        }
    };
    report_shortage("LEFT", out.left_oligos.size());
    report_shortage("RIGHT", out.right_oligos.size());

    // Pairing and MSA retention
    result.pairing = build_candidate_pairs(out, tmpl_, args_);
    if (out.pairs.empty()) {
        throw std::runtime_error("No valid forward/reverse candidate pair for PDR " +
                                 std::to_string(region_idx) + " in segment " +
                                 std::to_string(out.segment_id));
    }
    score_candidate_pairs_msa(out, sequences_, args_);
    const auto ranked_pairs = out.pairs; // Retain a full audit of accepted and dropped pairs.
    const double relative_cutoff = pair_msa_bound_cutoff(ranked_pairs, args_);
    result.msa_kept = retain_candidate_pairs_msa(out, args_);
    result.left_paired = out.left_oligos.size();
    result.right_paired = out.right_oligos.size();

    const std::string window_prefix = output_prefix + ".segment" +
                                      std::to_string(out.segment_id) + ".pdr" +
                                      std::to_string(region_idx);
    const std::string msa_path = window_prefix + ".pair-msa.tsv";
    std::ofstream msa_file(msa_path);
    if (!msa_file) {
        throw std::runtime_error("Cannot write " + msa_path);
    }
    msa_file << "rank\tleft_start\tright_start\tleft_reference_sequence\tright_reference_sequence"
             << "\tjoint_coverage\tjoint_3prime_match\tjoint_bound_"
                "fraction\tbinding_temperature_c\tbinding_concentration_nM\tunknown_fraction\tmsa_"
                "sequences\tkept\tretention_reason\tjoint_coverage_score"
                "\tleft_bound_fraction\tright_bound_fraction\n";
    msa_file << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (std::size_t rank = 0; rank < ranked_pairs.size(); ++rank) {
        const auto& pair = ranked_pairs[rank];
        const auto& m = pair.msa;
        msa_file << rank + 1 << '\t' << pair.left.start << '\t' << pair.right.start << '\t'
                 << pair.left.seq << '\t' << pair.right.seq << '\t' << m.joint_coverage << '\t'
                 << m.joint_3prime_match << '\t' << m.joint_bound_fraction << '\t'
                 << m.binding_temperature_c << '\t' << m.binding_concentration_nM << '\t'
                 << m.unknown_fraction << '\t' << m.sequence_count << '\t'
                 << (rank < result.msa_kept) << '\t'
                 << pair_msa_retention_reason(ranked_pairs, result.msa_kept, rank,
                                              relative_cutoff, args_.pdr_objective)
                 << '\t' << m.joint_coverage_score << '\t' << m.left_bound_fraction << '\t'
                 << m.right_bound_fraction << '\n';
    }
    msa_file.close();
    if (!msa_file) {
        throw std::runtime_error("Failed writing " + msa_path);
    }
    result.best_bound = 0;
    for (const auto& pair : ranked_pairs) {
        result.best_bound = std::max(result.best_bound, pair.msa.joint_bound_fraction);
    }
    result.relative_floor = relative_cutoff;
    if (log_detail_full()) {
        std::cout << "\nPair MSA ranking: segment " << out.segment_id << ", PDR " << region_idx
                  << '\n';
        print_pair_msa_ranking(std::cout, ranked_pairs, result.msa_kept, args_, msa_path);
    }
    if (out.pairs.empty()) {
        throw std::runtime_error(
            "No positive joint-binding candidate pairs for PDR " + std::to_string(region_idx) +
            " in segment " + std::to_string(out.segment_id) +
            "; all pairs have zero joint bound fraction after MSA/3-prime assessment; see " +
            msa_path);
    }

    const std::string pair_path = window_prefix + ".pairs.tsv";
    std::ofstream pair_file(pair_path);
    if (!pair_file) {
        throw std::runtime_error("Cannot write " + pair_path);
    }
    pair_file << "pair_index\tleft_start\tright_start\tleft_sequence\tright_reference_"
                 "sequence\tproduct_bp\n";
    for (std::size_t pair_id = 0; pair_id < out.pairs.size(); ++pair_id) {
        const auto& pair = out.pairs[pair_id];
        pair_file << pair_id << '\t' << pair.left.start << '\t' << pair.right.start << '\t'
                  << pair.left.seq << '\t' << pair.right.seq << '\t' << pair.product_size << '\n';
    }
    pair_file.close();
    if (!pair_file) {
        throw std::runtime_error("Failed writing " + pair_path);
    }
    return result;
}
