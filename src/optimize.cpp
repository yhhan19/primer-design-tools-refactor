#include "optimize.hpp"
#include "candidates.hpp"
#include "console_table.hpp"
#include "expansion.hpp"
#include "layout.hpp"
#include "run_log.hpp"
#include "screening.hpp"
#include "selection.hpp"
#include "score.hpp"

#include <functional>
#include <optional>
#include <string_view>

namespace {

// Console banners and run-log blocks for the numbered steps of a run
// ("[2/6] Phase 0: candidate generation", ...). Output only; no design logic.
class StepLog {
public:
    explicit StepLog(std::size_t total) : total_(total) {
        std::cout << '\n'
                  << std::string(W, '=') << '\n'
                  << std::string((W - 14) / 2, ' ') << "DESIGN STARTED\n"
                  << std::string(W, '=') << '\n';
    }

    // A step over all targets at once; body returns the step summary.
    void global(const std::string& name, const std::function<std::string()>& body) {
        begin(name);
        end(body());
    }

    // The same as global(), for steps opened and closed by another component.
    void begin(const std::string& name) {
        const auto number = next();
        name_ = name;
        open_.emplace("[" + number + "] " + name);
        std::cout << "\n\n";
        print_banner("[ " + number + " Running: " + name + " (global) ]");
    }

    void end(const std::string& summary) {
        std::cout << '\n';
        open_->complete(summary);
        open_.reset();
    }

    // A step run once per target; body(s) returns that target's summary.
    void per_target(const std::string& name, const std::vector<SegmentContext>& segments,
                    const std::function<std::string(std::size_t)>& body) {
        const auto number = next();
        RunLogBlock step_block("[" + number + "] " + name);
        for (std::size_t s = 0; s < segments.size(); ++s) {
            const std::string counter =
                " [" + std::to_string(s + 1) + "/" + std::to_string(segments.size()) + "]";
            const std::string running_prefix = "[ " + number + " Running: " + name + " | ";
            const std::string running_suffix = counter + " ]";
            // Restrict the segment name so the running banner fits in W.
            const std::size_t fixed = running_prefix.size() + running_suffix.size();
            const std::size_t max_name = fixed < W ? W - fixed : 15;
            const std::string tag = shorten_name(segments[s].name, max_name) + counter;
            RunLogBlock target_block(tag);
            std::cout << "\n\n";
            print_banner(running_prefix + tag + " ]");
            const auto summary = body(s);
            std::cout << '\n';
            target_block.complete(summary);
        }
        step_block.complete(std::to_string(segments.size()) + " target(s)");
    }

private:
    static constexpr std::size_t W = 80;
    std::size_t total_, done_ = 0;
    std::optional<RunLogBlock> open_; // The step opened by begin(), if any.
    std::string name_;

    std::string next() { return std::to_string(++done_) + "/" + std::to_string(total_); }

    static std::string shorten_name(const std::string& name, std::size_t max_len) {
        if (name.size() <= max_len) {
            return name;
        }
        constexpr std::string_view separator = "...";
        if (max_len <= separator.size()) {
            return name.substr(0, max_len);
        }
        const std::size_t available = max_len - separator.size();
        const std::size_t prefix_len = (available + 1) / 2;
        const std::size_t suffix_len = available / 2;
        return name.substr(0, prefix_len) + std::string(separator) +
               name.substr(name.size() - suffix_len);
    }

    static void print_banner(const std::string& text) {
        const std::size_t width = std::max(W, text.size());
        const std::size_t left_pad = (width - text.size()) / 2;
        const std::size_t right_pad = width - text.size() - left_pad;
        std::cout << std::string(left_pad, '=') << text << std::string(right_pad, '=') << '\n';
    }
};

void layout_step(StepLog& log, Design& d) {
    log.per_target("Phase 0: PDR layout", d.segments, [&](std::size_t s) {
        initial_layout(d.segments[s], s, d.args);
        return std::to_string(d.segments[s].pdr_regions.size() / 2) + " PDR pairs";
    });
}

// Candidate pairs for every window of one target, in layout order; prints the
// per-target candidate summary.
std::vector<PrimerOutput> generate_target_windows(const SegmentContext& seg, std::size_t segment_id,
                                                  const Args& args) {
    std::vector<PrimerOutput> windows;
    if (!seg.pdr_region_lengths.empty()) {
        if (seg.pdr_region_lengths.size() != seg.pdr_regions.size()) {
            throw std::invalid_argument("Explicit PDR lengths must match region starts");
        }
        for (std::size_t i = 0; i < seg.pdr_regions.size(); ++i) {
            if (!seg.pdr_region_lengths[i] || seg.pdr_regions[i] > seg.tmpl.size() ||
                seg.pdr_region_lengths[i] > seg.tmpl.size() - seg.pdr_regions[i]) {
                throw std::invalid_argument("Explicit PDR window is outside the template");
            }
        }
    }

    CandidateGenerator generator(args, seg.tmpl, seg.sequences, segment_id);

    std::size_t total_left_raw = 0, total_right_raw = 0;
    std::size_t total_left_paired = 0, total_right_paired = 0;
    std::size_t total_pairs = 0, total_msa_kept = 0;
    std::vector<std::vector<std::string>> rows{{"PDR", "Left kept/raw", "Right kept/raw",
                                                "Pairs before MSA", "Pairs kept",
                                                "Best bound (%)", "Floor (%)"}};
    auto percent = [](double fraction) {
        std::ostringstream text;
        text << std::fixed << std::setprecision(1) << 100 * fraction;
        return text.str();
    };

    for (std::size_t i = 0; i < seg.pdr_regions.size(); i += 2) {
        const int region_idx = static_cast<int>(i / 2);
        WindowSpec window;
        window.left_start = seg.pdr_regions[i];
        window.left_length =
            seg.pdr_region_lengths.empty() ? args.len_PDR : seg.pdr_region_lengths.at(i);
        window.right_start = seg.pdr_regions[i + 1];
        window.right_length =
            seg.pdr_region_lengths.empty() ? args.len_PDR : seg.pdr_region_lengths.at(i + 1);

        WindowCandidates generated = generator.generate(window, region_idx, args.output_file);

        total_left_raw += generated.left_raw;
        total_right_raw += generated.right_raw;
        total_left_paired += generated.left_paired;
        total_right_paired += generated.right_paired;
        total_pairs += generated.pairing.accepted;
        total_msa_kept += generated.msa_kept;
        rows.push_back(
            {std::to_string(region_idx),
             std::to_string(generated.left_paired) + "/" + std::to_string(generated.left_raw),
             std::to_string(generated.right_paired) + "/" + std::to_string(generated.right_raw),
             std::to_string(generated.pairing.accepted), std::to_string(generated.msa_kept),
             percent(generated.best_bound), percent(generated.relative_floor)});
        windows.push_back(std::move(generated.output));
    }

    rows.push_back({"TOTAL",
                    std::to_string(total_left_paired) + "/" + std::to_string(total_left_raw),
                    std::to_string(total_right_paired) + "/" + std::to_string(total_right_raw),
                    std::to_string(total_pairs), std::to_string(total_msa_kept), "", ""});
    // The rules applied to every PDR (per-PDR rankings: --log-detail full, or the files).
    std::ostringstream rules;
    rules << "\nPair retention: joint bound fraction > 0 and >= " << args.pair_bound_relative_min
          << " x best pair in its PDR"
          << (args.pair_max_return ? "; at most " + std::to_string(args.pair_max_return) : "")
          << "\n  Rank: "
          << (args.pdr_objective == "pair-binding" ? "joint bound fraction > joint coverage score"
              : args.pdr_objective == "coverage"
                  ? "joint coverage score > joint bound fraction"
                  : "joint coverage > joint bound fraction")
          << "; per primer <= " << args.pair_max_mismatches << " mismatches, <= "
          << args.pair_max_3prime_mismatches << " in the last " << args.pair_3prime_window
          << " bases; binding at " << args.binding_temp << " C, " << args.dna_conc
          << " nM\n  Rankings: " << args.output_file << ".segment" << segment_id
          << ".pdr<N>.pair-msa.tsv\n";
    std::cout << rules.str() << "\nCandidate pairs after MSA filtering\n" << std::right;
    print_aligned_rows(std::cout, rows);
    return windows;
}

} // namespace

void layout_only(Design& d) {
    StepLog log(1);
    layout_step(log, d);
}

void baseline_only(Design& d) {
    StepLog log(1);
    log.global("Baseline: greedy panel", [&] {
        d.panel = greedy_baseline_panel(d.segments, d.args);
        return std::to_string(d.panel.size()) + " amplicons";
    });
}

void optimize(Design& d) {
    StepLog log(2);

    // Phase 0: the initial PDR layout W0 (per target).
    layout_step(log, d);

    // Phase 1: optimization on (W, f). Iteration 0 builds C(W0) for every window and
    // selects the first panel; the moves (if enabled) then change W and f and
    // reselect from C(W, f).
    log.global("Phase 1: optimization", [&] {
        std::vector<std::vector<PrimerOutput>> generated(d.segments.size());
        {
            RunLogBlock generation("Candidates: generate in every PDR window");
            std::size_t total = 0;
            for (std::size_t s = 0; s < d.segments.size(); ++s) {
                RunLogBlock target(d.segments[s].name + " [" + std::to_string(s + 1) + "/" +
                                   std::to_string(d.segments.size()) + "]");
                generated[s] = generate_target_windows(d.segments[s], s, d.args);
                std::size_t pairs = 0;
                for (const auto& window : generated[s]) {
                    pairs += window.pairs.size();
                }
                total += pairs;
                target.complete(std::to_string(pairs) + " candidate pairs");
            }
            generation.complete(std::to_string(total) + " candidate pairs");
        }
        {
            RunLogBlock screening("Candidates: off-target screening");
            // Segment-major order fixes the OUT<i> labels of the screening reports.
            std::vector<PrimerOutput> all;
            for (auto& target : generated) {
                all.insert(all.end(), std::make_move_iterator(target.begin()),
                           std::make_move_iterator(target.end()));
            }
            d.windows = screen_off_target(all, d.args, d.args.output_file);
            screening.complete(d.args.ref_file.empty() ? std::string("skipped (no reference)")
                                                       : std::to_string(d.windows.size()) +
                                                             " windows screened");
        }
        std::string summary;
        {
            RunLogBlock selection("Selection from C(W, f)");
            auto selected = select_panel(candidates(d), d.args, d.args.output_file);
            d.panel = std::move(selected.panel);
            d.seeds = std::move(selected.seeds);
            summary = d.args.landscape_only
                          ? std::to_string(d.args.dimer_landscape_points) +
                                " cutoff searches per pool"
                          : std::to_string(d.panel.size()) + " amplicons selected";
            selection.complete(summary);
        }
        // With moves on, run_moves() logs iteration 0 (it continues from this selection).
        if (!d.args.landscape_only && !d.args.expand_affected_pdrs) {
            const auto state = panel_state(d.panel, d.args);
            std::size_t pairs = 0;
            for (const auto& window : d.windows) {
                pairs += window.pairs.size();
            }
            LoopStep step;
            step.w_change = "W0 (layout, " + std::to_string(d.windows.size()) + " windows)";
            step.candidates = std::to_string(pairs);
            step.conflicts = conflicts_text(state.forbidden, state.affected);
            step.binding = binding_text(state.binding_min, state.binding_mean);
            step.f_change = "f = 0";
            step.result = "selected";
            step.next = "moves off";
            log_loop_step(d, std::move(step));
        }
        if (d.args.expand_affected_pdrs) {
            summary += "; " + run_moves(d);
        }
        print_loop_table(d);
        return summary;
    });
}
