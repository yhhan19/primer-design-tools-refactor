#include "expansion.hpp"
#include "console_table.hpp"
#include "candidates.hpp"
#include "thal.hpp"
#include "score.hpp"
#include "selection.hpp"
#include "screening.hpp"
#include "pdr_layout.hpp"
#include "run_log.hpp"
#include <chrono>
#include <optional>
#include "panel_summary.hpp"
#include "dimer_topology_report.hpp"

namespace {
using Interval = std::pair<int, int>;

Interval span(const PrimerResult& p) {
    return {p.left.start, p.right.start + p.right.length};
}

std::vector<Interval> merge(std::vector<Interval> intervals) {
    std::sort(intervals.begin(), intervals.end());
    std::vector<Interval> result;
    for (auto interval : intervals) {
        if (!result.empty() && interval.first <= result.back().second) {
            result.back().second = std::max(result.back().second, interval.second);
        } else {
            result.push_back(interval);
        }
    }
    return result;
}

void add_oligo(std::vector<Oligo>& oligos, const Oligo& o) {
    if (std::none_of(oligos.begin(), oligos.end(),
                     [&](const Oligo& v) { return same_oligo(v, o); })) {
        oligos.push_back(o);
    }
}

void add_pair(PrimerOutput& output, const PrimerResult& p) {
    if (std::none_of(output.pairs.begin(), output.pairs.end(), [&](const PrimerResult& v) {
            return same_oligo(v.left, p.left) && same_oligo(v.right, p.right);
        })) {
        output.pairs.push_back(p);
        add_oligo(output.left_oligos, p.left);
        add_oligo(output.right_oligos, p.right);
    }
}

} // namespace

// Track physical primer endpoints, preserving panel order and pool membership.
// Exact ties all need alternatives before the bottleneck can improve.
std::vector<std::array<bool, 2>> minmax_expansion_targets(const std::vector<PrimerResult>& panel,
                                                          const Args& args) {
    std::vector<std::array<bool, 2>> targets(panel.size(), {false, false});
    for (std::size_t pool : {1, 2}) {
        std::vector<std::pair<std::size_t, std::size_t>> endpoints;
        std::vector<std::string> sequences;
        for (std::size_t i = 0; i < panel.size(); ++i) {
            if (panel[i].pool == pool) {
                endpoints.push_back({i, 0});
                sequences.push_back(panel[i].left.seq);
                endpoints.push_back({i, 1});
                sequences.push_back(revcomp(panel[i].right.seq));
            }
        }
        double worst = std::numeric_limits<double>::infinity();
        std::vector<std::pair<std::size_t, std::size_t>> witnesses;
        for (std::size_t p = 0; p < sequences.size(); ++p) {
            for (std::size_t q = p; q < sequences.size(); ++q) {  // q == p: self-dimer
                const auto dg = Thal::compute_dimer_worst_dg(
                    sequences[p], sequences[q], args.dimer_temp_min.value_or(args.temp),
                    args.dimer_temp_max.value_or(args.temp));
                if (dg < worst) {
                    worst = dg;
                    witnesses.clear();
                }
                if (dg == worst) {
                    witnesses.push_back({p, q});
                }
            }
        }
        for (const auto& edge : witnesses) {
            for (auto endpoint : {endpoints[edge.first], endpoints[edge.second]}) {
                targets[endpoint.first][endpoint.second] = true;
            }
        }
    }
    return targets;
}

std::size_t append_expansion_pairs(PrimerOutput& output,
                                   const std::vector<PrimerResult>& alternatives,
                                   const Args& args) {
    const double cutoff = std::max(pair_msa_bound_cutoff(output.pairs, args),
                                   pair_msa_bound_cutoff(alternatives, args));
    const auto before = output.pairs.size();
    for (const auto& pair : alternatives) {
        if (pair_msa_bound_eligible(pair, cutoff)) {
            add_pair(output, pair);
        }
    }
    return output.pairs.size() - before;
}

bool expansion_layout_compatible(const std::vector<PrimerResult>& original,
                                 const std::vector<PrimerResult>& trial,
                                 std::size_t terminal_slack) {
    if (original.size() != trial.size()) {
        return false;
    }
    std::map<std::size_t, std::vector<Interval>> before, after;
    std::map<std::pair<std::size_t, std::size_t>, std::vector<Interval>> pool_spans;
    for (std::size_t i = 0; i < original.size(); ++i) {
        if (original[i].segment_id != trial[i].segment_id || original[i].pool != trial[i].pool) {
            return false;
        }
        before[original[i].segment_id].push_back(span(original[i]));
        after[trial[i].segment_id].push_back(span(trial[i]));
        pool_spans[{trial[i].segment_id, trial[i].pool}].push_back(span(trial[i]));
        if (trial[i].left.start < 0 || trial[i].left.length <= 0 || trial[i].right.length <= 0 ||
            span(trial[i]).second <= trial[i].left.start) {
            return false;
        }
    }
    for (auto& entry : pool_spans) {
        auto& intervals = entry.second;
        std::sort(intervals.begin(), intervals.end());
        for (std::size_t i = 1; i < intervals.size(); ++i) {
            if (intervals[i - 1].second > intervals[i].first) {
                return false;
            }
        }
    }
    const auto slack = static_cast<std::int64_t>(
        std::min<std::size_t>(terminal_slack, std::numeric_limits<int>::max()));
    for (const auto& segment : before) {
        const auto coverage = merge(after[segment.first]);
        const auto required = merge(segment.second);
        if (coverage.empty() || coverage.front().first > required.front().first + slack ||
            coverage.back().second < required.back().second - slack) {
            return false;
        }
        for (std::size_t i = 0; i < required.size(); ++i) {
            std::int64_t start = required[i].first, end = required[i].second;
            if (i == 0) {
                start = std::max<std::int64_t>(start, coverage.front().first);
            }
            if (i + 1 == required.size()) {
                end = std::min<std::int64_t>(end, coverage.back().second);
            }
            // Only terminal margins may move. All previously covered interior
            // positions must remain covered, even when the old coverage has gaps.
            if (start < end &&
                std::none_of(
                    coverage.begin(), coverage.end(),
                    [&](Interval v) { return v.first <= start && v.second >= end; })) {
                return false;
            }
        }
    }
    return true;
}

struct ExpansionPassResult {
    std::string status;
    std::size_t added = 0;
};

// State of one expansion attempt (widen -> refresh -> select -> accept/commit).
struct ExpansionTrial {
    std::string prefix;                       // Output prefix of the attempt.
    std::vector<PrimerResult> original;       // Panel before the attempt.
    std::vector<std::size_t> previous_pair_counts; // Candidate counts before (kept prefix).
    std::ofstream report;                     // <prefix>.expansion.tsv
    std::string method;                       // Selected objective.
    std::vector<std::array<bool, 2>> targets; // PDR sides to widen.
    std::string screening_prefix;
    std::vector<std::vector<PrimerOutput>> widened;     // Per segment: widened windows' pools.
    std::vector<std::vector<std::size_t>> mapping;      // Per segment: their window indices.
    std::vector<std::vector<PDRLayoutWindow>> layouts;  // Per segment: windows after widening.
    std::vector<std::size_t> layout_index;              // Window -> index in its segment.
    std::vector<std::vector<PDRLayoutWindow>> source_layouts; // Windows before widening.
    Design trial;                             // Candidate design (extended pool, new panel).
    std::size_t added = 0;                    // Pairs added to the pool.
};

// Start an attempt: snapshot the panel, choose the PDR sides to widen (forced, the
// min-max bottleneck, or primers past the dimer cutoff) and open the audit.
static std::optional<ExpansionPassResult> begin_trial(Design& d, ExpansionTrial& t, const std::vector<std::array<bool, 2>>* forced_targets, bool binding_step) {
    auto& prefix = t.prefix;
    auto& original = t.original;
    auto& previous_pair_counts = t.previous_pair_counts;
    auto& report = t.report;
    auto& method = t.method;
    auto& targets = t.targets;
    auto& screening_prefix = t.screening_prefix;
    auto& widened = t.widened;
    auto& mapping = t.mapping;
    auto& layouts = t.layouts;
    auto& layout_index = t.layout_index;
    if (d.args.pdr_search != "midpoint") {
        throw std::runtime_error("Expansion requires midpoint mode");
    }
    if (d.panel.size() != d.windows.size()) {
        throw std::runtime_error("Expansion requires a complete current panel");
    }
    prefix = d.args.output_file;
    original = d.panel;
    previous_pair_counts.clear();
    for (const auto& output : d.windows) {
        previous_pair_counts.push_back(output.pairs.size());
    }
    annotate_solution_dimers(
        d.segments, original, d.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
        d.args.dimer_temp_min.value_or(d.args.temp),
        d.args.dimer_temp_max.value_or(d.args.temp), prefix + ".before-expansion");
    save_solution(d.segments, original, prefix + ".before-expansion.bed");
    report.open(prefix + ".expansion.tsv");
    if (!report) {
        throw std::runtime_error("Cannot write expansion audit");
    }
    report << "# terminal_shift_tolerance_bp\t" << d.args.pdr_expansion_bases << '\n';
    method = selected_objective(d.args);
    targets.assign(original.size(), {false, false});
    if (forced_targets) {
        targets = *forced_targets;
    } else if (method == "min-max") {
        targets = minmax_expansion_targets(original, d.args);
    } else {
        for (std::size_t i = 0; i < original.size(); ++i) {
            targets[i] = {!original[i].left.dimer_risk.partners.empty(),
                          !original[i].right.dimer_risk.partners.empty()};
        }
    }
    report << "# expansion_objective\t" << method << '\n'
           << "# expansion_step\t" << (binding_step ? "binding" : "dimer") << '\n';
    if (method == "min-max") {
        for (int pool : {1, 2}) {
            report << std::setprecision(17) << "# pool_worst_dg_before\t" << pool << '\t'
                   << score_pool(original, d.args, pool).front() << '\n';
        }
        for (std::size_t i = 0; i < targets.size(); ++i) {
            for (std::size_t side = 0; side < 2; ++side) {
                if (targets[i][side]) {
                    report << "# bottleneck_target\t" << i << '\t' << original[i].pool << '\t'
                           << (side == 0 ? "left" : "right") << '\n';
                }
            }
        }
    }
    report << "target\tsegment\tleft_start\tleft_end\tright_start\tright_end\tnew_pairs_before_"
              "screening\n";
    screening_prefix = prefix + ".expanded";
    // Widened windows' combined candidates per segment, in generation order.
    widened.assign(d.segments.size(), {});
    mapping.assign(d.segments.size(), {});
    layouts.assign(d.segments.size(), {});
    layout_index.assign(original.size(), 0);
    return std::nullopt;
}

// widen(W, targets): grow the targeted PDR windows within the layout bounds; writes
// the before/after window audits.
static std::optional<ExpansionPassResult> widen_windows(Design& d, ExpansionTrial& t) {
    auto& prefix = t.prefix;
    auto& original = t.original;
    auto& targets = t.targets;
    auto& layouts = t.layouts;
    auto& layout_index = t.layout_index;
    auto& source_layouts = t.source_layouts;
    for (std::size_t i = 0; i < original.size(); ++i) {
        const auto& po = d.windows[i];
        layout_index[i] = layouts.at(po.segment_id).size();
        const auto& lengths = d.segments.at(po.segment_id).pdr_region_lengths;
        const auto slot = 2 * layout_index[i];
        const auto left_length = lengths.empty() ? d.args.len_PDR : lengths.at(slot);
        const auto right_length = lengths.empty() ? d.args.len_PDR : lengths.at(slot + 1);
        layouts[po.segment_id].push_back(
            {po.pdr_left, std::int64_t(po.pdr_left) + std::int64_t(left_length), po.pdr_right,
             std::int64_t(po.pdr_right) + std::int64_t(right_length)});
    }
    for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
        const auto error = expanded_pdr_layout_error(layouts[sid], d.segments[sid].tmpl.size(),
                                                     d.args.len_fu, d.args.len_ru);
        if (!error.empty()) {
            throw std::runtime_error("Expansion source layout: " + error);
        }
    }
    source_layouts = layouts;
    // Source windows: the coverage figures draw PDRs and mark spans added by expansion.
    {
        std::ofstream source_windows(prefix + ".before-expansion.pdr-windows.tsv");
        source_windows << "segment\ttarget\tleft_start\tleft_end\tright_start\tright_end\n";
        for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
            for (std::size_t n = 0; n < layouts[sid].size(); ++n) {
                const auto& w = layouts[sid][n];
                source_windows << sid << '\t' << n << '\t' << w.left_start << '\t'
                               << w.left_end << '\t' << w.right_start << '\t' << w.right_end
                               << '\n';
            }
        }
        if (!source_windows) {
            throw std::runtime_error("Failed writing source PDR windows");
        }
    }
    save_coverage_report(d.segments, original, prefix + ".before-expansion");
    for (std::size_t i = 0; i < original.size(); ++i) {
        expand_pdr_window(layouts[original[i].segment_id], layout_index[i], targets[i][0],
                          targets[i][1], d.args.pdr_expansion_bases,
                          d.segments[original[i].segment_id].tmpl.size(), d.args.len_fu,
                          d.args.len_ru);
    }
    // Export every window, including unchanged targets and rejected trials.
    std::ofstream window_audit(prefix + ".expanded.pdr-windows.tsv");
    if (!window_audit) {
        throw std::runtime_error("Cannot write trial PDR windows");
    }
    window_audit << "segment\ttarget\tleft_start\tleft_end\tright_start\tright_end\n";
    for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
        for (std::size_t n = 0; n < layouts[sid].size(); ++n) {
            const auto& w = layouts[sid][n];
            window_audit << sid << '\t' << n << '\t' << w.left_start << '\t' << w.left_end << '\t'
                         << w.right_start << '\t' << w.right_end << '\n';
        }
    }
    window_audit.close();
    if (!window_audit) {
        throw std::runtime_error("Failed writing trial PDR windows");
    }
    return std::nullopt;
}

// refresh(C, changed windows): generate candidates in the widened windows, screen
// them, and append those meeting the window, product-length and layout constraints
// to the trial pool (existing candidates keep their order and indices).
static std::optional<ExpansionPassResult> refresh_candidates(Design& d, ExpansionTrial& t) {
    auto& prefix = t.prefix;
    auto& original = t.original;
    auto& previous_pair_counts = t.previous_pair_counts;
    auto& report = t.report;
    auto& targets = t.targets;
    auto& screening_prefix = t.screening_prefix;
    auto& widened = t.widened;
    auto& mapping = t.mapping;
    auto& layouts = t.layouts;
    auto& layout_index = t.layout_index;
    auto& source_layouts = t.source_layouts;
    auto& trial = t.trial;
    auto& added = t.added;
    for (std::size_t i = 0; i < original.size(); ++i) {
        const bool left_bad = targets[i][0];
        const bool right_bad = targets[i][1];
        if (!left_bad && !right_bad) {
            continue;
        }
        const auto& old = d.windows[i];
        const auto sid = old.segment_id;
        const auto& expanded = layouts[sid][layout_index[i]];
        const auto l =
            std::make_pair(std::size_t(expanded.left_start), std::size_t(expanded.left_end));
        const auto r =
            std::make_pair(std::size_t(expanded.right_start), std::size_t(expanded.right_end));
        const auto& source = source_layouts[sid][layout_index[i]];
        if (l.first == std::size_t(source.left_start) && l.second == std::size_t(source.left_end) &&
            r.first == std::size_t(source.right_start) &&
            r.second == std::size_t(source.right_end)) {
            continue;
        }
        RunLogBlock generation_block("Generate " + d.segments[sid].name + " / widened amplicon " +
                                     std::to_string(layout_index[i] + 1));
        const auto& segment = d.segments[sid];
        CandidateGenerator generator(d.args, segment.tmpl, segment.sequences, sid);
        WindowSpec window;
        window.left_start = index_t(l.first);
        window.left_length = l.second - l.first;
        window.right_start = index_t(r.first);
        window.right_length = r.second - r.first;
        const WindowCandidates generated = generator.generate(
            window, 0, screening_prefix + ".target" + std::to_string(i));
        PrimerOutput combined = old;
        const auto before = combined.pairs.size();
        std::vector<PrimerResult> compatible_additions;
        for (const auto& pair : generated.output.pairs) {
            const auto length = pair.right.start + pair.right.length - pair.left.start;
            if (length < int(d.args.len_amp_min) || length > int(d.args.len_amp)) {
                continue;
            }
            auto replacement = original;
            replacement[i].left = pair.left;
            replacement[i].right = pair.right;
            if (expansion_layout_compatible(original, replacement, d.args.pdr_expansion_bases)) {
                compatible_additions.push_back(pair);
            }
        }
        append_expansion_pairs(combined, compatible_additions, d.args);
        report << i << '\t' << sid << '\t' << l.first << '\t' << l.second << '\t' << r.first << '\t'
               << r.second << '\t' << combined.pairs.size() - before << '\n';
        if (combined.pairs.size() == before) {
            generation_block.complete("no additional compatible pairs");
            continue;
        }
        generation_block.complete(std::to_string(combined.pairs.size() - before) +
                                  " new compatible pairs");
        widened[sid].push_back(combined);
        mapping[sid].push_back(i);
    }
    bool generated = false;
    for (const auto& map : mapping) {
        generated |= !map.empty();
    }
    if (!generated) {
        report << "# status\tno_new_compatible_pairs\n";
        return ExpansionPassResult{"no_new_compatible_pairs", 0};
    }
    // Screen in segment-major order, as phase 0 does, so report labels match.
    std::vector<PrimerOutput> to_screen;
    std::vector<std::size_t> widened_offset(widened.size());
    for (std::size_t sid = 0; sid < widened.size(); ++sid) {
        widened_offset[sid] = to_screen.size();
        to_screen.insert(to_screen.end(), widened[sid].begin(), widened[sid].end());
    }
    const auto screened = screen_off_target(to_screen, d.args, screening_prefix);
    trial = d;
    trial.args.output_file = prefix + ".expanded";
    trial.panel.clear();
    added = 0;
    for (std::size_t sid = 0; sid < mapping.size(); ++sid) {
        for (std::size_t j = 0; j < mapping[sid].size(); ++j) {
            auto& output = trial.windows[mapping[sid][j]];
            const auto before = output.pairs.size();
            append_expansion_pairs(output, screened.at(widened_offset[sid] + j).pairs,
                                   d.args);
            added += output.pairs.size() - before;
        }
    }
    if (!added) {
        report << "# status\tno_new_pairs_after_screening\n";
        return ExpansionPassResult{"no_new_pairs_after_screening", 0};
    }
    for (std::size_t i = 0; i < trial.windows.size(); ++i) {
        auto& output = trial.windows[i];
        const auto& w = layouts[original[i].segment_id][layout_index[i]];
        output.pdr_left = w.left_start;
        output.pdr_right = w.right_start;
        const auto before_count = output.pairs.size();
        // Preserve the old accepted prefix. Apply expansion-specific constraints
        // only to additions; final combined-panel validation still applies.
        // Oligo arrays and old pair order stay stable for graph reuse/seeding.
        std::size_t pair_index = 0;
        output.pairs.erase(
            std::remove_if(output.pairs.begin(), output.pairs.end(),
                           [&](const PrimerResult& p) {
                               if (pair_index++ < previous_pair_counts[i]) {
                                   return false;
                               }
                               const auto product = span(p);
                               if (p.left.start < w.left_start ||
                                   p.left.start + p.left.length > w.left_end ||
                                   p.right.start < w.right_start ||
                                   p.right.start + p.right.length > w.right_end ||
                                   product.second - product.first < int(d.args.len_amp_min) ||
                                   product.second - product.first > int(d.args.len_amp)) {
                                   return true;
                               }
                               auto replacement = original;
                               replacement[i].left = p.left;
                               replacement[i].right = p.right;
                               return !expansion_layout_compatible(original, replacement,
                                                                   d.args.pdr_expansion_bases);
                           }),
            output.pairs.end());
        report << "# constraint_filtered_pairs\t" << i << '\t' << before_count - output.pairs.size()
               << '\n';
        if (output.pairs.size() < previous_pair_counts[i]) {
            throw std::logic_error("Expansion shrank the previous candidate set");
        }
        for (std::size_t j = 0; j < previous_pair_counts[i]; ++j) {
            const auto& prior = d.windows[i].pairs[j];
            if (!same_oligo(output.pairs[j].left, prior.left) ||
                !same_oligo(output.pairs[j].right, prior.right)) {
                throw std::logic_error("Expansion changed the previous candidate prefix");
            }
        }
        report << "# preserved_existing_pairs\t" << i << '\t' << previous_pair_counts[i] << '\n';
        output.pairs_required = true;
    }
    return std::nullopt;
}

// Grow-only attempt (binding search): accept the extended pool without selecting.
static std::optional<ExpansionPassResult> check_grown(Design& d, ExpansionTrial& t) {
    auto& previous_pair_counts = t.previous_pair_counts;
    auto& report = t.report;
    auto& layouts = t.layouts;
    auto& trial = t.trial;
    auto& added = t.added;
    // Keep only additions that survived the window and layout constraints above.
    std::size_t kept = 0;
    for (std::size_t i = 0; i < trial.windows.size(); ++i) {
        kept += trial.windows[i].pairs.size() - previous_pair_counts[i];
    }
    if (!kept) {
        report << "# status\tno_new_pairs_after_constraints\n";
        return ExpansionPassResult{"no_new_pairs_after_constraints", 0};
    }
    for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
        const auto error = expanded_pdr_layout_error(
            layouts[sid], d.segments[sid].tmpl.size(), d.args.len_fu, d.args.len_ru);
        if (!error.empty()) {
            report << "# status\trejected_combined_layout\n# layout_reason\t" << error
                   << '\n';
            return ExpansionPassResult{"rejected_combined_layout", 0};
        }
    }
    added = kept;
    return std::nullopt;
}

// select(C) warm-started from the last accepted panel, then accept only a valid
// layout whose score improves in one pool and worsens in neither.
static std::optional<ExpansionPassResult> select_and_accept(Design& d, ExpansionTrial& t, bool binding_step) {
    auto& prefix = t.prefix;
    auto& original = t.original;
    auto& report = t.report;
    auto& method = t.method;
    auto& layouts = t.layouts;
    auto& layout_index = t.layout_index;
    auto& trial = t.trial;
    auto& added = t.added;
    // Warm start from the last accepted selection: old candidate indices are kept
    // stable below, so its solutions remain valid seeds.
    // Floors are unset during repair moves, so C(W, f) is the cache itself and the
    // index-based warm start stays valid.
    auto selected = select_panel(candidates(trial), trial.args, trial.args.output_file, &d.seeds);
    trial.panel = std::move(selected.panel);
    trial.seeds = std::move(selected.seeds);
    annotate_solution_dimers(trial.segments, trial.panel,
                             d.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
                             d.args.dimer_temp_min.value_or(d.args.temp),
                             d.args.dimer_temp_max.value_or(d.args.temp),
                             trial.args.output_file);
    save_solution(trial.segments, trial.panel, trial.args.output_file + ".bed");
    save_coverage_report(trial.segments, trial.panel, trial.args.output_file);
    bool improved = false, nonworse = true;
    for (int pool : {1, 2}) {
        const auto before = score_pool(original, d.args, pool, binding_step);
        const auto after = score_pool(trial.panel, d.args, pool, binding_step);
        improved |= after > before;
        nonworse &= after >= before;
        if (method == "min-max") {
            report << std::setprecision(17) << "# pool_worst_dg_trial\t" << pool << '\t'
                   << after.front() << '\n';
        }
    }
    bool valid =
        expansion_layout_compatible(original, trial.panel, d.args.pdr_expansion_bases);
    std::string layout_reason = valid ? ""
                                      : "internal coverage loss, terminal shift beyond expansion "
                                        "budget, same-pool overlap or target identity";
    for (const auto& p : trial.panel) {
        const auto interval = span(p);
        const auto length = interval.second - interval.first;
        if (!(length >= int(d.args.len_amp_min) && length <= int(d.args.len_amp) &&
              interval.first >= 0 &&
              interval.second <= int(d.segments[p.segment_id].tmpl.size()))) {
            valid = false;
            layout_reason = "selected product length or target boundary";
        }
    }
    for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
        const auto error = expanded_pdr_layout_error(layouts[sid], d.segments[sid].tmpl.size(),
                                                     d.args.len_fu, d.args.len_ru);
        if (!error.empty()) {
            valid = false;
            layout_reason = error;
        }
    }
    for (std::size_t i = 0; i < trial.panel.size(); ++i) {
        const auto& p = trial.panel[i];
        const auto& w = layouts[p.segment_id][layout_index[i]];
        if (!(p.left.start >= w.left_start && p.left.start + p.left.length <= w.left_end &&
              p.right.start >= w.right_start && p.right.start + p.right.length <= w.right_end)) {
            valid = false;
            layout_reason = "selected primer outside validated expanded window";
        }
    }
    if (!valid || !nonworse || !improved) {
        const std::string status =
            !valid ? "rejected_combined_layout" : "retained_original_objective";
        report << "# status\t" << status << '\n';
        if (!valid) {
            report << "# layout_reason\t" << layout_reason << '\n';
        }
        return ExpansionPassResult{status, added};
    }
    // Preserve old graph/method exports and promote the new graph family.
    const auto directory =
        fs::path(prefix).parent_path().empty() ? fs::path(".") : fs::path(prefix).parent_path();
    const auto old_name = fs::path(prefix).filename().string();
    std::vector<fs::path> files;
    for (const auto& entry : fs::directory_iterator(directory)) {
        if (entry.is_regular_file() &&
            entry.path().filename().string().find(old_name + ".expanded.pool") == 0) {
            files.push_back(entry.path());
        }
    }
    for (const auto& source : files) {
        const auto tail = source.filename().string().substr((old_name + ".expanded").size());
        if (!d.args.dimer_landscape_points && tail.find(".landscape.") != std::string::npos) {
            continue;
        }
        const auto target = fs::path(prefix + tail);
        if (fs::exists(target)) {
            fs::copy_file(target, prefix + ".before-expansion" + tail,
                          fs::copy_options::overwrite_existing);
        }
        fs::copy_file(source, target, fs::copy_options::overwrite_existing);
    }
    return std::nullopt;
}

// Commit the attempt: the extended pool, windows and (unless grow-only) panel become
// the design; rewrite the window and per-PDR candidate reports.
static ExpansionPassResult commit_trial(Design& d, ExpansionTrial& t, bool grow_only) {
    auto& prefix = t.prefix;
    auto& previous_pair_counts = t.previous_pair_counts;
    auto& report = t.report;
    auto& layouts = t.layouts;
    auto& trial = t.trial;
    auto& added = t.added;
    d.windows = std::move(trial.windows);
    if (!grow_only && d.args.dimer_landscape_points &&
        fs::exists(prefix + ".expanded.landscape.svg")) {
        if (fs::exists(prefix + ".landscape.svg")) {
            fs::copy_file(prefix + ".landscape.svg", prefix + ".before-expansion.landscape.svg",
                          fs::copy_options::overwrite_existing);
        }
        fs::copy_file(prefix + ".expanded.landscape.svg", prefix + ".landscape.svg",
                      fs::copy_options::overwrite_existing);
    }
    if (!grow_only) {
        d.panel = std::move(trial.panel);
        d.seeds = std::move(trial.seeds);
    }
    std::ofstream windows(prefix + ".pdr-windows.tsv");
    windows << "segment\ttarget\tleft_start\tleft_end\tright_start\tright_end\n";
    for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
        d.segments[sid].pdr_regions.clear();
        d.segments[sid].pdr_region_lengths.clear();
        for (std::size_t i = 0; i < layouts[sid].size(); ++i) {
            const auto& w = layouts[sid][i];
            d.segments[sid].pdr_regions.insert(d.segments[sid].pdr_regions.end(),
                                                 {index_t(w.left_start), index_t(w.right_start)});
            d.segments[sid].pdr_region_lengths.insert(
                d.segments[sid].pdr_region_lengths.end(),
                {std::size_t(w.left_end - w.left_start), std::size_t(w.right_end - w.right_start)});
            windows << sid << '\t' << i << '\t' << w.left_start << '\t' << w.left_end << '\t'
                    << w.right_start << '\t' << w.right_end << '\n';
        }
    }
    windows.close();
    if (!windows) {
        throw std::runtime_error("Failed writing expanded PDR windows");
    }
    std::vector<std::vector<const PrimerOutput*>> by_segment(d.segments.size());
    std::map<std::size_t, std::size_t> ordinal;
    for (std::size_t output_index = 0; output_index < d.windows.size(); ++output_index) {
        const auto& po = d.windows[output_index];
        const auto n = ordinal[po.segment_id]++;
        by_segment[po.segment_id].push_back(&po);
        const auto path = prefix + ".segment" + std::to_string(po.segment_id) + ".pdr" +
                          std::to_string(n) + ".pair-msa.tsv";
        if (fs::exists(path)) {
            fs::copy_file(path, path + ".before-expansion", fs::copy_options::overwrite_existing);
        }
        std::ofstream msa(path);
        if (!msa) {
            throw std::runtime_error("Cannot write expanded MSA scores");
        }
        msa << "rank\tleft_start\tright_start\tleft_reference_sequence\tright_reference_sequence"
            << "\tjoint_coverage\tjoint_3prime_match\tjoint_bound_"
               "fraction\tbinding_temperature_c\tbinding_concentration_nM\tunknown_fraction\tmsa_"
               "sequences\tkept\tretention_reason\tjoint_coverage_score"
               "\tleft_bound_fraction\tright_bound_fraction\n";
        std::size_t rank = 0;
        for (const auto& pair : po.pairs) {
            const auto& m = pair.msa;
            msa << std::setprecision(17) << ++rank << '\t' << pair.left.start << '\t'
                << pair.right.start << '\t' << pair.left.seq << '\t' << pair.right.seq << '\t'
                << m.joint_coverage << '\t' << m.joint_3prime_match
                << '\t' << m.joint_bound_fraction << '\t' << m.binding_temperature_c << '\t'
                << m.binding_concentration_nM << '\t' << m.unknown_fraction << '\t'
                << m.sequence_count << "\t1\t"
                << (rank <= previous_pair_counts[output_index] ? "kept_from_previous_candidate_set"
                                                               : "kept_expansion_addition")
                << '\t' << m.joint_coverage_score << '\t' << m.left_bound_fraction << '\t'
                << m.right_bound_fraction << '\n';
        }
    }
    for (std::size_t sid = 0; sid < d.segments.size(); ++sid) {
        for (std::size_t n = 0; n < by_segment[sid].size(); ++n) {
            const auto path = prefix + ".segment" + std::to_string(sid) + ".pdr" +
                              std::to_string(n) + ".pairs.tsv";
            if (fs::exists(path)) {
                fs::copy_file(path, path + ".before-expansion",
                              fs::copy_options::overwrite_existing);
            }
            std::ofstream pairs(path);
            pairs << "pair_index\tleft_start\tright_start\tleft_sequence\tright_reference_"
                     "sequence\tproduct_bp\n";
            std::size_t index = 0;
            for (const auto& p : by_segment[sid][n]->pairs) {
                pairs << index++ << '\t' << p.left.start << '\t' << p.right.start << '\t'
                      << p.left.seq << '\t' << p.right.seq << '\t'
                      << p.right.start + p.right.length - p.left.start << '\n';
            }
            pairs.close();
            if (!pairs) {
                throw std::runtime_error("Failed writing expanded pair list");
            }
        }
    }
    const std::string status = grow_only ? "grown" : "accepted";
    report << "# status\t" << status << "\n# added_filtered_pairs\t" << added << '\n';
    return ExpansionPassResult{status, added};
}

// One expansion attempt: widen -> refresh -> select -> accept -> commit (grow-only
// attempts skip selection).
// forced_targets: widen exactly these PDR sides; otherwise the dimer targets.
// binding_step: accept on the full selection tuple, not the dimer terms alone.
// grow_only (binding search): widen the targets and commit the grown candidate pool and
// windows without selecting; d.panel is left for the caller to set.
static ExpansionPassResult expand_once(Design& d,
                                       const std::vector<std::array<bool, 2>>* forced_targets =
                                           nullptr,
                                       bool binding_step = false, bool grow_only = false) {
    ExpansionTrial t;
    if (auto r = begin_trial(d, t, forced_targets, binding_step)) return *r;
    if (auto r = widen_windows(d, t)) return *r;
    if (auto r = refresh_candidates(d, t)) return *r;
    if (grow_only) {
        if (auto r = check_grown(d, t)) return *r;
    } else if (auto r = select_and_accept(d, t, binding_step)) {
        return *r;
    }
    return commit_trial(d, t, grow_only);
}

namespace {
std::array<std::size_t, 2> affected_counts(const Design& d) {
    auto args = d.args;
    args.dimer_select = "min-affected-primers";
    // Terms are (-forbidden, -affected): report the affected-primer count.
    return {std::size_t(-score_pool(d.panel, args, 1).at(1)),
            std::size_t(-score_pool(d.panel, args, 2).at(1))};
}

void save_panel(Design& d, const std::string& prefix) {
    annotate_solution_dimers(d.segments, d.panel,
                             d.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
                             d.args.dimer_temp_min.value_or(d.args.temp),
                             d.args.dimer_temp_max.value_or(d.args.temp), prefix);
    save_solution(d.segments, d.panel, prefix + ".bed");
    save_coverage_report(d.segments, d.panel, prefix);
}

// Preserve the normal top-level filenames for viewers and warm starts, while
// keeping every attempted pass under its own round prefix.
void promote_round(const std::string& round_prefix, const std::string& prefix) {
    const auto directory =
        fs::path(prefix).parent_path().empty() ? fs::path(".") : fs::path(prefix).parent_path();
    const auto round_name = fs::path(round_prefix).filename().string();
    std::vector<fs::path> sources;
    for (const auto& entry : fs::directory_iterator(directory)) {
        if (entry.is_regular_file() &&
            entry.path().filename().string().find(round_name + ".") == 0) {
            sources.push_back(entry.path());
        }
    }
    for (const auto& source : sources) {
        const auto tail = source.filename().string().substr(round_name.size());
        const bool graph = tail.find(".pool") == 0 || tail == ".landscape.svg";
        const bool pairs =
            tail.find(".segment") == 0 && tail.find(".before-expansion") == std::string::npos;
        const bool trial = tail.find(".expanded.") == 0 && tail.find(".expanded.target") != 0;
        if (!(graph || pairs || trial || tail == ".pdr-windows.tsv" || tail == ".expansion.tsv")) {
            continue;
        }
        const auto target = prefix + tail;
        if (graph && fs::exists(target)) {
            fs::copy_file(target, prefix + ".before-expansion" + tail,
                          fs::copy_options::overwrite_existing);
        }
        if (pairs && fs::exists(target)) {
            fs::copy_file(target, target + ".before-expansion",
                          fs::copy_options::overwrite_existing);
        }
        fs::copy_file(source, target, fs::copy_options::overwrite_existing);
    }
}

// Forbidden 3' pairs and affected primers, summed over both pools.
std::array<std::size_t, 2> panel_terms(const std::vector<PrimerResult>& panel,
                                       const Args& base) {
    auto args = base;
    args.dimer_select = "min-affected-primers";
    std::array<std::size_t, 2> terms{0, 0};
    for (int pool : {1, 2}) {
        const auto t = score_pool(panel, args, pool);
        if (t.size() >= 2) {
            terms[0] += std::size_t(-t[0]);
            terms[1] += std::size_t(-t[1]);
        }
    }
    return terms;
}

struct BindingProbe {
    bool clean = false;
    std::size_t forbidden = 0, affected = 0, pairs = 0;
    double binding_min = 0, binding_mean = 0;
    std::vector<PrimerResult> panel;
};

// Select a panel from the pool under `floors`, warm-started from `seed_panel`.
// feasibility: stop at the first clean panel and use a quarter of the restart budget
// (at least 20), since a probe only asks whether a clean panel exists.
// Clean: no forbidden pair, no affected primer, and the layout keeps the reference
// panel's interior coverage (terminal slack --pdr-expansion-bases), with no
// same-pool overlap.
BindingProbe probe_floors(const Design& d, const std::vector<double>& floors,
                          const std::vector<PrimerResult>& seed_panel,
                          const std::vector<PrimerResult>& reference,
                          const std::string& out_prefix, bool feasibility) {
    Design trial = d;
    trial.floors = floors;
    const auto pool = candidates(trial); // C(W, f) at the probed floors.
    trial.panel.clear();
    trial.args.dimer_start_prefix.clear(); // Warm start below, by oligo identity.
    trial.args.output_file = out_prefix;
    if (feasibility) {
        trial.args.dimer_stop_when_clean = true;
        trial.args.dimer_restarts = std::max<std::size_t>(20, d.args.dimer_restarts / 4);
    }
    BindingProbe result;
    for (const auto& output : pool) {
        result.pairs += output.pairs.size();
    }
    const auto seeds = seeds_from_panel(pool, seed_panel, trial.args);
    trial.panel =
        select_panel(pool, trial.args, trial.args.output_file, seeds.empty() ? nullptr : &seeds)
            .panel;
    annotate_solution_dimers(trial.segments, trial.panel,
                             d.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
                             d.args.dimer_temp_min.value_or(d.args.temp),
                             d.args.dimer_temp_max.value_or(d.args.temp), out_prefix);
    result.panel = std::move(trial.panel);
    const auto terms = panel_terms(result.panel, d.args);
    result.forbidden = terms[0];
    result.affected = terms[1];
    double sum = 0;
    std::size_t n = 0;
    result.binding_min = 1;
    for (const auto& p : result.panel) {
        if (p.msa.sequence_count) {
            result.binding_min = std::min(result.binding_min, p.msa.joint_bound_fraction);
            sum += p.msa.joint_bound_fraction;
            ++n;
        }
    }
    result.binding_min = n ? result.binding_min : 0;
    result.binding_mean = n ? sum / n : 0;
    result.clean = result.forbidden == 0 && result.affected == 0 &&
                   result.panel.size() == reference.size() &&
                   expansion_layout_compatible(reference, result.panel,
                                               d.args.pdr_expansion_bases);
    return result;
}

} // namespace

bool binding_phase_enabled(const Args& args) {
    return selected_objective(args) == "min-affected-primers" &&
           args.pdr_expansion_binding_rounds > 0;
}

std::string run_moves(Design& d) {
    // The phase 1 loop (see LoopStep in design.hpp): every iteration runs the same six
    // steps; iteration 0 starts from the selection made on C(W0) with f = 0.
    std::optional<RunLogBlock> loop_block;
    loop_block.emplace("Optimization loop (widen blockers, raise floors)");
    const auto limit = d.args.pdr_expansion_rounds;
    if (limit < 1 || limit > 5) {
        throw std::runtime_error("--pdr-expansion-rounds must be in 1..5");
    }
    const auto prefix = d.args.output_file;
    const bool minmax = selected_objective(d.args) == "min-max";
    // Raising floors needs the selection's binding tie-break (min-affected-primers).
    const std::size_t binding_limit =
        binding_phase_enabled(d.args) ? d.args.pdr_expansion_binding_rounds : 0;
    const std::size_t total_limit = limit + binding_limit;
    const double resolution = d.args.pdr_expansion_binding_resolution;
    // The panel and layout before the loop, for <prefix>.expansion-changes.svg.
    const auto panel_before = d.panel;
    const auto segments_before = d.segments;
    std::ofstream audit(prefix + ".expansion-rounds.tsv");
    if (!audit) {
        throw std::runtime_error("Cannot write expansion-round audit");
    }
    audit << "round\tstatus\tpool1_before\tpool2_before\tpool1_after\tpool2_after\tadded_filtered_"
             "pairs\tprefix"
          << "\texpansion_objective\tpool1_worst_dg_before\tpool2_worst_dg_before\tpool1_worst_dg_"
             "after\tpool2_worst_dg_after\tstep\ttarget\n";
    // Inner runs (Primer3 on widened windows, selections) go here, not to the console.
    const auto details = prefix + ".expansion-details.log";
    std::ofstream(details, std::ios::trunc).close();
    {
        QuietScope quiet(details);
        save_panel(d, prefix + ".before-expansion"); // The panel the loop starts from.
    }
    std::ofstream search;
    if (binding_limit) {
        search.open(prefix + ".binding-search.tsv");
        if (!search) {
            throw std::runtime_error("Cannot write binding-search audit");
        }
        search << "search\tfloor\tclean\tforbidden\taffected\tbinding_min\tbinding_mean"
                  "\tcandidate_pairs\tactive\tprobe\n";
    }
    auto worst_energies = [&]() {
        auto args = d.args;
        args.dimer_select = "min-max";
        return std::array<double, 2>{score_pool(d.panel, args, 1).front(),
                                     score_pool(d.panel, args, 2).front()};
    };
    const std::size_t n = d.windows.size();
    std::vector<double> floors(n, 0.0);
    std::vector<char> frozen(n, 0);
    std::vector<std::string> reason(n);
    auto best_of = [&](std::size_t i) {
        double best = 0;
        for (const auto& pair : d.windows[i].pairs) {
            best = std::max(best, pair.msa.joint_bound_fraction);
        }
        return best;
    };
    auto bound_of = [](const PrimerResult& p) {
        return p.msa.sequence_count ? p.msa.joint_bound_fraction : 0.0;
    };
    auto binding_of = [&](const std::vector<PrimerResult>& panel) {
        double bmin = 1, bsum = 0;
        std::size_t k = 0;
        for (const auto& p : panel) {
            if (p.msa.sequence_count) {
                bmin = std::min(bmin, p.msa.joint_bound_fraction);
                bsum += p.msa.joint_bound_fraction;
                ++k;
            }
        }
        return ::binding_text(k ? bmin : 0, k ? bsum / k : 0);
    };
    auto active_count = [&]() {
        return std::size_t(std::count(frozen.begin(), frozen.end(), 0));
    };
    double level = 0;
    auto floors_at = [&](double at) {
        auto f = floors;
        for (std::size_t i = 0; i < n; ++i) {
            if (!frozen[i]) {
                f[i] = std::min(at, best_of(i));
            }
        }
        return f;
    };
    // C(W, f) is the cache itself while L = 0, which keeps candidate indices (and the
    // index-based warm start of repair trials) stable.
    auto apply_floors = [&]() {
        d.floors = level > 0 ? floors : std::vector<double>{};
    };
    auto pool_size = [&]() {
        std::size_t pairs = 0;
        for (const auto& output : candidates(d)) {
            pairs += output.pairs.size();
        }
        return pairs;
    };
    auto clean_of = [&](const std::vector<PrimerResult>& panel) {
        if (minmax) {
            return false; // min-max always has a bottleneck to widen.
        }
        const auto terms = panel_terms(panel, d.args);
        return terms[0] + terms[1] == 0;
    };
    // Per-pool dimer terms: improved in one pool and worse in neither.
    auto compare_pools = [&](const std::vector<PrimerResult>& before,
                             const std::vector<PrimerResult>& after) {
        bool improved = false, nonworse = true;
        for (int pool : {1, 2}) {
            const auto b = score_pool(before, d.args, pool);
            const auto a = score_pool(after, d.args, pool);
            improved |= a > b;
            nonworse &= a >= b;
        }
        return std::make_pair(improved, nonworse);
    };
    const auto try_prefix = prefix + ".binding-try";
    const auto best_prefix = prefix + ".binding-best";
    std::size_t search_index = 0;
    std::string trace; // "0.312+ 0.406- ..." for the current level search
    auto probe_header = [&]() {
        std::ostringstream header;
        header << std::right << std::setw(9) << "Floor" << std::setw(7) << "Clean"
               << std::setw(11) << "Forbidden" << std::setw(10) << "Affected" << std::setw(8)
               << "Pairs" << std::setw(10) << "Bind min" << std::setw(11) << "Bind mean"
               << std::setw(10) << "Time (s)" << "  Probe";
        const std::string rule(86, '-');
        std::cout << rule << '\n' << header.str() << '\n' << rule << '\n';
    };
    auto probe_rule = [&]() { std::cout << std::string(86, '-') << '\n'; };
    // One probe: a selection from C(W, f) at level `at` (feasibility: stop at the first
    // clean panel with a quarter of the restarts; otherwise the full budget).
    auto probe = [&](double at, const std::vector<PrimerResult>& seed,
                     const std::vector<PrimerResult>& ref, const std::string& kind,
                     bool feasibility = true) {
        const auto started = std::chrono::steady_clock::now();
        BindingProbe r;
        {
            QuietScope quiet(details);
            r = probe_floors(d, floors_at(at), seed, ref, try_prefix, feasibility);
        }
        const double seconds =
            std::chrono::duration<double>(std::chrono::steady_clock::now() - started).count();
        std::ostringstream row;
        row << std::right << std::fixed << std::setw(9) << std::setprecision(3) << at
            << std::setw(7) << (r.clean ? "yes" : "no") << std::setw(11) << r.forbidden
            << std::setw(10) << r.affected << std::setw(8) << r.pairs << std::setw(10)
            << r.binding_min << std::setw(11) << r.binding_mean << std::setw(10)
            << std::setprecision(1) << seconds << "  " << kind;
        std::cout << row.str() << '\n';
        if (search) {
            search << search_index << '\t' << std::setprecision(6) << at << '\t' << r.clean
                   << '\t' << r.forbidden << '\t' << r.affected << '\t' << r.binding_min << '\t'
                   << r.binding_mean << '\t' << r.pairs << '\t' << active_count() << '\t' << kind
                   << '\n';
            search.flush();
        }
        if (kind == "search") {
            std::ostringstream item;
            item << std::fixed << std::setprecision(3) << at << (r.clean ? "+" : "-");
            trace += (trace.empty() ? "" : " ") + item.str();
        }
        return r;
    };
    auto blockers_of = [&](const std::vector<PrimerResult>& panel,
                           std::vector<std::array<bool, 2>>& sides) {
        std::vector<std::size_t> found;
        sides.assign(n, {false, false});
        for (std::size_t i = 0; i < n && i < panel.size(); ++i) {
            const bool left = !panel[i].left.dimer_risk.partners.empty();
            const bool right = !panel[i].right.dimer_risk.partners.empty();
            if (!frozen[i] && (left || right)) {
                found.push_back(i);
                sides[i] = {left, right};
            }
        }
        return found;
    };
    if (binding_limit) {
        std::cout << "Binding search (progressive filling): resolution " << resolution
                  << ", up to " << binding_limit << " widenings; probe details in " << details
                  << " and " << prefix << ".binding-search.tsv\n";
    }

    std::string stop_reason;
    std::string last_accepted, last_attempt, promote_prefix;
    std::size_t completed = 0, accepted = 0, round = 0, repair_used = 0, binding_used = 0;
    std::size_t freeze_events = 0, level_searches = 0;
    double level_start = -1;
    bool c_changed = false;   // C(W, f) changed since the last full selection
    bool stopping = false;    // step 6 stopped; one last iteration if C changed
    const std::string binding_before = binding_of(d.panel);
    // Step 6 output: what step 1 of the next iteration widens.
    enum class Pending { none, repair, binding } pending = Pending::none;
    std::vector<std::size_t> pending_windows;
    std::vector<std::array<bool, 2>> pending_sides;
    double pending_at = -1;

    try {
        for (std::size_t k = 0;; ++k) {
            LoopStep row;
            // Incumbent at the start of the iteration (restored by an undo).
            const auto inc_panel = d.panel;
            const auto inc_seeds = d.seeds;
            const auto inc_windows = d.windows;
            const auto inc_segments = d.segments;
            const auto inc_floors = floors;
            const auto inc_frozen = frozen;
            const auto inc_reason = reason;
            const double inc_level = level;
            const bool inc_clean = clean_of(inc_panel);
            // Whether the incumbent still needs a full selection (it came from a probe).
            const bool inc_c_changed = c_changed;
            bool undone = false;      // step 5 undid this iteration's widening
            bool widened = false;     // step 1 changed W
            bool selected = false;    // step 3 ran a selection
            std::string status;       // repair trial status, or the binding growth status
            std::string round_prefix;

            // ---- Steps 1-3 (and the dimer acceptance of step 5 while the panel has
            // conflicts: a repair trial widens, refreshes, selects and rolls back itself).
            if (k == 0) {
                row.w_change = "W0 (layout, " + std::to_string(n) + " windows)";
                row.candidates = std::to_string(pool_size());
                selected = true; // The selection from C(W0) made before the loop.
                status = "selected";
            } else if (pending == Pending::repair) {
                ++round;
                ++repair_used;
                round_prefix = total_limit == 1 ? prefix : prefix + ".round" + std::to_string(round);
                RunLogBlock block("Round " + std::to_string(round) + " (" +
                                  (minmax ? std::string("widen bottleneck PDRs")
                                          : "widen PDRs of affected primers") + ")");
                const auto before = affected_counts(d);
                const auto worst_before = worst_energies();
                d.args.output_file = round_prefix;
                const auto result = [&] {
                    QuietScope quiet(details);
                    return expand_once(d, nullptr, false);
                }();
                d.args.output_file = prefix;
                const auto after = affected_counts(d);
                const auto worst_after = worst_energies();
                ++completed;
                last_attempt = round_prefix;
                if (total_limit > 1) {
                    QuietScope quiet(details);
                    save_panel(d, round_prefix);
                }
                audit << round << '\t' << result.status << '\t' << before[0] << '\t' << before[1]
                      << '\t' << after[0] << '\t' << after[1] << '\t' << result.added << '\t'
                      << round_prefix << '\t' << selected_objective(d.args)
                      << std::setprecision(17) << '\t' << worst_before[0] << '\t'
                      << worst_before[1] << '\t' << worst_after[0] << '\t' << worst_after[1]
                      << "\tdimer\t.\n";
                audit.flush();
                block.complete(result.status + "; affected primers " +
                               std::to_string(before[0] + before[1]) + " -> " +
                               std::to_string(after[0] + after[1]));
                status = result.status;
                widened = true;
                row.w_change = minmax ? std::string("widen bottleneck PDRs")
                                      : "widen PDRs of " + std::to_string(before[0] + before[1]) +
                                            " affected primers";
                row.candidates = "+" + std::to_string(result.added);
                if (status == "accepted") {
                    selected = true;
                    row.candidates = std::to_string(pool_size()) + " (+" +
                                     std::to_string(result.added) + ")";
                    promote_prefix = round_prefix;
                }
            } else if (pending == Pending::binding) {
                ++round;
                ++binding_used;
                round_prefix = prefix + ".round" + std::to_string(round);
                std::ostringstream title;
                title << "Round " << round << " (binding: widen PDRs of "
                      << pending_windows.size() << " windows blocking floor " << std::fixed
                      << std::setprecision(3) << pending_at << ")";
                RunLogBlock block(title.str());
                d.args.output_file = round_prefix;
                const auto worst = worst_energies();
                const auto before = affected_counts(d);
                const auto result = [&] {
                    QuietScope quiet(details);
                    return expand_once(d, &pending_sides, false, true);
                }();
                d.args.output_file = prefix;
                d.panel = inc_panel;
                ++completed;
                last_attempt = round_prefix;
                audit << round << '\t' << result.status << '\t' << before[0] << '\t'
                      << before[1] << "\t.\t.\t" << result.added << '\t' << round_prefix
                      << '\t' << selected_objective(d.args) << std::setprecision(17) << '\t'
                      << worst[0] << '\t' << worst[1] << "\t.\t.\tbinding\t.\n";
                audit.flush();
                block.complete(result.status + "; " + std::to_string(result.added) +
                               " candidate pairs added");
                status = result.status;
                row.w_change = "widen " + std::to_string(pending_windows.size()) +
                               " blocking " + ::binding_text(pending_at, 0).substr(0, 5);
                if (status == "grown") {
                    widened = true;
                    c_changed = true;
                    row.candidates = "+" + std::to_string(result.added);
                } else {
                    // Nothing to add: these windows cannot be lifted.
                    d.windows = inc_windows;
                    d.segments = inc_segments;
                    for (auto i : pending_windows) {
                        frozen[i] = 1;
                        floors[i] = std::min(level, best_of(i));
                        reason[i] = "blocked; no wider candidates";
                    }
                    ++freeze_events;
                    row.w_change += " (" + status + "; frozen)";
                }
            } else {
                row.w_change = "unchanged";
            }
            pending = Pending::none;
            // Step 3: a full-budget selection when C(W, f) changed (widened or raised floors)
            // and the panel is clean (repair trials select themselves).
            if (c_changed && (inc_clean || k == 0)) {
                apply_floors();
                const auto sel_prefix = widened ? round_prefix : best_prefix;
                auto args = d.args;
                args.output_file = sel_prefix;
                const auto pool = candidates(d);
                std::size_t pairs = 0;
                for (const auto& output : pool) {
                    pairs += output.pairs.size();
                }
                const auto seeds = seeds_from_panel(pool, inc_panel, args);
                RunLogBlock block("Selection from C(W, f) (" + std::to_string(pairs) +
                                  " candidate pairs)");
                {
                    QuietScope quiet(details);
                    auto out = select_panel(pool, args, sel_prefix,
                                            level > 0 || seeds.empty() ? (seeds.empty() ? nullptr : &seeds)
                                                                       : &d.seeds);
                    d.panel = std::move(out.panel);
                    d.seeds = std::move(out.seeds);
                    save_panel(d, sel_prefix);
                }
                const auto state = panel_state(d.panel, d.args);
                block.complete(conflicts_text(state.forbidden, state.affected) +
                               " forbidden/affected; pair binding min/mean " + binding_of(d.panel));
                if (search) {
                    search << search_index << '\t' << std::setprecision(6) << level << '\t'
                           << clean_of(d.panel) << '\t' << state.forbidden << '\t'
                           << state.affected << '\t' << state.binding_min << '\t'
                           << state.binding_mean << '\t' << pairs << '\t' << active_count()
                           << "\tfinal\n";
                }
                row.candidates = widened ? std::to_string(pairs) + " (" + row.candidates + ")"
                                         : std::to_string(pairs);
                selected = true;
                c_changed = false;
                if (!widened) {
                    promote_prefix = sel_prefix;
                }
            }
            if (selected) {
                const auto state = panel_state(d.panel, d.args);
                row.conflicts = conflicts_text(state.forbidden, state.affected);
                row.binding = binding_of(d.panel);
            }

            // ---- Step 4: raise f (only once the panel is clean: conflicts come first).
            bool stop_now = stopping;
            std::vector<PrimerResult> lowest_failure; // Panel of the lowest failed probe.
            if (!stop_now && binding_limit && clean_of(d.panel) && active_count()) {
                // The panel itself satisfies its weakest selected pair.
                double weakest = 1;
                for (const auto& p : d.panel) {
                    weakest = std::min(weakest, bound_of(p));
                }
                level = std::max(level, weakest);
                if (level_start < 0) {
                    level_start = level;
                }
                std::size_t at_best = 0;
                for (std::size_t i = 0; i < n; ++i) {
                    if (!frozen[i] && best_of(i) <= level + 1e-12) {
                        frozen[i] = 1;
                        floors[i] = best_of(i);
                        reason[i] = "at window best";
                        ++at_best;
                    }
                }
                row.at_best = at_best;
                row.active = active_count();
                for (std::size_t i = 0; i < n; ++i) {
                    if (!frozen[i]) {
                        floors[i] = std::min(level, best_of(i));
                    }
                }
                if (active_count()) {
                    double hi = level;
                    for (std::size_t i = 0; i < n; ++i) {
                        if (!frozen[i]) {
                            hi = std::max(hi, best_of(i));
                        }
                    }
                    const double lo_start = level;
                    double lo = level;
                    trace.clear();
                    auto best_panel = d.panel;
                    RunLogBlock search_block("Binding search " + std::to_string(search_index) +
                                             " (" + std::to_string(active_count()) +
                                             " active windows)");
                    const bool probed = hi - lo > resolution;
                    if (probed) {
                        probe_header();
                    }
                    while (hi - lo > resolution) {
                        const double mid = 0.5 * (lo + hi);
                        auto r = probe(mid, best_panel, inc_panel, "search");
                        if (r.clean) {
                            lo = mid;
                            best_panel = std::move(r.panel);
                        } else {
                            hi = mid;
                            lowest_failure = std::move(r.panel);
                        }
                    }
                    if (probed) {
                        probe_rule();
                    }
                    const bool gained = lo > lo_start + 1e-12;
                    row.level_from = lo_start;
                    row.level_to = gained ? lo : lo_start;
                    row.probes = int(std::count(trace.begin(), trace.end(), ' ') +
                                     (trace.empty() ? 0 : 1));
                    search_block.complete("probes " + (trace.empty() ? std::string("none") : trace) +
                                          " (+ clean, - not); " +
                                          (gained ? "floor " + ::binding_text(lo_start, lo)
                                                  : "no gain"));
                    ++search_index;
                    ++level_searches;
                    if (gained) {
                        level = lo;
                        d.panel = std::move(best_panel);
                        for (std::size_t i = 0; i < n; ++i) {
                            if (!frozen[i]) {
                                floors[i] = std::min(level, best_of(i));
                            }
                        }
                        c_changed = true; // C(W, f) shrank: the next iteration reselects.
                    }
                }
                apply_floors();
            }

            // ---- Step 5: accept or undo. A widening must lower the conflicts or raise L;
            // other iterations keep their result unless it is worse.
            if (k == 0) {
                row.result = "start";
            } else if (pending_windows.empty() && !widened && status.empty()) {
                // No widening: keep the selection unless it is worse than the incumbent.
                const auto [improved, nonworse] = compare_pools(inc_panel, d.panel);
                (void)improved;
                if (nonworse || !inc_clean) {
                    row.result = selected ? "kept" : (level > inc_level + 1e-12 ? "raised" : "-");
                } else {
                    d.panel = inc_panel;
                    d.seeds = inc_seeds;
                    row.result = "worse; incumbent kept";
                }
            } else if (status != "" && status != "grown" && !widened) {
                row.result = status; // Binding growth failed: windows frozen above.
            } else if (!inc_clean) {
                // Repair trial: the dimer acceptance already ran (and rolled back if needed).
                row.result = status;
                if (status == "accepted") {
                    ++accepted;
                    last_accepted = round_prefix;
                } else {
                    stop_reason = status;
                    stop_now = true;
                }
            } else {
                const auto [improved, nonworse] = compare_pools(inc_panel, d.panel);
                const bool valid = d.panel.size() == inc_panel.size() &&
                                   expansion_layout_compatible(inc_panel, d.panel,
                                                               d.args.pdr_expansion_bases);
                const bool raised = level > inc_level + 1e-12;
                if (valid && nonworse && (improved || raised)) {
                    row.result = "accepted";
                    ++accepted;
                    last_accepted = round_prefix;
                    promote_prefix = round_prefix;
                } else {
                    // Undo, and freeze the widened windows: widening did not lift them.
                    d.panel = inc_panel;
                    d.seeds = inc_seeds;
                    d.windows = inc_windows;
                    d.segments = inc_segments;
                    floors = inc_floors;
                    frozen = inc_frozen;
                    reason = inc_reason;
                    level = inc_level;
                    c_changed = inc_c_changed;
                    undone = true;
                    for (auto i : pending_windows) {
                        if (!frozen[i]) {
                            frozen[i] = 1;
                            floors[i] = std::min(level, best_of(i));
                            reason[i] = "blocked; widening did not help";
                        }
                    }
                    ++freeze_events;
                    apply_floors();
                    row.result = "undone; froze " + std::to_string(pending_windows.size());
                }
            }
            pending_windows.clear();

            // ---- Step 6: what blocks progress, for step 1 of the next iteration.
            if (!stop_now) {
                if (!clean_of(d.panel)) {
                    if (repair_used < limit) {
                        pending = Pending::repair;
                        const auto counts = affected_counts(d);
                        row.next = minmax ? std::string("bottleneck -> widen")
                                          : std::to_string(counts[0] + counts[1]) +
                                                " affected -> widen";
                    } else {
                        stop_reason = "round_limit";
                        row.next = "conflicts remain; repair budget used -> stop";
                        stop_now = true;
                    }
                } else if (!binding_limit) {
                    stop_reason = "no_affected_primers";
                    row.next = "clean -> stop";
                    stop_now = true;
                } else if (!active_count()) {
                    stop_reason = "all_windows_frozen";
                    row.next = "all windows frozen -> stop";
                    stop_now = true;
                } else if (undone) {
                    // Fewer active windows now: the next iteration raises L for them first.
                    row.next = "raise L over " + std::to_string(active_count()) + " active";
                } else {
                    const double next = level + resolution;
                    probe_header();
                    auto blocked = probe(next, d.panel, d.panel, "blocking");
                    std::vector<std::array<bool, 2>> sides;
                    std::vector<std::size_t> blockers;
                    if (blocked.clean) {
                        blockers.clear();
                    } else {
                        blockers = blockers_of(blocked.panel, sides);
                        if (blockers.empty() && !lowest_failure.empty()) {
                            blockers = blockers_of(lowest_failure, sides);
                        }
                        if (blockers.empty()) {
                            auto recheck = probe(next, d.panel, d.panel, "recheck", false);
                            if (recheck.clean) {
                                blocked = std::move(recheck);
                            } else {
                                blockers = blockers_of(recheck.panel, sides);
                            }
                        }
                    }
                    probe_rule();
                    const std::string at = ::binding_text(next, 0).substr(0, 5);
                    if (blocked.clean) {
                        // One step up is clean after all: take it (L rises, C changes).
                        level = next;
                        d.panel = std::move(blocked.panel);
                        for (std::size_t i = 0; i < n; ++i) {
                            if (!frozen[i]) {
                                floors[i] = std::min(level, best_of(i));
                            }
                        }
                        apply_floors();
                        c_changed = true;
                        row.next = at + " clean -> raise L";
                    } else if (blockers.empty()) {
                        const auto count = active_count();
                        for (std::size_t i = 0; i < n; ++i) {
                            if (!frozen[i]) {
                                frozen[i] = 1;
                                reason[i] = "no clean panel above level";
                            }
                        }
                        ++freeze_events;
                        stop_reason = "all_windows_frozen";
                        row.next = "no active blocker at " + at + " -> freeze " +
                                   std::to_string(count) + "; stop";
                        stop_now = true;
                    } else if (binding_used < binding_limit) {
                        pending = Pending::binding;
                        pending_windows = blockers;
                        pending_sides = sides;
                        pending_at = next;
                        row.next = std::to_string(blockers.size()) + " blocking " + at +
                                   " -> widen";
                    } else {
                        for (auto i : blockers) {
                            frozen[i] = 1;
                            floors[i] = std::min(level, best_of(i));
                            reason[i] = "blocked; widening budget used";
                        }
                        ++freeze_events;
                        row.next = std::to_string(blockers.size()) + " blocking " + at +
                                   " -> freeze (budget used)";
                    }
                }
            }
            if (stopping) {
                row.next = "stop";
            }
            log_loop_step(d, std::move(row));
            if (stopping) {
                break;
            }
            if (stop_now) {
                // A last iteration reselects if C(W, f) changed since the last selection.
                if (!c_changed || !clean_of(d.panel)) {
                    break;
                }
                stopping = true;
            }
        }
    } catch (...) {
        d.args.output_file = prefix;
        throw;
    }
    d.args.output_file = prefix;
    d.floors = level > 0 ? floors : std::vector<double>{};
    if (total_limit > 1) {
        // Windows and pair lists of the last kept widening, then the graph files of the
        // selection that produced the panel.
        if (!last_accepted.empty()) {
            promote_round(last_accepted, prefix);
        } else if (promote_prefix.empty() && !last_attempt.empty()) {
            promote_round(last_attempt, prefix);
        }
        if (!promote_prefix.empty() && promote_prefix != last_accepted) {
            promote_round(promote_prefix, prefix);
        }
    }
    std::string binding_summary;
    if (binding_limit) {
        // How the windows ended (per-window detail: .binding-floors.tsv).
        std::map<std::string, std::size_t> outcome;
        for (std::size_t i = 0; i < n; ++i) {
            ++outcome[frozen[i] ? reason[i] : std::string("active")];
        }
        std::vector<std::vector<std::string>> rows{{"Windows", "Stopped because"}};
        for (const auto& [why, count] : outcome) {
            rows.push_back({std::to_string(count), why});
        }
        std::cout << "Binding floors by window (details: " << prefix << ".binding-floors.tsv)\n";
        print_table(std::cout, rows, {false, true});
        std::ofstream table(prefix + ".binding-floors.tsv");
        table << "window\tsegment\tpool\tbest_bound\tfloor\tselected_bound\tstatus\n"
              << std::setprecision(6);
        for (std::size_t i = 0; i < n; ++i) {
            table << i << '\t' << d.windows[i].segment_id << '\t'
                  << (i < d.panel.size() ? d.panel[i].pool : 0) << '\t' << best_of(i) << '\t'
                  << floors[i] << '\t' << (i < d.panel.size() ? bound_of(d.panel[i]) : 0.0)
                  << '\t' << (frozen[i] ? reason[i] : std::string("active")) << '\n';
        }
        search << "# floor_start\t" << std::max(0.0, level_start) << "\n# floor_final\t" << level
               << "\n# resolution\t" << resolution << "\n# widenings\t" << binding_used
               << "\n# freeze_events\t" << freeze_events << "\n# stop_reason\t" << stop_reason
               << '\n';
        search.close();
        binding_summary = binding_before + " -> " + binding_of(d.panel);
        std::cout << "Binding moves (progressive filling of per-PDR floors): pair binding "
                     "min/mean "
                  << binding_summary << "; " << level_searches << " level searches, "
                  << binding_used << " widenings\n";
    }
    audit << "# requested_rounds\t" << limit << "\n# requested_binding_rounds\t" << binding_limit
          << "\n# completed_rounds\t" << completed << "\n# accepted_rounds\t" << accepted
          << "\n# stop_reason\t" << stop_reason << '\n';
    if (!binding_summary.empty()) {
        audit << "# binding\t" << binding_summary << '\n';
    }
    audit.close();
    if (!audit) {
        throw std::runtime_error("Failed writing expansion-round audit");
    }
    write_expansion_changes_svg(prefix, d.args, segments_before, d.segments, panel_before,
                                d.panel);
    std::ofstream report(prefix + ".expansion.tsv", std::ios::app);
    report << "# requested_rounds\t" << limit << "\n# requested_binding_rounds\t" << binding_limit
           << "\n# completed_rounds\t" << completed << "\n# accepted_rounds\t" << accepted
           << "\n# stop_reason\t" << stop_reason << '\n';
    report.close();
    std::ostringstream summary;
    summary << d.loop.size() << " iterations, " << completed << " widenings (" << repair_used
            << " repair, " << binding_used << " binding), " << accepted
            << " accepted; stopped: " << stop_reason;
    if (!binding_summary.empty()) {
        summary << "; pair binding min/mean " << binding_summary;
    }
    std::cout << "Phase 1: " << summary.str() << '\n';
    if (!minmax) {
        const auto terms = panel_terms(d.panel, d.args);
        if (terms[0] + terms[1] > 0) {
            std::cout << "WARNING: the panel is not clean: " << terms[0]
                      << " forbidden 3' pairs, " << terms[1]
                      << " affected primers remain (see " << prefix
                      << ".bad-dimers.tsv); do not order it as is\n";
            std::cerr << "WARNING: panel not clean (" << terms[0] << " forbidden, " << terms[1]
                      << " affected)\n";
        }
    }
    loop_block->complete(summary.str());
    return summary.str();
}
