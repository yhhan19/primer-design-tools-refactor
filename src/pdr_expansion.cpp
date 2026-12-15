#include "pipeline.hpp"
#include "pdr_layout.hpp"
#include "run_log.hpp"
#include <chrono>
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

std::string expansion_method(const Args& args) {
    return args.dimer_select.empty() ? args.dimer_methods.substr(0, args.dimer_methods.find(','))
                                     : args.dimer_select;
}

// with_binding (min-affected-primers only): append the selection's tie-breaks, the
// dimer-load band and min/mean pair binding, so binding rounds use the full tuple.
std::vector<double> objective(const std::vector<PrimerResult>& panel, const Args& args, int pool,
                              bool with_binding = false) {
    std::vector<const PrimerResult*> selected;
    for (const auto& p : panel) {
        if (p.pool == std::size_t(pool)) {
            selected.push_back(&p);
        }
    }
    if (selected.empty()) {
        return {0};
    }
    std::vector<std::string> primers;
    for (const auto* p : selected) {
        primers.push_back(p->left.seq);
        primers.push_back(revcomp(p->right.seq));
    }
    std::vector<double> edges;
    std::vector<bool> affected(primers.size(), false);
    const auto cutoff = args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff);
    double severity = 0, sum = 0, bad = 0, load = 0, forbidden = 0;
    const double load_conc = Thal::dna_conc_nM();
    // q == p is the primer's self-dimer, counted once like a pair (as in the graph).
    for (std::size_t p = 0; p < primers.size(); ++p) {
        for (std::size_t q = p; q < primers.size(); ++q) {
            const double dg = Thal::compute_dimer_worst_dg(primers[p], primers[q],
                                                           args.dimer_temp_min.value_or(args.temp),
                                                           args.dimer_temp_max.value_or(args.temp));
            edges.push_back(dg);
            sum += dg;
            load += dimer_bound_fraction(dg, args.dimer_temp_min.value_or(args.temp), load_conc,
                                         false);
            forbidden += dg <= kForbiddenDimerDg / 2;
            if (dg < cutoff) {
                affected[p] = affected[q] = true;
                ++bad;
                severity += cutoff - dg;
            }
        }
    }
    const auto method = expansion_method(args);
    if (method == "min-affected-primers") {
        // Same order as the selection: forbidden 3' matches, then affected primers.
        std::vector<double> terms = {-forbidden,
                                     -double(std::count(affected.begin(), affected.end(), true))};
        if (with_binding) {
            double bmin = 0, bsum = 0;
            std::size_t scored = 0;
            for (const auto* p : selected) {
                if (p->msa.sequence_count) {
                    bmin = scored ? std::min(bmin, p->msa.joint_bound_fraction)
                                  : p->msa.joint_bound_fraction;
                    bsum += p->msa.joint_bound_fraction;
                    ++scored;
                }
            }
            terms.insert(terms.end(), {-dimer_load_band(load), bmin, scored ? bsum / scored : 0});
        }
        return terms;
    }
    if (method == "min-affected-amplicons") {
        double count = 0;
        for (std::size_t i = 0; i < affected.size(); i += 2) {
            count += affected[i] || affected[i + 1];
        }
        return {-count, -severity};
    }
    if (method == "min-below-cutoff") {
        return {-bad};
    }
    if (method == "sum") {
        return {sum};
    }
    const std::size_t allowed =
        method == "top-k-bound" ? std::size_t(std::floor(static_cast<long double>(edges.size()) *
                                                         args.dimer_bad_percent / 100))
                                : 0;
    std::nth_element(edges.begin(), edges.begin() + allowed, edges.end());
    return {edges[allowed]};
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

// forced_targets: widen exactly these PDR sides; otherwise the dimer targets.
// binding_step: accept on the full selection tuple, not the dimer terms alone.
// grow_only (binding search): widen the targets and commit the grown candidate pool and
// windows without selecting; ctx.solution_primers is left for the caller to set.
static ExpansionPassResult expand_once(PipelineContext& ctx, const std::string& seed_prefix,
                                       const std::vector<std::array<bool, 2>>* forced_targets =
                                           nullptr,
                                       bool binding_step = false, bool grow_only = false) {
    if (ctx.args.pdr_search != "midpoint") {
        throw std::runtime_error("Expansion requires midpoint mode");
    }
    if (ctx.solution_primers.size() != ctx.filtered_primers.size()) {
        throw std::runtime_error("Expansion requires a complete current panel");
    }
    const auto prefix = ctx.args.output_file;
    auto original = ctx.solution_primers;
    std::vector<std::size_t> previous_pair_counts;
    for (const auto& output : ctx.filtered_primers) {
        previous_pair_counts.push_back(output.pairs.size());
    }
    annotate_solution_dimers(
        ctx.segments, original, ctx.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
        ctx.args.dimer_temp_min.value_or(ctx.args.temp),
        ctx.args.dimer_temp_max.value_or(ctx.args.temp), prefix + ".before-expansion");
    save_solution(ctx.segments, original, prefix + ".before-expansion.bed");
    std::ofstream report(prefix + ".expansion.tsv");
    if (!report) {
        throw std::runtime_error("Cannot write expansion audit");
    }
    report << "# terminal_shift_tolerance_bp\t" << ctx.args.pdr_expansion_bases << '\n';
    const auto method = expansion_method(ctx.args);
    std::vector<std::array<bool, 2>> targets(original.size());
    if (forced_targets) {
        targets = *forced_targets;
    } else if (method == "min-max") {
        targets = minmax_expansion_targets(original, ctx.args);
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
                   << objective(original, ctx.args, pool).front() << '\n';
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
    PipelineContext screening;
    screening.args = ctx.args;
    screening.args.output_file = prefix + ".expanded";
    screening.segments = ctx.segments;
    for (auto& s : screening.segments) {
        s.candidate_primers.clear();
        s.filtered_primers.clear();
    }
    std::vector<std::vector<std::size_t>> mapping(ctx.segments.size());
    std::vector<std::vector<PDRLayoutWindow>> layouts(ctx.segments.size());
    std::vector<std::size_t> layout_index(original.size());
    for (std::size_t i = 0; i < original.size(); ++i) {
        const auto& po = ctx.filtered_primers[i];
        layout_index[i] = layouts.at(po.segment_id).size();
        const auto& lengths = ctx.segments.at(po.segment_id).pdr_region_lengths;
        const auto slot = 2 * layout_index[i];
        const auto left_length = lengths.empty() ? ctx.args.len_PDR : lengths.at(slot);
        const auto right_length = lengths.empty() ? ctx.args.len_PDR : lengths.at(slot + 1);
        layouts[po.segment_id].push_back(
            {po.pdr_left, std::int64_t(po.pdr_left) + std::int64_t(left_length), po.pdr_right,
             std::int64_t(po.pdr_right) + std::int64_t(right_length)});
    }
    for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
        const auto error = expanded_pdr_layout_error(layouts[sid], ctx.segments[sid].tmpl.size(),
                                                     ctx.args.len_fu, ctx.args.len_ru);
        if (!error.empty()) {
            throw std::runtime_error("Expansion source layout: " + error);
        }
    }
    const auto source_layouts = layouts;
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
    save_coverage_report(ctx.segments, original, prefix + ".before-expansion");
    for (std::size_t i = 0; i < original.size(); ++i) {
        expand_pdr_window(layouts[original[i].segment_id], layout_index[i], targets[i][0],
                          targets[i][1], ctx.args.pdr_expansion_bases,
                          ctx.segments[original[i].segment_id].tmpl.size(), ctx.args.len_fu,
                          ctx.args.len_ru);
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
    for (std::size_t i = 0; i < original.size(); ++i) {
        const bool left_bad = targets[i][0];
        const bool right_bad = targets[i][1];
        if (!left_bad && !right_bad) {
            continue;
        }
        const auto& old = ctx.filtered_primers[i];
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
        PipelineContext generation;
        RunLogBlock generation_block("Expand " + ctx.segments[sid].name + " / amplicon " +
                                     std::to_string(layout_index[i] + 1));
        generation.args = screening.args;
        generation.args.output_file += ".target" + std::to_string(i);
        generation.segments.resize(sid + 1);
        generation.load_segment(sid);
        generation.tmpl = ctx.segments[sid].tmpl;
        generation.labels = ctx.segments[sid].labels;
        generation.sequences = ctx.segments[sid].sequences;
        generation.pdr_regions = {index_t(l.first), index_t(r.first)};
        generation.pdr_region_lengths = {l.second - l.first, r.second - r.first};
        PrimerSelStage generator;
        generator.run(generation);
        PrimerOutput combined = old;
        const auto before = combined.pairs.size();
        std::vector<PrimerResult> compatible_additions;
        for (const auto& pair : generation.candidate_primers.at(0).pairs) {
            const auto length = pair.right.start + pair.right.length - pair.left.start;
            if (length < int(ctx.args.len_amp_min) || length > int(ctx.args.len_amp)) {
                continue;
            }
            auto replacement = original;
            replacement[i].left = pair.left;
            replacement[i].right = pair.right;
            if (expansion_layout_compatible(original, replacement, ctx.args.pdr_expansion_bases)) {
                compatible_additions.push_back(pair);
            }
        }
        append_expansion_pairs(combined, compatible_additions, ctx.args);
        report << i << '\t' << sid << '\t' << l.first << '\t' << l.second << '\t' << r.first << '\t'
               << r.second << '\t' << combined.pairs.size() - before << '\n';
        if (combined.pairs.size() == before) {
            generation_block.complete("no additional compatible pairs");
            continue;
        }
        generation_block.complete(std::to_string(combined.pairs.size() - before) +
                                  " new compatible pairs");
        screening.segments[sid].candidate_primers.push_back(combined);
        mapping[sid].push_back(i);
    }
    bool generated = false;
    for (const auto& map : mapping) {
        generated |= !map.empty();
    }
    if (!generated) {
        report << "# status\tno_new_compatible_pairs\n";
        return {"no_new_compatible_pairs", 0};
    }
    OffTargetStage filter;
    filter.run(screening);
    PipelineContext trial = ctx;
    trial.args.output_file = prefix + ".expanded";
    trial.args.dimer_start_prefix = seed_prefix; // Old candidate indices are kept stable below.
    trial.solution_primers.clear();
    std::size_t added = 0;
    for (std::size_t sid = 0; sid < mapping.size(); ++sid) {
        for (std::size_t j = 0; j < mapping[sid].size(); ++j) {
            auto& output = trial.filtered_primers[mapping[sid][j]];
            const auto before = output.pairs.size();
            append_expansion_pairs(output, screening.segments[sid].filtered_primers.at(j).pairs,
                                   ctx.args);
            added += output.pairs.size() - before;
        }
    }
    if (!added) {
        report << "# status\tno_new_pairs_after_screening\n";
        return {"no_new_pairs_after_screening", 0};
    }
    for (std::size_t i = 0; i < trial.filtered_primers.size(); ++i) {
        auto& output = trial.filtered_primers[i];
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
                                   product.second - product.first < int(ctx.args.len_amp_min) ||
                                   product.second - product.first > int(ctx.args.len_amp)) {
                                   return true;
                               }
                               auto replacement = original;
                               replacement[i].left = p.left;
                               replacement[i].right = p.right;
                               return !expansion_layout_compatible(original, replacement,
                                                                   ctx.args.pdr_expansion_bases);
                           }),
            output.pairs.end());
        report << "# constraint_filtered_pairs\t" << i << '\t' << before_count - output.pairs.size()
               << '\n';
        if (output.pairs.size() < previous_pair_counts[i]) {
            throw std::logic_error("Expansion shrank the previous candidate set");
        }
        for (std::size_t j = 0; j < previous_pair_counts[i]; ++j) {
            const auto& prior = ctx.filtered_primers[i].pairs[j];
            if (!same_oligo(output.pairs[j].left, prior.left) ||
                !same_oligo(output.pairs[j].right, prior.right)) {
                throw std::logic_error("Expansion changed the previous candidate prefix");
            }
        }
        report << "# preserved_existing_pairs\t" << i << '\t' << previous_pair_counts[i] << '\n';
        output.pairs_required = true;
    }
    if (grow_only) {
        // Keep only additions that survived the window and layout constraints above.
        std::size_t kept = 0;
        for (std::size_t i = 0; i < trial.filtered_primers.size(); ++i) {
            kept += trial.filtered_primers[i].pairs.size() - previous_pair_counts[i];
        }
        if (!kept) {
            report << "# status\tno_new_pairs_after_constraints\n";
            return {"no_new_pairs_after_constraints", 0};
        }
        for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
            const auto error = expanded_pdr_layout_error(
                layouts[sid], ctx.segments[sid].tmpl.size(), ctx.args.len_fu, ctx.args.len_ru);
            if (!error.empty()) {
                report << "# status\trejected_combined_layout\n# layout_reason\t" << error
                       << '\n';
                return {"rejected_combined_layout", 0};
            }
        }
        added = kept;
    }
    if (!grow_only) {
        DimerStage selector;
        selector.run(trial);
        annotate_solution_dimers(trial.segments, trial.solution_primers,
                                 ctx.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
                                 ctx.args.dimer_temp_min.value_or(ctx.args.temp),
                                 ctx.args.dimer_temp_max.value_or(ctx.args.temp),
                                 trial.args.output_file);
        save_solution(trial.segments, trial.solution_primers, trial.args.output_file + ".bed");
        save_coverage_report(trial.segments, trial.solution_primers, trial.args.output_file);
        bool improved = false, nonworse = true;
        for (int pool : {1, 2}) {
            const auto before = objective(original, ctx.args, pool, binding_step);
            const auto after = objective(trial.solution_primers, ctx.args, pool, binding_step);
            improved |= after > before;
            nonworse &= after >= before;
            if (method == "min-max") {
                report << std::setprecision(17) << "# pool_worst_dg_trial\t" << pool << '\t'
                       << after.front() << '\n';
            }
        }
        bool valid =
            expansion_layout_compatible(original, trial.solution_primers, ctx.args.pdr_expansion_bases);
        std::string layout_reason = valid ? ""
                                          : "internal coverage loss, terminal shift beyond expansion "
                                            "budget, same-pool overlap or target identity";
        for (const auto& p : trial.solution_primers) {
            const auto interval = span(p);
            const auto length = interval.second - interval.first;
            if (!(length >= int(ctx.args.len_amp_min) && length <= int(ctx.args.len_amp) &&
                  interval.first >= 0 &&
                  interval.second <= int(ctx.segments[p.segment_id].tmpl.size()))) {
                valid = false;
                layout_reason = "selected product length or target boundary";
            }
        }
        for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
            const auto error = expanded_pdr_layout_error(layouts[sid], ctx.segments[sid].tmpl.size(),
                                                         ctx.args.len_fu, ctx.args.len_ru);
            if (!error.empty()) {
                valid = false;
                layout_reason = error;
            }
        }
        for (std::size_t i = 0; i < trial.solution_primers.size(); ++i) {
            const auto& p = trial.solution_primers[i];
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
            return {status, added};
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
            if (!ctx.args.dimer_landscape_points && tail.find(".landscape.") != std::string::npos) {
                continue;
            }
            const auto target = fs::path(prefix + tail);
            if (fs::exists(target)) {
                fs::copy_file(target, prefix + ".before-expansion" + tail,
                              fs::copy_options::overwrite_existing);
            }
            fs::copy_file(source, target, fs::copy_options::overwrite_existing);
        }
    }
    ctx.filtered_primers = std::move(trial.filtered_primers);
    if (!grow_only && ctx.args.dimer_landscape_points &&
        fs::exists(prefix + ".expanded.landscape.svg")) {
        if (fs::exists(prefix + ".landscape.svg")) {
            fs::copy_file(prefix + ".landscape.svg", prefix + ".before-expansion.landscape.svg",
                          fs::copy_options::overwrite_existing);
        }
        fs::copy_file(prefix + ".expanded.landscape.svg", prefix + ".landscape.svg",
                      fs::copy_options::overwrite_existing);
    }
    if (!grow_only) {
        ctx.solution_primers = std::move(trial.solution_primers);
    }
    std::ofstream windows(prefix + ".pdr-windows.tsv");
    windows << "segment\ttarget\tleft_start\tleft_end\tright_start\tright_end\n";
    for (std::size_t sid = 0; sid < layouts.size(); ++sid) {
        ctx.segments[sid].pdr_regions.clear();
        ctx.segments[sid].pdr_region_lengths.clear();
        for (std::size_t i = 0; i < layouts[sid].size(); ++i) {
            const auto& w = layouts[sid][i];
            ctx.segments[sid].pdr_regions.insert(ctx.segments[sid].pdr_regions.end(),
                                                 {index_t(w.left_start), index_t(w.right_start)});
            ctx.segments[sid].pdr_region_lengths.insert(
                ctx.segments[sid].pdr_region_lengths.end(),
                {std::size_t(w.left_end - w.left_start), std::size_t(w.right_end - w.right_start)});
            windows << sid << '\t' << i << '\t' << w.left_start << '\t' << w.left_end << '\t'
                    << w.right_start << '\t' << w.right_end << '\n';
        }
    }
    windows.close();
    if (!windows) {
        throw std::runtime_error("Failed writing expanded PDR windows");
    }
    for (auto& s : ctx.segments) {
        s.filtered_primers.clear();
    }
    std::map<std::size_t, std::size_t> ordinal;
    for (std::size_t output_index = 0; output_index < ctx.filtered_primers.size(); ++output_index) {
        const auto& po = ctx.filtered_primers[output_index];
        const auto n = ordinal[po.segment_id]++;
        ctx.segments[po.segment_id].filtered_primers.push_back(po);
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
    for (std::size_t sid = 0; sid < ctx.segments.size(); ++sid) {
        for (std::size_t n = 0; n < ctx.segments[sid].filtered_primers.size(); ++n) {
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
            for (const auto& p : ctx.segments[sid].filtered_primers[n].pairs) {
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
    return {status, added};
}

namespace {
std::array<std::size_t, 2> affected_counts(const PipelineContext& ctx) {
    auto args = ctx.args;
    args.dimer_select = "min-affected-primers";
    // Terms are (-forbidden, -affected): report the affected-primer count.
    return {std::size_t(-objective(ctx.solution_primers, args, 1).at(1)),
            std::size_t(-objective(ctx.solution_primers, args, 2).at(1))};
}

void save_panel(PipelineContext& ctx, const std::string& prefix) {
    annotate_solution_dimers(ctx.segments, ctx.solution_primers,
                             ctx.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
                             ctx.args.dimer_temp_min.value_or(ctx.args.temp),
                             ctx.args.dimer_temp_max.value_or(ctx.args.temp), prefix);
    save_solution(ctx.segments, ctx.solution_primers, prefix + ".bed");
    save_coverage_report(ctx.segments, ctx.solution_primers, prefix);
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

// Candidate pool at relative binding floor tau: in each PDR keep the pairs whose joint
// bound fraction is >= tau x the best pair in that PDR (the --pair-min-relative-bound
// rule, applied to the merged pool so expansion can raise the best). The best pair
// always passes, so no PDR is emptied. Oligos left without a pair are dropped.
std::vector<PrimerOutput> filter_relative(const std::vector<PrimerOutput>& pool, double tau) {
    auto filtered = pool;
    for (auto& output : filtered) {
        double best = 0;
        for (const auto& pair : output.pairs) {
            best = std::max(best, pair.msa.joint_bound_fraction);
        }
        const double cutoff = tau * best;
        output.pairs.erase(std::remove_if(output.pairs.begin(), output.pairs.end(),
                                          [cutoff](const PrimerResult& pair) {
                                              return !(pair.msa.joint_bound_fraction > 0 &&
                                                       pair.msa.joint_bound_fraction >= cutoff);
                                          }),
                           output.pairs.end());
        auto used = [&](const Oligo& oligo, bool right) {
            return std::any_of(output.pairs.begin(), output.pairs.end(),
                               [&](const PrimerResult& pair) {
                                   return same_oligo(right ? pair.right : pair.left, oligo);
                               });
        };
        output.left_oligos.erase(std::remove_if(output.left_oligos.begin(),
                                                output.left_oligos.end(),
                                                [&](const Oligo& o) { return !used(o, false); }),
                                 output.left_oligos.end());
        output.right_oligos.erase(std::remove_if(output.right_oligos.begin(),
                                                 output.right_oligos.end(),
                                                 [&](const Oligo& o) { return !used(o, true); }),
                                  output.right_oligos.end());
        output.pairs_required = true;
    }
    return filtered;
}

// Forbidden 3' pairs and affected primers, summed over both pools.
std::array<std::size_t, 2> panel_terms(const std::vector<PrimerResult>& panel,
                                       const Args& base) {
    auto args = base;
    args.dimer_select = "min-affected-primers";
    std::array<std::size_t, 2> terms{0, 0};
    for (int pool : {1, 2}) {
        const auto t = objective(panel, args, pool);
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

// Select a panel from the pool filtered at tau. Clean: no forbidden pair, no affected
// primer, and the layout keeps the reference panel's interior coverage (terminal
// slack --pdr-expansion-bases), with no same-pool overlap.
BindingProbe probe_binding(const PipelineContext& ctx, double tau,
                           const std::vector<PrimerResult>& reference,
                           const std::string& out_prefix) {
    PipelineContext trial = ctx;
    trial.filtered_primers = filter_relative(ctx.filtered_primers, tau);
    trial.solution_primers.clear();
    trial.args.dimer_start_prefix.clear(); // Filtering changes candidate indices.
    trial.args.output_file = out_prefix;
    BindingProbe result;
    for (const auto& output : trial.filtered_primers) {
        result.pairs += output.pairs.size();
    }
    DimerStage selector;
    selector.run(trial);
    annotate_solution_dimers(trial.segments, trial.solution_primers,
                             ctx.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
                             ctx.args.dimer_temp_min.value_or(ctx.args.temp),
                             ctx.args.dimer_temp_max.value_or(ctx.args.temp), out_prefix);
    result.panel = std::move(trial.solution_primers);
    const auto terms = panel_terms(result.panel, ctx.args);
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
                                               ctx.args.pdr_expansion_bases);
    return result;
}

// Copy a selection's graph exports (<src>.pool*, <src>.landscape.svg) to <dst>.
void copy_graph_files(const std::string& src, const std::string& dst) {
    const auto directory =
        fs::path(src).parent_path().empty() ? fs::path(".") : fs::path(src).parent_path();
    const auto name = fs::path(src).filename().string();
    for (const auto& entry : fs::directory_iterator(directory)) {
        const auto file = entry.path().filename().string();
        if (!entry.is_regular_file() || file.find(name + ".") != 0) {
            continue;
        }
        const auto tail = file.substr(name.size());
        if (tail.find(".pool") == 0 || tail == ".landscape.svg") {
            fs::copy_file(entry.path(), dst + tail, fs::copy_options::overwrite_existing);
        }
    }
}
} // namespace

void PDRExpansionStage::run(PipelineContext& ctx) {
    const auto limit = ctx.args.pdr_expansion_rounds;
    if (limit < 1 || limit > 5) {
        throw std::runtime_error("--pdr-expansion-rounds must be in 1..5");
    }
    const auto prefix = ctx.args.output_file;
    const bool minmax = expansion_method(ctx.args) == "min-max";
    // Binding rounds need the selection's binding tie-break (min-affected-primers).
    const std::size_t binding_limit =
        expansion_method(ctx.args) == "min-affected-primers" ? ctx.args.pdr_expansion_binding_rounds
                                                              : 0;
    const std::size_t total_limit = limit + binding_limit;
    // The panel and layout before the stage, for <prefix>.expansion-changes.svg.
    const auto panel_before = ctx.solution_primers;
    const auto segments_before = ctx.segments;
    std::ofstream audit(prefix + ".expansion-rounds.tsv");
    if (!audit) {
        throw std::runtime_error("Cannot write expansion-round audit");
    }
    // Inner runs (Primer3 on widened windows, selections) go here, not to the console.
    const auto details = prefix + ".expansion-details.log";
    std::ofstream(details, std::ios::trunc).close();
    if (total_limit > 1) {
        QuietScope quiet(details);
        save_panel(ctx, prefix + ".before-expansion");
    }
    auto worst_energies = [&]() {
        auto args = ctx.args;
        args.dimer_select = "min-max";
        return std::array<double, 2>{objective(ctx.solution_primers, args, 1).front(),
                                     objective(ctx.solution_primers, args, 2).front()};
    };
    // Min / mean pair binding over both pools, for the binding-round log lines.
    auto binding_text = [&]() {
        double bmin = 1, bsum = 0;
        std::size_t n = 0;
        for (const auto& p : ctx.solution_primers) {
            if (p.msa.sequence_count) {
                bmin = std::min(bmin, p.msa.joint_bound_fraction);
                bsum += p.msa.joint_bound_fraction;
                ++n;
            }
        }
        std::ostringstream text;
        text << std::fixed << std::setprecision(3) << (n ? bmin : 0) << "/"
             << (n ? bsum / n : 0);
        return text.str();
    };
    audit << "round\tstatus\tpool1_before\tpool2_before\tpool1_after\tpool2_after\tadded_filtered_"
             "pairs\tprefix"
          << "\texpansion_objective\tpool1_worst_dg_before\tpool2_worst_dg_before\tpool1_worst_dg_"
             "after\tpool2_worst_dg_after\tstep\ttarget\n";
    std::string seed_prefix = prefix, last_accepted, last_attempt;
    std::string stop_reason = "round_limit";
    std::size_t completed = 0, accepted = 0, round = 0;
    double binding_tau = -1; // Final relative binding floor; < 0 when the search is off.
    // One expansion pass; returns its status. target: amplicon index (binding) or -1.
    auto pass = [&](const std::string& step, const std::vector<std::array<bool, 2>>* targets,
                    long target, const std::string& label) {
        ++round;
        const auto round_prefix =
            total_limit == 1 ? prefix : prefix + ".round" + std::to_string(round);
        RunLogBlock block("PDR expansion round " + std::to_string(round) + "/" +
                          std::to_string(total_limit) + " (" + label + ")");
        const auto before = affected_counts(ctx);
        const auto worst_before = worst_energies();
        const auto binding_before = binding_text();
        ctx.args.output_file = round_prefix;
        const auto result = [&] {
            QuietScope quiet(details);
            return expand_once(ctx, seed_prefix, targets, step == "binding");
        }();
        const auto after = affected_counts(ctx);
        const auto worst_after = worst_energies();
        ++completed;
        last_attempt = round_prefix;
        if (total_limit > 1) {
            QuietScope quiet(details);
            save_panel(ctx, round_prefix);
        }
        audit << round << '\t' << result.status << '\t' << before[0] << '\t' << before[1] << '\t'
              << after[0] << '\t' << after[1] << '\t' << result.added << '\t' << round_prefix
              << '\t' << expansion_method(ctx.args) << std::setprecision(17) << '\t'
              << worst_before[0] << '\t' << worst_before[1] << '\t' << worst_after[0] << '\t'
              << worst_after[1] << '\t' << step << '\t'
              << (target < 0 ? std::string(".") : std::to_string(target)) << '\n';
        audit.flush();
        if (minmax) {
            block.complete(result.status + "; worst dG (cal/mol), pool 1 " +
                           std::to_string(worst_before[0]) + " -> " +
                           std::to_string(worst_after[0]) + "; pool 2 " +
                           std::to_string(worst_before[1]) + " -> " +
                           std::to_string(worst_after[1]));
        } else {
            block.complete(result.status + "; affected primers " +
                           std::to_string(before[0] + before[1]) + " -> " +
                           std::to_string(after[0] + after[1]) +
                           (step == "binding"
                                ? "; pair binding min/mean " + binding_before + " -> " +
                                      binding_text()
                                : std::string()));
        }
        if (result.status == "accepted") {
            ++accepted;
            last_accepted = round_prefix;
            seed_prefix = round_prefix;
        }
        return result.status;
    };
    try {
        // Phase 1: widen PDRs of primers past the dimer cutoff. Accepted on the dimer
        // terms alone, so binding may be relaxed to reach an acceptable dimer panel.
        for (std::size_t r = 1; r <= limit; ++r) {
            if (!minmax) {
                const auto counts = affected_counts(ctx);
                if (counts[0] + counts[1] == 0 && r > 1) {
                    stop_reason = "no_affected_primers";
                    break;
                }
            }
            const auto status = pass("dimer", nullptr, -1, "dimer");
            const auto after = affected_counts(ctx);
            if (!minmax && after[0] + after[1] == 0) {
                stop_reason = "no_affected_primers";
                break;
            }
            if (status != "accepted") {
                stop_reason = status;
                break;
            }
        }
        // Phase 2 (binding), only once the dimer cutoff is met. Binary-search the largest
        // relative binding floor tau (pairs >= tau x the best pair in their PDR, from
        // --pair-min-relative-bound up to 1) whose filtered pool still gives a clean panel.
        // The pool is fixed within a search, so with an exact selection feasibility is
        // monotone in tau. Then widen the PDRs of primers affected at tau_best + resolution
        // and search again; stop when a search gains nothing (the last expansion is
        // undone), tau reaches 1, a widening adds nothing, or the rounds run out.
        if (binding_limit > 0) {
            const double tau0 = ctx.args.pair_bound_relative_min;
            const double resolution = ctx.args.pdr_expansion_binding_resolution;
            const auto phase1_attempt = last_attempt;
            const auto start_terms = panel_terms(ctx.solution_primers, ctx.args);
            std::ofstream search(prefix + ".binding-search.tsv");
            if (!search) {
                throw std::runtime_error("Cannot write binding-search audit");
            }
            search << "search\ttau\tclean\tforbidden\taffected\tbinding_min\tbinding_mean"
                      "\tcandidate_pairs\tprobe\n";
            const auto try_prefix = prefix + ".binding-try";
            const auto lo_prefix = prefix + ".binding-lo";
            const auto best_prefix = prefix + ".binding-best";
            std::string trace; // "0.750+ 0.875- ..." for the current search
            auto probe = [&](std::size_t t, double tau, const std::vector<PrimerResult>& ref,
                             const std::string& kind) {
                BindingProbe r;
                {
                    QuietScope quiet(details);
                    r = probe_binding(ctx, tau, ref, try_prefix);
                }
                search << t << '\t' << std::setprecision(6) << tau << '\t' << r.clean << '\t'
                       << r.forbidden << '\t' << r.affected << '\t' << r.binding_min << '\t'
                       << r.binding_mean << '\t' << r.pairs << '\t' << kind << '\n';
                search.flush();
                if (kind == "search") {
                    std::ostringstream item;
                    item << std::fixed << std::setprecision(3) << tau << (r.clean ? "+" : "-");
                    trace += (trace.empty() ? "" : " ") + item.str();
                }
                return r;
            };
            auto pool_pairs = [&]() {
                std::size_t n = 0;
                for (const auto& output : ctx.filtered_primers) {
                    n += output.pairs.size();
                }
                return n;
            };
            auto binding_of = [](const std::vector<PrimerResult>& panel) {
                double bmin = 1, bsum = 0;
                std::size_t n = 0;
                for (const auto& p : panel) {
                    if (p.msa.sequence_count) {
                        bmin = std::min(bmin, p.msa.joint_bound_fraction);
                        bsum += p.msa.joint_bound_fraction;
                        ++n;
                    }
                }
                std::ostringstream text;
                text << std::fixed << std::setprecision(3) << (n ? bmin : 0) << "/"
                     << (n ? bsum / n : 0);
                return text.str();
            };
            std::cout << "Binding search: tau0 " << tau0 << ", resolution " << resolution
                      << ", up to " << binding_limit << " widenings; probe details in "
                      << details << " and " << prefix << ".binding-search.tsv\n";
            double tau_best = tau0;
            if (start_terms[0] + start_terms[1] > 0) {
                stop_reason = "binding_skipped_dimer_cutoff_not_met";
            } else {
                auto best_panel = ctx.solution_primers;
                auto best_pool = ctx.filtered_primers;
                auto best_segments = ctx.segments;
                std::string best_round, pool_round;
                bool have_best_graph = false;
                stop_reason = "round_limit";
                for (std::size_t t = 0;; ++t) {
                    double lo = tau0, hi = 1.0;
                    bool found = false;
                    std::vector<PrimerResult> lo_panel;
                    trace.clear();
                    RunLogBlock search_block("Binding search " + std::to_string(t) + " (" +
                                             std::to_string(pool_pairs()) + " candidate pairs)");
                    while (hi - lo > resolution) {
                        const double tau = 0.5 * (lo + hi);
                        auto r = probe(t, tau, best_panel, "search");
                        if (r.clean) {
                            lo = tau;
                            lo_panel = std::move(r.panel);
                            found = true;
                            copy_graph_files(try_prefix, lo_prefix);
                        } else {
                            hi = tau;
                        }
                    }
                    {
                        std::ostringstream summary;
                        summary << "probes " << trace << " (+ clean, - not); ";
                        if (found && lo > tau_best) {
                            summary << std::fixed << std::setprecision(3) << "tau " << tau_best
                                    << " -> " << lo << ", pair binding min/mean "
                                    << binding_of(lo_panel);
                        } else {
                            summary << "no gain over tau " << std::fixed << std::setprecision(3)
                                    << tau_best << (t > 0 ? "; widening undone" : "");
                        }
                        search_block.complete(summary.str());
                    }
                    if (!found || lo <= tau_best) {
                        if (t > 0) {
                            // The last widening did not help: return to the best pool.
                            ctx.filtered_primers = best_pool;
                            ctx.segments = best_segments;
                            last_attempt = best_round.empty() ? phase1_attempt : best_round;
                        }
                        stop_reason = t == 0 ? "binding_no_gain" : "binding_expansion_no_gain";
                        break;
                    }
                    tau_best = lo;
                    best_panel = lo_panel;
                    best_pool = ctx.filtered_primers;
                    best_segments = ctx.segments;
                    if (!pool_round.empty()) {
                        best_round = pool_round;
                        last_accepted = pool_round;
                        ++accepted;
                    }
                    copy_graph_files(lo_prefix, best_prefix);
                    have_best_graph = true;
                    if (tau_best >= 1.0 - resolution) {
                        stop_reason = "binding_ceiling";
                        break;
                    }
                    if (t == binding_limit) {
                        stop_reason = "round_limit";
                        break;
                    }
                    // Widen the PDRs of the primers that block the next step up.
                    auto blocked =
                        probe(t, std::min(1.0, tau_best + resolution), best_panel, "blocking");
                    if (blocked.clean) {
                        // Only possible if the selection is not exact (monotonicity broken).
                        tau_best = std::min(1.0, tau_best + resolution);
                        best_panel = std::move(blocked.panel);
                        copy_graph_files(try_prefix, best_prefix);
                        stop_reason = "binding_nonmonotone_probe";
                        break;
                    }
                    ++round;
                    const auto round_prefix = prefix + ".round" + std::to_string(round);
                    std::ostringstream widen_title;
                    widen_title << "PDR expansion round " << round << " (binding: widen PDRs of "
                                << blocked.affected << " primers affected at tau " << std::fixed
                                << std::setprecision(3) << std::min(1.0, tau_best + resolution)
                                << ")";
                    RunLogBlock block(widen_title.str());
                    ctx.solution_primers = blocked.panel; // Targets: its affected primers.
                    ctx.args.output_file = round_prefix;
                    const auto worst = worst_energies();
                    const auto before = affected_counts(ctx);
                    const auto result = [&] {
                        QuietScope quiet(details);
                        return expand_once(ctx, seed_prefix, nullptr, false, true);
                    }();
                    ctx.args.output_file = prefix;
                    ctx.solution_primers = best_panel;
                    ++completed;
                    last_attempt = round_prefix;
                    audit << round << '\t' << result.status << '\t' << before[0] << '\t'
                          << before[1] << '\t' << '.' << '\t' << '.' << '\t' << result.added << '\t'
                          << round_prefix << '\t' << expansion_method(ctx.args)
                          << std::setprecision(17) << '\t' << worst[0] << '\t' << worst[1]
                          << "\t.\t.\tbinding\t.\n";
                    audit.flush();
                    block.complete(result.status + "; " + std::to_string(result.added) +
                                   " candidate pairs added");
                    if (result.status != "grown") {
                        last_attempt = best_round.empty() ? phase1_attempt : best_round;
                        stop_reason = "binding_" + result.status;
                        break;
                    }
                    pool_round = round_prefix;
                }
                ctx.solution_primers = best_panel;
                ctx.filtered_primers = best_pool;
                ctx.segments = best_segments;
                if (!have_best_graph) {
                    tau_best = tau0;
                }
            }
            search << "# tau0\t" << tau0 << "\n# resolution\t" << resolution << "\n# tau_best\t"
                   << tau_best << "\n# stop_reason\t" << stop_reason << '\n';
            search.close();
            std::cout << "Binding search: tau " << tau0 << " -> " << tau_best << " ("
                      << stop_reason << "); pair binding min/mean "
                      << binding_of(ctx.solution_primers) << "\n";
            binding_tau = tau_best;
        }
    } catch (...) {
        ctx.args.output_file = prefix;
        throw;
    }
    ctx.args.output_file = prefix;
    if (total_limit > 1) {
        promote_round(last_accepted.empty() ? last_attempt : last_accepted, prefix);
    }
    if (binding_tau > ctx.args.pair_bound_relative_min) {
        promote_round(prefix + ".binding-best", prefix); // Graph files of the final selection.
    }
    audit << "# requested_rounds\t" << limit << "\n# requested_binding_rounds\t" << binding_limit
          << "\n# completed_rounds\t" << completed << "\n# accepted_rounds\t" << accepted
          << "\n# stop_reason\t" << stop_reason << '\n';
    if (binding_tau >= 0) {
        audit << "# binding_tau\t" << binding_tau << '\n';
    }
    audit.close();
    if (!audit) {
        throw std::runtime_error("Failed writing expansion-round audit");
    }
    write_expansion_changes_svg(prefix, ctx.args, segments_before, ctx.segments, panel_before,
                                ctx.solution_primers);
    std::ofstream report(prefix + ".expansion.tsv", std::ios::app);
    report << "# requested_rounds\t" << limit << "\n# requested_binding_rounds\t" << binding_limit
           << "\n# completed_rounds\t" << completed << "\n# accepted_rounds\t" << accepted
           << "\n# stop_reason\t" << stop_reason << '\n';
    report.close();
    if (!report) {
        throw std::runtime_error("Failed updating expansion audit");
    }
    std::cout << "PDR expansion: " << completed << "/" << total_limit << " rounds (" << limit
              << " dimer, " << binding_limit << " binding), " << accepted
              << " accepted; stopped: " << stop_reason << '\n';
}
