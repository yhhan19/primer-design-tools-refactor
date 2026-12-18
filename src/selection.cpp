#include "selection.hpp"
#include "console_table.hpp"
#include "graph.hpp"
#include "run_log.hpp"
#include "thal.hpp"
#include "thermo.hpp"
#include <optional>

namespace {
// Best per-side and joint bound fractions among a target's scored candidate pairs.
void set_candidate_bests(PairMsaMetrics& msa, const PrimerOutput& po) {
    for (const auto& pair : po.pairs) {
        if (!pair.msa.sequence_count) {
            continue;
        }
        msa.best_left_bound_fraction =
            std::max(msa.best_left_bound_fraction, pair.msa.left_bound_fraction);
        msa.best_right_bound_fraction =
            std::max(msa.best_right_bound_fraction, pair.msa.right_bound_fraction);
        msa.best_joint_bound_fraction =
            std::max(msa.best_joint_bound_fraction, pair.msa.joint_bound_fraction);
    }
}

void save_combined_landscape(const std::string& path,
                             const std::array<std::vector<DimerLandscapePoint>, 2>& pools,
                             const std::array<std::size_t, 2>& counts, double lower, double upper) {
    if (pools[0].empty() && pools[1].empty()) {
        return;
    }
    std::ofstream svg(path);
    if (!svg) {
        throw std::runtime_error("Cannot write " + path);
    }
    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"1000\" height=\"540\" viewBox=\"0 0 "
           "1000 540\">"
        << "<rect width=\"100%\" height=\"100%\" fill=\"white\"/><g "
           "font-family=\"Arial,sans-serif\" font-size=\"13\" fill=\"#222\">"
        << "<text x=\"90\" y=\"28\" font-size=\"20\">Dimer landscape: affected primers in both "
           "pools</text>"
        << "<text x=\"90\" y=\"51\">Each point is its cutoff's own-search result; dashed lines "
           "connect sampled cutoffs.</text>";
    auto x = [&](double value) { return 90 + 850 * (value - lower) / (upper - lower); };
    auto y = [&](double percent) { return 425 - 3.3 * percent; };
    for (int i = 0; i <= 12; ++i) {
        const double value = lower + (upper - lower) * i / 12;
        std::ostringstream label;
        label << std::setprecision(8) << value;
        svg << "<line x1=\"" << x(value) << "\" x2=\"" << x(value)
            << "\" y1=\"95\" y2=\"425\" stroke=\"#e2e8f0\"/>"
            << "<text x=\"" << x(value)
            << "\" y=\"450\" text-anchor=\"end\" transform=\"rotate(-35 " << x(value) << " 450)\">"
            << label.str() << "</text>";
    }
    for (int percent = 0; percent <= 100; percent += 10) {
        svg << "<line x1=\"90\" x2=\"940\" y1=\"" << y(percent) << "\" y2=\"" << y(percent)
            << "\" stroke=\"#e2e8f0\"/>"
            << "<text x=\"78\" y=\"" << y(percent) + 4 << "\" text-anchor=\"end\">" << percent
            << "%</text>";
    }
    svg << "<path d=\"M90 95V425H940\" fill=\"none\" stroke=\"#334155\"/>"
        << "<text x=\"515\" y=\"510\" text-anchor=\"middle\">Dimer cutoff (cal/mol)</text>"
        << "<text transform=\"translate(22 260) rotate(-90)\" text-anchor=\"middle\">Affected "
           "primers (%)</text>";
    const std::array<std::string, 2> colors{"#2563eb", "#16a34a"};
    for (std::size_t pool = 0; pool < 2; ++pool) {
        if (pools[pool].empty() || !counts[pool]) {
            continue;
        }
        svg << "<line x1=\"" << 560 + pool * 185 << "\" x2=\"" << 595 + pool * 185
            << "\" y1=\"75\" y2=\"75\" stroke=\"" << colors[pool]
            << "\" stroke-width=\"2\" stroke-dasharray=\"7 5\"/><text x=\"" << 605 + pool * 185
            << "\" y=\"79\">Pool " << pool + 1 << " (" << counts[pool] << " primers)</text>";
        svg << "<path class=\"pool" << pool + 1 << "-curve\" d=\"";
        for (std::size_t i = 0; i < pools[pool].size(); ++i) {
            const auto& point = pools[pool][i];
            svg << (i ? " L" : "M") << x(point.cutoff) << " "
                << y(100.0 * point.raw_affected_primers / counts[pool]);
        }
        svg << "\" fill=\"none\" stroke=\"" << colors[pool]
            << "\" stroke-width=\"2\" stroke-dasharray=\"7 5\"/>";
        for (const auto& point : pools[pool]) {
            svg << "<circle class=\"pool" << pool + 1 << "-point\" cx=\"" << x(point.cutoff)
                << "\" cy=\"" << y(100.0 * point.raw_affected_primers / counts[pool])
                << "\" r=\"4\" fill=\"" << colors[pool] << "\"><title>Pool " << pool + 1
                << "; cutoff " << point.cutoff << "; affected primers "
                << point.raw_affected_primers << "/" << counts[pool] << "</title></circle>";
        }
    }
    svg << "</g></svg>\n";
    svg.close();
    if (!svg) {
        throw std::runtime_error("Failed writing " + path);
    }
    std::cout << "Combined two-pool landscape written to: " << path << '\n';
}
} // namespace

SelectionSeeds seeds_from_panel(const std::vector<PrimerOutput>& windows,
                                const std::vector<PrimerResult>& panel, const Args& args) {
    SelectionSeeds seeds;
    if (panel.size() != windows.size()) {
        return seeds;
    }
    std::array<std::vector<index_t>, 2> by_pool;
    std::unordered_map<std::size_t, int> seg_order; // Same pool split as select_panel.
    for (std::size_t i = 0; i < windows.size(); ++i) {
        const auto& w = windows[i];
        const int pool = seg_order[w.segment_id]++ % 2;
        const PrimerResult* chosen = nullptr;
        for (const auto& pair : w.pairs) {
            if (same_oligo(pair.left, panel[i].left) && same_oligo(pair.right, panel[i].right)) {
                chosen = &pair;
                break;
            }
        }
        if (!chosen) {
            for (const auto& pair : w.pairs) {
                if (!chosen || pair.msa.joint_bound_fraction > chosen->msa.joint_bound_fraction) {
                    chosen = &pair;
                }
            }
        }
        if (!chosen) {
            return {}; // A window without candidates: no warm start.
        }
        auto index_of = [](const std::vector<Oligo>& oligos, const Oligo& o) -> long {
            for (std::size_t k = 0; k < oligos.size(); ++k) {
                if (same_oligo(oligos[k], o)) {
                    return long(k);
                }
            }
            return -1;
        };
        const long left = index_of(w.left_oligos, chosen->left);
        const long right = index_of(w.right_oligos, chosen->right);
        if (left < 0 || right < 0) {
            return {};
        }
        by_pool[pool].push_back(index_t(left));
        by_pool[pool].push_back(index_t(right));
    }
    std::istringstream methods(args.dimer_methods);
    std::string method;
    while (std::getline(methods, method, ',')) {
        seeds.by_method[method] = by_pool;
    }
    return seeds;
}

SelectionOutcome select_panel(const std::vector<PrimerOutput>& windows, const Args& args,
                              const std::string& prefix, const SelectionSeeds* warm_start) {
    SelectionOutcome outcome;
    seed_random(args.seed);

    init_thermo(args);

    const auto cache_directory =
        args.dimer_cache == "auto"
            ? (fs::path(prefix).parent_path() / ".dpro-dimer-cache").string()
            : args.dimer_cache;
    Thal::configure_dimer_cache(cache_directory);
    std::cout << "Dimer interaction cache: " << cache_directory << '\n';

    using Clock = std::chrono::steady_clock;
    using Ms = std::chrono::milliseconds;

    // Split filtered_primers into two pools by alternating per segment
    // seg_order[segment_id] = running count so we can alternate
    std::unordered_map<std::size_t, int> seg_order;
    std::vector<PrimerOutput> pool1_primers, pool2_primers;
    // track original index so we can reconstruct later
    std::vector<std::size_t> pool1_idx, pool2_idx;

    for (std::size_t i = 0; i < windows.size(); i++) {
        const PrimerOutput& po = windows[i];
        int& cnt = seg_order[po.segment_id];
        if (cnt % 2 == 0) {
            pool1_primers.push_back(po);
            pool1_idx.push_back(i);
        } else {
            pool2_primers.push_back(po);
            pool2_idx.push_back(i);
        }
        cnt++;
    }

    std::array<std::vector<DimerLandscapePoint>, 2> pool_landscapes;
    // One row per pool for the selected objective (summary log table).
    std::vector<std::vector<std::string>> pool_rows;
    std::string search_settings;
    auto solve_pool = [&](const std::vector<PrimerOutput>& primers,
                          int pool_num) -> std::vector<index_t> {
        if (primers.empty()) {
            return {};
        }
        RunLogBlock pool_block("Pool " + std::to_string(pool_num));
        KPartiteGraph g(primers, args.dimer_temp_min.value_or(args.temp),
                        args.dimer_temp_max.value_or(args.temp),
                        prefix + ".pool" + std::to_string(pool_num) + ".kpartite");

        const std::size_t selected_edges = std::size_t(g.get_K()) * (g.get_K() - 1) / 2;
        const std::size_t allowed_bad = static_cast<std::size_t>(std::floor(
            static_cast<long double>(selected_edges) * args.dimer_bad_percent / 100.0L));
        auto cutoff = args.dimer_dg_cutoff;
        if (!cutoff && (args.dimer_methods == "min-below-cutoff" ||
                        args.dimer_methods == "min-affected-amplicons" ||
                        args.dimer_methods == "min-affected-primers")) {
            cutoff = Args::default_dimer_dg_cutoff;
        }
        if (!cutoff) {
            std::cout << "Pool " << pool_num << " rank objective: allowed_bad=" << allowed_bad
                      << " / " << selected_edges << " (" << args.dimer_bad_percent
                      << "%), maximizing rank " << allowed_bad + 1 << " dG\n";
        }
        const double init_temp = cutoff ? 1.0 : 1000.0;
        const std::size_t sa_iter = args.iter;
        const double cooling = std::exp(std::log(1e-6 / init_temp) / double(sa_iter));
        struct Comparison {
            std::string method;
            std::vector<index_t> solution;
            double sum, worst, bound;
            long ms;
            DimerCutoffMetrics metrics;
        };
        std::vector<Comparison> results;
        std::vector<double> landscape_cutoffs;
        for (std::size_t i = 0; i < args.dimer_landscape_points; ++i) {
            landscape_cutoffs.push_back(
                args.dimer_landscape_min +
                (args.dimer_landscape_max - args.dimer_landscape_min) * i /
                    (args.dimer_landscape_points - 1));
        }
        const auto pool_prefix = prefix + ".pool" + std::to_string(pool_num);
        std::istringstream methods(args.dimer_methods);
        std::string method;
        std::string selected_method = args.dimer_select;
        if (selected_method.empty()) {
            selected_method = args.dimer_methods.substr(0, args.dimer_methods.find(','));
        }
        while (!args.landscape_only && std::getline(methods, method, ',')) {
            std::optional<RunLogBlock> main_search;
            const bool several = args.dimer_methods.find(',') != std::string::npos;
            if (several || log_detail_full()) {
                main_search.emplace("Pool " + std::to_string(pool_num) + " / " + method);
            }
            std::vector<std::vector<index_t>> seeds;
            const std::vector<index_t>* warm = nullptr;
            if (warm_start) {
                const auto it = warm_start->by_method.find(method);
                if (it != warm_start->by_method.end() &&
                    it->second[pool_num - 1].size() == std::size_t(g.get_K())) {
                    warm = &it->second[pool_num - 1];
                }
            }
            if (warm) {
                seeds.push_back(*warm);
            } else if (!warm_start && !args.dimer_start_prefix.empty()) {
                const auto path = args.dimer_start_prefix + ".pool" + std::to_string(pool_num) +
                                  "." + method + ".primers.tsv";
                std::ifstream input(path);
                if (!input) {
                    throw std::runtime_error("Cannot read seed panel " + path);
                }
                std::string line;
                std::getline(input, line);
                if (!line.empty() && line.back() == '\r') {
                    line.pop_back();
                }
                if (line != "pool\ttarget_index\tside\tcandidate_index\tsequence\tstart\tlength") {
                    throw std::runtime_error(
                        "Seed panel requires current candidate export format: " + path);
                }
                std::vector<index_t> seed(g.get_K());
                for (std::size_t p = 0; p < seed.size(); ++p) {
                    if (!std::getline(input, line)) {
                        throw std::runtime_error("Incomplete seed panel " + path);
                    }
                    std::istringstream row(line);
                    std::size_t pool, target, candidate, start, length;
                    std::string side, seq, extra;
                    if (!(row >> pool >> target >> side >> candidate >> seq >> start >> length) ||
                        (row >> extra) || pool != pool_num || target != p / 2 ||
                        side != (p % 2 ? "right" : "left")) {
                        throw std::runtime_error("Invalid seed panel row: " + path);
                    }
                    const auto& oligos =
                        p % 2 ? primers[p / 2].right_oligos : primers[p / 2].left_oligos;
                    if (candidate >= oligos.size() || oligos[candidate].seq != seq ||
                        oligos[candidate].start != start || oligos[candidate].length != length) {
                        throw std::runtime_error("Seed panel candidates do not match: " + path);
                    }
                    seed[p] = candidate;
                }
                if (std::getline(input, line)) {
                    throw std::runtime_error("Extra seed panel rows: " + path);
                }
                seeds.push_back(seed);
            }
            weight_t objective;
            const auto begin = Clock::now();
            std::vector<index_t> solution;
            // Each objective starts from --seed, so objectives are independent.
            seed_random(args.seed);
            g.set_search_seeds(seeds);
            g.set_stop_when_clean(args.dimer_stop_when_clean);
            solution =
                method == "min-affected-primers"
                    ? g.solve_affected_primers_sa(args.dimer_restarts, sa_iter, init_temp,
                                                  cooling, *cutoff, objective)
                : method == "min-affected-amplicons"
                    ? g.solve_affected_amplicons_sa(args.dimer_restarts, sa_iter, init_temp,
                                                    cooling, *cutoff, objective)
                : cutoff ? g.solve_cutoff_sa(args.dimer_restarts, sa_iter, init_temp, cooling,
                                             *cutoff, objective)
                : method == "sum"
                    ? g.solve_sum_sa(args.dimer_restarts, sa_iter, init_temp, cooling,
                                     objective)
                    : g.solve_rank_bottleneck_sa(args.dimer_restarts, sa_iter, init_temp,
                                                 cooling, method == "min-max" ? 0 : allowed_bad,
                                                 objective);
            const auto ms = std::chrono::duration_cast<Ms>(Clock::now() - begin).count();
            outcome.seeds.by_method[method][pool_num - 1] = solution;
            if (cutoff && log_detail_full()) {
                std::cout << "Pool " << pool_num << ": " << g.count_below_cutoff(solution, *cutoff)
                          << " / " << selected_edges << " interactions below " << *cutoff
                          << " cal/mol\n";
            }
            if (method == selected_method) {
                const auto metrics =
                    g.dimer_cutoff_metrics(solution, cutoff.value_or(Args::default_dimer_dg_cutoff));
                const auto binding = g.panel_pair_binding(solution);
                const auto stats = g.last_search();
                auto fixed = [](double value, int digits) {
                    std::ostringstream text;
                    text << std::fixed << std::setprecision(digits) << value;
                    return text.str();
                };
                pool_rows.push_back(
                    {std::to_string(pool_num), std::to_string(g.get_K()),
                     std::to_string(selected_edges),
                     std::to_string(stats.best_restart) + "/" + std::to_string(stats.restarts),
                     std::to_string(g.count_below_cutoff(solution, kForbiddenDimerDg / 2)),
                     std::to_string(metrics.affected_primers) + "/" + std::to_string(g.get_K()),
                     std::to_string(metrics.affected_amplicons) + "/" +
                         std::to_string(g.get_K() / 2),
                     fixed(metrics.severity, 1), fixed(binding[0], 3), fixed(binding[1], 3),
                     fixed(dimer_load_band(g.dimer_load(solution)), 1), fixed(ms / 1000.0, 1)});
                std::ostringstream settings;
                settings << method << "; " << args.dimer_restarts << " restarts x " << sa_iter
                         << " proposals";
                if (cutoff) {
                    settings << "; cutoff " << fixed(*cutoff, 1) << " cal/mol";
                }
                search_settings = settings.str();
            }
            results.push_back(
                {method, solution, g.dimer_sum_score(solution),
                 g.rank_bottleneck_score(solution, 0),
                 g.rank_bottleneck_score(solution, allowed_bad), ms,
                 g.dimer_cutoff_metrics(solution, cutoff.value_or(Args::default_dimer_dg_cutoff))});
            // Persist each alternative, rather than discarding non-selected panels.
            const std::string path = prefix + ".pool" + std::to_string(pool_num) +
                                     "." + method + ".primers.tsv";
            std::ofstream file(path);
            if (!file) {
                throw std::runtime_error("Cannot write " + path);
            }
            file << "pool\ttarget_index\tside\tcandidate_index\tsequence\tstart\tlength\n";
            for (std::size_t i = 0; i < primers.size(); ++i) {
                const auto left = solution[2 * i], right = solution[2 * i + 1];
                file << pool_num << '\t' << i << "\tleft\t" << left << '\t'
                     << primers[i].left_oligos[left].seq << '\t'
                     << primers[i].left_oligos[left].start << '\t'
                     << primers[i].left_oligos[left].length << '\n';
                file << pool_num << '\t' << i << "\tright\t" << right << '\t'
                     << primers[i].right_oligos[right].seq << '\t'
                     << primers[i].right_oligos[right].start << '\t'
                     << primers[i].right_oligos[right].length << '\n';
            }
            file.close();
            if (!file) {
                throw std::runtime_error("Failed writing " + path);
            }
            if (main_search) main_search->complete(std::to_string(results.back().metrics.affected_primers) + "/" +
                                 std::to_string(g.get_K()) + " affected primers");
        }
        if (!landscape_cutoffs.empty()) {
            RunLogBlock landscape_block("Pool " + std::to_string(pool_num) + " landscape");
            std::cout << "\nPool " << pool_num << " landscape: " << args.dimer_landscape_points
                      << " cutoff searches; "
                      << (args.dimer_landscape_adaptive ? "adaptive sampling"
                                                            : "uniform sampling")
                      << "; minimize affected primers at each cutoff\n"
                      << "Adaptive priority uses best-known endpoint counts across panels found so "
                         "far.\n";
            std::vector<std::vector<index_t>> seeds;
            for (const auto& result : results) {
                seeds.push_back(result.solution);
            }
            g.set_search_seeds(seeds);
            g.optimize_landscape(args.dimer_landscape_points, args.dimer_landscape_min,
                                 args.dimer_landscape_max, args.dimer_landscape_adaptive,
                                 args.dimer_landscape_restarts,
                                 args.dimer_landscape_iterations,
                                 static_cast<unsigned>(args.seed),
                                 cutoff.value_or(Args::default_dimer_dg_cutoff));
            landscape_block.complete(std::to_string(g.landscape().size()) + " cutoffs searched");
        }
        if (!g.landscape().empty()) {
            pool_landscapes[pool_num - 1] = g.landscape();
            std::vector<std::vector<std::string>> landscape_rows{
                {"Cutoff(cal/mol)", "Affected primers", "Affected(%)", "Time(ms)"}};
            for (const auto& point : g.landscape()) {
                std::ostringstream cutoff_text, percent_text;
                cutoff_text << std::setprecision(10) << point.cutoff;
                percent_text << std::fixed << std::setprecision(1)
                             << 100.0 * point.raw_affected_primers / g.get_K();
                landscape_rows.push_back(
                    {cutoff_text.str(),
                     std::to_string(point.raw_affected_primers) + "/" + std::to_string(g.get_K()),
                     percent_text.str(), std::to_string(point.time_ms)});
            }
            std::cout << "\nPool " << pool_num
                      << " landscape results (cutoff order; each cutoff's own-search result)\n";
            print_aligned_rows(std::cout, landscape_rows);
            std::ofstream table(pool_prefix + ".landscape.tsv");
            std::ofstream witnesses, svg;
            if (!args.landscape_only) {
                witnesses.open(pool_prefix + ".landscape.primers.tsv");
                svg.open(pool_prefix + ".landscape.svg");
            }
            if (!table || (!args.landscape_only && (!witnesses || !svg))) {
                throw std::runtime_error("Cannot write landscape reports");
            }
            table << "cutoff_cal_per_mol\taffected_primers\tprimers\taffected_primer_percent"
                  << "\taffected_amplicons\tamplicons\tseverity_cal_per_mol\tbad_pairs"
                  << "\traw_affected_primers\tseed\trestarts\titerations\ttime_ms\n";
            if (witnesses.is_open()) {
                witnesses << "cutoff_cal_per_mol\tpartition\tcandidate_index\n";
            }
            if (svg.is_open()) {
                svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"800\" height=\"430\" "
                       "viewBox=\"0 0 800 430\">"
                    << "<rect width=\"800\" height=\"430\" fill=\"white\"/>"
                    << "<g font-family=\"sans-serif\" font-size=\"13\" fill=\"#222\">"
                    << "<text x=\"60\" y=\"25\">Pool " << pool_num
                    << ": independently optimized affected-primer cutoffs</text>"
                    << "<text x=\"60\" y=\"47\">Own-search affected-primer counts; one heuristic "
                       "search per cutoff; no optimality guarantee</text>"
                    << "<path d=\"M60 75V345H750\" fill=\"none\" stroke=\"#333\"/>"
                    << "<text x=\"270\" y=\"400\">Dimer cutoff (cal/mol)</text>"
                    << "<text x=\"60\" y=\"370\">" << args.dimer_landscape_min << "</text>"
                    << "<text x=\"700\" y=\"370\">" << args.dimer_landscape_max << "</text>"
                    << "<text x=\"15\" y=\"85\">100%</text><text x=\"25\" y=\"345\">0%</text>";
            }
            for (const auto& point : g.landscape()) {
                const auto& m = point.metrics;
                const double percent = 100.0 * m.affected_primers / g.get_K();
                const double own_percent = 100.0 * point.raw_affected_primers / g.get_K();
                table << std::setprecision(17) << point.cutoff << '\t' << m.affected_primers << '\t'
                      << g.get_K() << '\t' << percent << '\t' << m.affected_amplicons << '\t'
                      << primers.size() << '\t' << m.severity << '\t' << m.below_cutoff << '\t'
                      << point.raw_affected_primers << '\t' << point.seed << '\t'
                      << args.dimer_landscape_restarts << '\t'
                      << args.dimer_landscape_iterations << '\t' << point.time_ms << '\n';
                if (witnesses.is_open()) {
                    for (std::size_t p = 0; p < point.solution.size(); ++p) {
                        witnesses << std::setprecision(17) << point.cutoff << '\t' << p << '\t'
                                  << point.solution[p] << '\n';
                    }
                }
                const double x =
                    60 + 690 * (point.cutoff - args.dimer_landscape_min) /
                             (args.dimer_landscape_max - args.dimer_landscape_min);
                if (svg.is_open()) {
                    svg << "<circle cx=\"" << x << "\" cy=\"" << 345 - 2.7 * own_percent
                        << "\" r=\"5\" fill=\"#1676b8\"><title>Cutoff " << point.cutoff
                        << "; affected primers " << point.raw_affected_primers << "/" << g.get_K()
                        << "</title></circle>";
                }
            }
            if (svg.is_open()) {
                svg << "</g></svg>\n";
            }
            table.close();
            if (witnesses.is_open()) {
                witnesses.close();
            }
            if (svg.is_open()) {
                svg.close();
            }
            if (!table || (!args.landscape_only && (!witnesses || !svg))) {
                throw std::runtime_error("Failed writing landscape reports");
            }
        }
        if (args.landscape_only) {
            pool_block.complete(std::to_string(g.landscape().size()) + " cutoffs; " +
                                std::to_string(g.get_K()) + " primers");
            return {};
        }
        const std::string report_path =
            prefix + ".pool" + std::to_string(pool_num) + ".dimer-methods.tsv";
        std::ofstream report(report_path);
        if (!report) {
            throw std::runtime_error("Cannot write " + report_path);
        }
        auto print_table = [&](std::ostream& out) {
            out << "method\tsum_dg_cal_per_mol\tworst_dg_cal_per_mol"
                << "\ttop_k_bound_cal_per_mol\tallowed_bad\tedges\ttime_ms\tselected";
            if (cutoff) {
                out << "\tdg_cutoff_cal_per_mol\tbelow_cutoff";
            }
            out << "\taffected_amplicons\tamplicons\taffected_amplicon_percent"
                << "\tseverity_cal_per_mol\trisk_cutoff_cal_per_mol"
                << "\taffected_primers\tprimers\taffected_primer_percent\n";
            out << std::setprecision(std::numeric_limits<double>::max_digits10);
            for (const auto& r : results) {
                out << r.method << '\t' << r.sum << '\t' << r.worst << '\t' << r.bound << '\t'
                    << allowed_bad << '\t' << selected_edges << '\t' << r.ms << '\t'
                    << (r.method == selected_method);
                if (cutoff) {
                    out << '\t' << *cutoff << '\t' << g.count_below_cutoff(r.solution, *cutoff);
                }
                out << '\t' << r.metrics.affected_amplicons << '\t' << primers.size() << '\t'
                    << 100.0 * r.metrics.affected_amplicons / primers.size() << '\t'
                    << r.metrics.severity << '\t' << cutoff.value_or(Args::default_dimer_dg_cutoff)
                    << '\t' << r.metrics.affected_primers << '\t' << g.get_K() << '\t'
                    << 100.0 * r.metrics.affected_primers / g.get_K() << '\n';
            }
        };
        print_table(report);
        report.close();
        if (!report) {
            throw std::runtime_error("Failed writing " + report_path);
        }
        // Comparison table only when there is something to compare (or --log-detail full);
        // the same numbers are in <prefix>.pool<N>.dimer-methods.tsv.
        if (results.size() > 1 || log_detail_full()) {
            std::cout << "\nPool " << pool_num << " method comparison (higher dG is better)\n";
            std::cout << "dG: cal/mol; time: ms\n";
            auto format_score = [](double value) {
                std::ostringstream text;
                text << std::fixed << std::setprecision(2) << value;
                return text.str();
            };
            std::vector<std::vector<std::string>> rows = {
                {"Method", "Sum dG", "Worst dG", "Top-k bound", "Allowed bad", "Edges",
                 "Affected primers", "Affected amps", "Severity", "Time(ms)", "Selected"}};
            for (const auto& r : results) {
                rows.push_back(
                    {r.method, format_score(r.sum), format_score(r.worst), format_score(r.bound),
                     std::to_string(allowed_bad), std::to_string(selected_edges),
                     std::to_string(r.metrics.affected_primers) + "/" + std::to_string(g.get_K()),
                     std::to_string(r.metrics.affected_amplicons) + "/" +
                         std::to_string(primers.size()),
                     format_score(r.metrics.severity), std::to_string(r.ms),
                     r.method == selected_method ? "yes" : ""});
            }
            std::vector<std::size_t> widths(rows.front().size(), 0);
            for (const auto& row : rows) {
                for (std::size_t col = 0; col < row.size(); ++col) {
                    widths[col] = std::max(widths[col], row[col].size());
                }
            }
            auto print_console_row = [&](const std::vector<std::string>& row) {
                std::ostringstream line;
                for (std::size_t col = 0; col < row.size(); ++col) {
                    if (col) {
                        line << "  ";
                    }
                    line << (col == 0 || col == row.size() - 1 ? std::left : std::right)
                         << std::setw(static_cast<int>(widths[col])) << row[col];
                }
                std::cout << line.str() << '\n';
            };
            print_console_row(rows.front());
            std::vector<std::string> divider;
            for (auto width : widths) {
                divider.push_back(std::string(width, '-'));
            }
            print_console_row(divider);
            for (std::size_t row = 1; row < rows.size(); ++row) {
                print_console_row(rows[row]);
            }
        }
        for (const auto& r : results) {
            if (r.method == selected_method) {
                if (results.size() > 1) {
                    std::cout << " Selected: " << r.method << '\n';
                }
                pool_block.complete(std::to_string(r.metrics.affected_primers) + "/" +
                                    std::to_string(g.get_K()) + " affected primers");
                return r.solution;
            }
        }
        throw std::runtime_error("No selected dimer method result");
    };

    auto sol1 = solve_pool(pool1_primers, 1);
    auto sol2 = solve_pool(pool2_primers, 2);
    if (!pool_rows.empty() && !log_detail_full()) {
        std::vector<std::vector<std::string>> rows{
            {"Pool", "Slots", "Interactions", "Best at", "Forbidden", "Affected", "Amplicons", "Severity",
             "Bind min", "Bind mean", "Load band", "Time (s)"}};
        rows.insert(rows.end(), pool_rows.begin(), pool_rows.end());
        std::cout << "\nSA Search results (" << search_settings << ")\n" << std::right;
        print_aligned_rows(std::cout, rows);
        std::cout << "  Interactions: same-pool primer pairs scored; Best at: restart of the best "
                     "panel / restarts run; Severity: cal/mol past the cutoff\n";
    }
    save_combined_landscape(prefix + ".landscape.svg", pool_landscapes,
                            {2 * pool1_primers.size(), 2 * pool2_primers.size()},
                            args.dimer_landscape_min, args.dimer_landscape_max);
    if (args.landscape_only) {
        return outcome;
    }

    // Reconstruct PrimerResult for pool 1
    for (std::size_t amp = 0; amp < pool1_primers.size(); amp++) {
        index_t left_n = sol1[amp * 2];
        index_t right_n = sol1[amp * 2 + 1];

        const PrimerOutput& po = pool1_primers[amp];
        PrimerResult result;
        result.left = po.left_oligos[left_n];
        result.right = po.right_oligos[right_n];
        const auto selected_pair =
            std::find_if(po.pairs.begin(), po.pairs.end(), [&](const PrimerResult& pair) {
                return same_oligo(pair.left, result.left) && same_oligo(pair.right, result.right);
            });
        if (po.pairs_required && selected_pair == po.pairs.end()) {
            throw std::runtime_error("Dimer result does not belong to retained pair candidates");
        }
        if (selected_pair != po.pairs.end()) {
            result.msa = selected_pair->msa;
            set_candidate_bests(result.msa, po);
        }
        result.product_size = result.right.start - result.left.start + result.right.length;
        result.pdr_left = po.pdr_left;
        result.pdr_right = po.pdr_right;
        result.segment_id = po.segment_id;
        result.pool = 1;

        outcome.panel.push_back(result);
    }

    // Reconstruct PrimerResult for pool 2
    for (std::size_t amp = 0; amp < pool2_primers.size(); amp++) {
        index_t left_n = sol2[amp * 2];
        index_t right_n = sol2[amp * 2 + 1];

        const PrimerOutput& po = pool2_primers[amp];
        PrimerResult result;
        result.left = po.left_oligos[left_n];
        result.right = po.right_oligos[right_n];
        const auto selected_pair =
            std::find_if(po.pairs.begin(), po.pairs.end(), [&](const PrimerResult& pair) {
                return same_oligo(pair.left, result.left) && same_oligo(pair.right, result.right);
            });
        if (po.pairs_required && selected_pair == po.pairs.end()) {
            throw std::runtime_error("Dimer result does not belong to retained pair candidates");
        }
        if (selected_pair != po.pairs.end()) {
            result.msa = selected_pair->msa;
            set_candidate_bests(result.msa, po);
        }
        result.product_size = result.right.start - result.left.start + result.right.length;
        result.pdr_left = po.pdr_left;
        result.pdr_right = po.pdr_right;
        result.segment_id = po.segment_id;
        result.pool = 2;

        outcome.panel.push_back(result);
    }

    // Sort solution_primers back to original amplicon order
    std::vector<std::size_t> all_idx;
    all_idx.insert(all_idx.end(), pool1_idx.begin(), pool1_idx.end());
    all_idx.insert(all_idx.end(), pool2_idx.begin(), pool2_idx.end());

    std::vector<PrimerResult> sorted(outcome.panel.size());
    for (std::size_t i = 0; i < all_idx.size(); i++) {
        sorted[all_idx[i]] = outcome.panel[i];
    }
    outcome.panel = std::move(sorted);
    return outcome;
}
