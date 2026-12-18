#include "layout.hpp"
#include "risk_optimizer.hpp"
#include "thermo.hpp"

void initial_layout(SegmentContext& seg, std::size_t segment_id, const Args& args) {
    seed_random(args.seed);

    const bool midpoint_search = args.pdr_search == "midpoint";
    std::cout << "PDR search mode: "
              << (midpoint_search ? "midpoint-constrained variable amplicon length"
                                  : "fixed amplicon length")
              << "\n";

    RiskOptimizer ro(seg.labels, seg.sequences, args.len_PDR,
                     midpoint_search ? args.len_amp_min : args.len_amp, args.len_amp,
                     args.len_fu, args.len_ru, args);

    auto PDR = ro.search(0, args.u_max, args.u_min);

    if (PDR.empty()) {
        throw std::runtime_error("PDR optimization returned no feasible primer-design regions");
    }

    ro.validate_PDR(PDR);
    ro.write_objective_report(args.output_file + ".segment" +
                                  std::to_string(segment_id) + ".pdr-objective.tsv",
                              PDR);

    risk_t score = ro.score(PDR, ALPHA);
    std::cout << "loss: " << score << std::endl;

    std::ofstream fout(args.output_file + ".pdr");
    fout << display_PDR(PDR) << std::endl;
    fout.close();

    seg.pdr_regions = PDR;
}

std::vector<PrimerResult> greedy_baseline_panel(const std::vector<SegmentContext>& segments,
                                                const Args& args) {
    std::vector<PrimerResult> panel;
    init_thermo(args);

    // Primer3 as in naive_panel.py: generic task, top pair only, product size
    // amplicon_min_length..amplicon_max_length, the design stages' oligo settings.
    p3_global_settings* pa = p3_create_global_settings();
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
    pa->primer_task = generic;
    pa->pick_left_primer = 1;
    pa->pick_right_primer = 1;
    pa->pick_internal_oligo = 0;
    pa->num_return = 1;
    pa->pr_min[0] = static_cast<int>(args.len_amp_min);
    pa->pr_max[0] = static_cast<int>(args.len_amp);
    pa->num_intervals = 1;

    const auto prefix = args.output_file;
    std::ofstream failed(prefix + ".failed.tsv");
    if (!failed) {
        p3_destroy_global_settings(pa);
        throw std::runtime_error("Cannot write " + prefix + ".failed.tsv");
    }
    failed << "segment\tstart\tend\treason\n";
        std::size_t calls = 0, gaps = 0;
    auto end_of = [](const Oligo& o) { return long(o.start) + long(o.length); };

    for (std::size_t sid = 0; sid < segments.size(); ++sid) {
        const std::string& tmpl = segments[sid].tmpl;
        const long n = long(tmpl.size());
        const long W = long(args.len_PDR), amin = long(args.len_amp_min),
                   amax = long(args.len_amp), pmin = long(args.p3_min_size);

        // Primer3's top pair with the left primer in [ls, ls+lw) and the right in [rs, rs+rw).
        auto pick = [&](long ls, long lw, long rs, long rw,
                        std::string& explain) -> std::optional<PrimerResult> {
            seq_args* sa = create_seq_arg();
            sa->sequence = strdup(tmpl.c_str());
            sa->sequence_name = strdup("baseline");
            sa->ok_regions.any_left = 0;
            sa->ok_regions.any_right = 0;
            sa->ok_regions.any_pair = 0;
            sa->ok_regions.count = 1;
            sa->ok_regions.left_pairs[0][0] = int(ls);
            sa->ok_regions.left_pairs[0][1] = int(lw);
            sa->ok_regions.right_pairs[0][0] = int(rs);
            sa->ok_regions.right_pairs[0][1] = int(rw);
            ++calls;
            std::optional<PrimerResult> result;
            p3retval* retval = choose_primers(pa, sa);
            if (!retval) {
                explain = "choose_primers failed";
            } else if (retval->per_sequence_err.data) {
                explain = retval->per_sequence_err.data;
            } else if (retval->best_pairs.num_pairs > 0) {
                result = extract_all(retval, sa).pairs.front();
            } else {
                const char* e = p3_get_pair_array_explain_string(&retval->best_pairs);
                explain = e ? e : "no pair";
            }
            if (retval) {
                destroy_p3retval(retval);
            }
            destroy_seq_args(sa);
            return result;
        };
        auto attempt = [&](long ls, long lw, long right_from,
                           std::string& explain) -> std::optional<PrimerResult> {
            ls = std::max(0L, ls);
            lw = std::min(lw, n - ls);
            if (lw < pmin || ls + amin > n || right_from >= n) {
                explain = "no room";
                return std::nullopt;
            }
            const long r_end = std::min(n, ls + lw + amax);
            return pick(ls, lw, right_from, r_end - right_from, explain);
        };
        // Slide a W-nt left window forward from `from` until Primer3 returns a pair.
        auto forward = [&](long from, std::string& explain) -> std::optional<PrimerResult> {
            for (long ls = from; ls + amin <= n; ls += W) {
                if (auto pair = attempt(ls, W, ls, explain)) {
                    return pair;
                }
            }
            return std::nullopt;
        };
        auto gap = [&](long start, long end, const std::string& reason) {
            ++gaps;
            failed << segments[sid].name << '\t' << start << '\t' << end << '\t' << reason
                   << '\n';
        };

        std::optional<PrimerResult> prev, prev2;
        std::size_t k = 0;
        std::vector<PrimerResult> walk;
        while (true) {
            std::string explain;
            std::optional<PrimerResult> pair;
            if (!prev) {
                pair = forward(0, explain);
                if (!pair) {
                    gap(0, n, explain);
                    break;
                }
            } else {
                // Next left primer ends before the previous right primer starts (no insert
                // gap), after the previous left primer and after the same-pool amplicon
                // two back; its right primer starts after the previous one.
                const long r = long(prev->right.start);
                const long left_end = std::max(end_of(prev->left), prev2 ? end_of(prev2->right) : 0L);
                const long ls = std::max(r - W, left_end);
                pair = attempt(ls, r - ls, r + 1, explain);
                if (!pair && r - left_end < pmin) {
                    explain = "no room between same-pool neighbours";
                } else if (!pair && ls > left_end) {
                    pair = attempt(left_end, r - left_end, r + 1, explain);
                }
                if (!pair) {
                    pair = forward(r, explain);
                    gap(r, pair ? end_of(pair->left) : n, explain);
                    if (!pair) {
                        break;
                    }
                }
            }
            ++k;
            pair->pool = 1 + (k - 1) % 2;
            pair->segment_id = sid;
            pair->product_size = std::size_t(end_of(pair->right) - long(pair->left.start));
            pair->pdr_left = pair->left.start;
            pair->pdr_right = pair->right.start;
            walk.push_back(*pair);
            prev2 = prev;
            prev = pair;
            if (end_of(pair->right) >= n - W) {
                break;
            }
        }

        // Pair-MSA binding for the reports only (never used to pick primers).
        PrimerOutput scored;
        scored.pairs = walk;
        scored.segment_id = sid;
        if (!scored.pairs.empty()) {
            score_candidate_pairs_msa(scored, segments[sid].sequences, args);
        }
        for (auto& pair : scored.pairs) {
            panel.push_back(pair);
        }
        std::cout << "Baseline (greedy) " << segments[sid].name << ": " << scored.pairs.size()
                  << " amplicons\n";
    }
    p3_destroy_global_settings(pa);
    failed.close();
    std::cout << "Baseline (greedy): " << panel.size() << " amplicons, " << gaps
              << " uncovered spans, " << calls << " Primer3 calls; uncovered spans: " << prefix
              << ".failed.tsv\n";
    if (panel.empty()) {
        throw std::runtime_error("Baseline produced no amplicons");
    }
    return panel;
}
