#include "score.hpp"
#include "dimer_topology_report.hpp"
#include "thal.hpp"

std::string selected_objective(const Args& args) {
    return args.dimer_select.empty() ? args.dimer_methods.substr(0, args.dimer_methods.find(','))
                                     : args.dimer_select;
}

// with_binding (min-affected-primers only): append the selection's tie-breaks, the
// dimer-load band and min/mean pair binding, so binding rounds use the full tuple.
std::vector<double> score_pool(const std::vector<PrimerResult>& panel, const Args& args, int pool,
                               bool with_binding) {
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
    const auto method = selected_objective(args);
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

PanelState panel_state(const std::vector<PrimerResult>& panel, const Args& base) {
    PanelState state;
    auto args = base;
    args.dimer_select = "min-affected-primers";
    args.dimer_methods = "min-affected-primers";
    for (int pool : {1, 2}) {
        const auto terms = score_pool(panel, args, pool);
        if (terms.size() >= 2) {
            state.forbidden += std::size_t(-terms[0]);
            state.affected += std::size_t(-terms[1]);
        }
    }
    double sum = 0, low = 1;
    std::size_t n = 0;
    for (const auto& p : panel) {
        if (p.msa.sequence_count) {
            low = std::min(low, p.msa.joint_bound_fraction);
            sum += p.msa.joint_bound_fraction;
            ++n;
        }
    }
    state.binding_min = n ? low : 0;
    state.binding_mean = n ? sum / n : 0;
    return state;
}
