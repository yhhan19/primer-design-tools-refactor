#include "design.hpp"
#include "console_table.hpp"

std::vector<PrimerOutput> filter_floors(const std::vector<PrimerOutput>& pool,
                                        const std::vector<double>& floors) {
    auto filtered = pool;
    for (std::size_t i = 0; i < filtered.size(); ++i) {
        auto& output = filtered[i];
        const double cutoff = floors[i];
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

std::vector<PrimerOutput> candidates(const Design& d) {
    const bool any_floor =
        std::any_of(d.floors.begin(), d.floors.end(), [](double f) { return f > 0; });
    if (!any_floor) {
        return d.windows;
    }
    if (d.floors.size() != d.windows.size()) {
        throw std::logic_error("Binding floors do not match the windows");
    }
    return filter_floors(d.windows, d.floors);
}

std::string conflicts_text(std::size_t forbidden, std::size_t affected) {
    return std::to_string(forbidden) + "/" + std::to_string(affected);
}

std::string binding_text(double binding_min, double binding_mean) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(3) << binding_min << "/" << binding_mean;
    return text.str();
}

std::string f_text(const LoopStep& s);

void log_loop_step(Design& d, LoopStep step) {
    if (step.change.empty()) {
        step.change = "W: " + (step.w_change.empty() ? std::string("-") : step.w_change) +
                      "; f: " + f_text(step) + "; next: " +
                      (step.next.empty() ? std::string("-") : step.next);
    }
    std::ostringstream line;
    line << "Iteration " << d.loop.size() << " [" << step.move << "] " << step.change;
    if (!step.result.empty()) {
        line << " -> " << step.result;
    }
    std::vector<std::string> details;
    if (!step.candidates.empty()) details.push_back("candidates " + step.candidates);
    if (!step.conflicts.empty()) details.push_back("forbidden/affected " + step.conflicts);
    if (!step.binding.empty()) details.push_back("binding min/mean " + step.binding);
    for (std::size_t i = 0; i < details.size(); ++i) {
        line << (i ? "; " : " (") << details[i] << (i + 1 == details.size() ? ")" : "");
    }
    std::cout << line.str() << '\n';
    d.loop.push_back(std::move(step));
}

namespace {

std::string fixed3(double v) {
    std::ostringstream text;
    text << std::fixed << std::setprecision(3) << v;
    return text.str();
}

std::string dash(const std::string& s) { return s.empty() ? "-" : s; }

} // namespace

std::string f_text(const LoopStep& s) {
    if (!s.f_change.empty()) {
        return s.f_change;
    }
    std::vector<std::string> parts;
    if (s.at_best) {
        parts.push_back("freeze " + std::to_string(s.at_best) + " at best");
    }
    if (s.level_from >= 0) {
        std::ostringstream level;
        level << "L " << fixed3(s.level_from);
        if (s.level_to > s.level_from + 1e-12) {
            level << " -> " << fixed3(s.level_to);
        } else {
            level << " no gain";
        }
        level << " (" << s.active << " active, " << s.probes << " probes)";
        parts.push_back(level.str());
    }
    std::string text;
    for (std::size_t i = 0; i < parts.size(); ++i) {
        text += (i ? "; " : "") + parts[i];
    }
    return dash(text);
}

void print_loop_table(const Design& d) {
    if (d.loop.empty()) {
        return;
    }
    std::vector<std::vector<std::string>> rows{{"Iter", "1 Windows W", "2 C(W, f)",
                                                "3 Forb/Aff", "Bind min/mean", "4 Floors f",
                                                "5 Result", "6 Next"}};
    for (std::size_t i = 0; i < d.loop.size(); ++i) {
        const auto& s = d.loop[i];
        rows.push_back({std::to_string(i), dash(s.w_change), dash(s.candidates),
                        dash(s.conflicts), dash(s.binding), f_text(s), dash(s.result),
                        dash(s.next)});
    }
    std::cout << "\nOptimization loop on the state (W, f) (W = PDR windows, f = per-PDR binding "
                 "floors); each iteration: 1 widen the blockers, 2 refresh C(W, f), 3 select, "
                 "4 raise f, 5 accept or undo, 6 find the next blockers\n";
    print_table(std::cout, rows, {false, true, false, false, false, true, true, true});
}
