#include "panel_summary.hpp"
#include "dimer_topology_report.hpp"
#include "thal.hpp"

#include <algorithm>
#include <array>
#include <fstream>
#include <iomanip>
#include <map>
#include <sstream>

namespace {

std::string esc(const std::string& s) {
    std::string out;
    for (char c : s) {
        switch (c) {
        case '&': out += "&amp;"; break;
        case '<': out += "&lt;"; break;
        case '>': out += "&gt;"; break;
        case '"': out += "&quot;"; break;
        default: out += c;
        }
    }
    return out;
}

std::string pct(double fraction, int digits = 1) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(digits) << 100 * fraction << "%";
    return out.str();
}

std::string sci(double value) {
    std::ostringstream out;
    out << std::scientific << std::setprecision(1) << value;
    return out.str();
}

std::string num(double value, int digits = 0) {
    std::ostringstream out;
    out << std::fixed << std::setprecision(digits) << value;
    return out.str();
}

struct SegmentCoverage {
    std::string segment;
    std::size_t length = 0, covered = 0, gaps = 0;
    double percent = 0;
};

// SUMMARY rows of <prefix>.coverage.tsv, so the numbers match the coverage figure.
std::vector<SegmentCoverage> read_coverage(const std::string& path) {
    std::vector<SegmentCoverage> rows;
    std::ifstream in(path);
    std::string line;
    while (std::getline(in, line)) {
        std::vector<std::string> f;
        std::stringstream fields(line);
        for (std::string x; std::getline(fields, x, '\t');) f.push_back(x);
        if (f.size() < 11 || f[0] != "SUMMARY") continue;
        try {
            rows.push_back({f[1], std::stoul(f[5]), std::stoul(f[8]), std::stoul(f[10]),
                            std::stod(f[9]) / 100});
        } catch (const std::exception&) {
        }
    }
    return rows;
}

// Mismatch classes per MSA row; mutually exclusive, in drawing order.
enum Class { kExact, kOne, kTwo, kMore, kTerminal, kUnknown, kClasses };
const char* kClassName[kClasses] = {"0 mismatches", "1 mismatch", "2 mismatches",
                                    "3+ mismatches", "3'-window mismatch", "unknown (gap/N)"};
const char* kClassColour[kClasses] = {"#15803d", "#86efac", "#fde047",
                                      "#fb923c", "#dc2626", "#d1d5db"};

std::array<double, kClasses> mismatch_profile(const Oligo& oligo, bool right,
                                              const std::vector<std::string>& sequences,
                                              std::size_t window) {
    std::array<double, kClasses> share{};
    for (const auto& sequence : sequences) {
        const auto m = assess_primer_variant(oligo, sequence, right, window);
        const Class c = !m.known                ? kUnknown
                        : m.terminal_mismatches ? kTerminal
                        : m.mismatches == 0     ? kExact
                        : m.mismatches == 1     ? kOne
                        : m.mismatches == 2     ? kTwo
                                                : kMore;
        share[c] += 1;
    }
    for (auto& v : share) v /= std::max<std::size_t>(1, sequences.size());
    return share;
}

} // namespace

void write_panel_summary_svg(const std::string& output_prefix, const Args& args,
                             const std::vector<SegmentContext>& segments,
                             const std::vector<PrimerResult>& solution) {
    // Amplicons in genome order, numbered per segment as in the coverage figure.
    std::vector<const PrimerResult*> amplicons;
    for (const auto& pair : solution) amplicons.push_back(&pair);
    std::sort(amplicons.begin(), amplicons.end(), [](const auto* a, const auto* b) {
        return std::tie(a->segment_id, a->left.start) < std::tie(b->segment_id, b->left.start);
    });
    const bool multi_segment = segments.size() > 1;
    std::vector<std::string> labels;
    std::map<std::size_t, std::size_t> per_segment;
    for (const auto* a : amplicons) {
        const auto k = ++per_segment[a->segment_id];
        labels.push_back((multi_segment ? segments.at(a->segment_id).name + ":" : std::string()) +
                         std::to_string(k));
    }

    // ---- Results that need computing ----
    const auto coverage = read_coverage(output_prefix + ".coverage.tsv");
    std::map<std::size_t, std::size_t> pool_primers;
    std::map<std::size_t, double> pool_worst;
    std::size_t affected = 0, forbidden = 0;
    std::optional<double> cutoff_fraction;
    struct Physical { std::string seq; std::size_t pool; };
    std::vector<Physical> physical;
    for (const auto* a : amplicons) {
        pool_primers[a->pool] += 2;
        for (const auto* o : {&a->left, &a->right}) {
            const auto& r = o->dimer_risk;
            affected += !r.partners.empty();
            if (r.worst_fraction) {
                pool_worst[a->pool] = std::max(pool_worst[a->pool], *r.worst_fraction);
            }
            if (r.cutoff_fraction) cutoff_fraction = r.cutoff_fraction;
        }
        physical.push_back({a->left.seq, a->pool});
        physical.push_back({revcomp(a->right.seq), a->pool});
    }
    const auto& rules = Thal::dimer_topology();
    if (rules.forbid_perfect_3prime || rules.forbid_mismatch_window) {
        for (std::size_t i = 0; i < physical.size(); ++i) {
            for (std::size_t j = i; j < physical.size(); ++j) {
                forbidden += physical[i].pool == physical[j].pool &&
                             !Thal::dimer_forbidden_reason(physical[i].seq, physical[j].seq).empty();
            }
        }
    }
    double mean_cov = 0, mean_left = 0, mean_right = 0;
    std::size_t weakest = 0;
    for (std::size_t i = 0; i < amplicons.size(); ++i) {
        mean_cov += amplicons[i]->msa.joint_coverage;
        mean_left += amplicons[i]->msa.left_bound_fraction;
        mean_right += amplicons[i]->msa.right_bound_fraction;
        if (amplicons[i]->msa.joint_coverage < amplicons[weakest]->msa.joint_coverage) weakest = i;
    }
    if (!amplicons.empty()) {
        mean_cov /= amplicons.size();
        mean_left /= amplicons.size();
        mean_right /= amplicons.size();
    }

    // ---- Settings and results text ----
    const double min_c = args.dimer_temp_min.value_or(args.temp);
    const double max_c = args.dimer_temp_max.value_or(args.temp);
    const double cutoff_dg = args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff);
    if (!cutoff_fraction) {
        cutoff_fraction = dimer_bound_fraction(cutoff_dg, min_c, args.dna_conc, false);
    }
    std::vector<std::pair<std::string, std::string>> settings = {
        {"Input", args.input_file},
        {"Output prefix", output_prefix},
        {"Panel", args.baseline == "greedy"
                      ? "greedy baseline: Primer3 top pair per step, no optimization"
                      : std::string("optimized (Delta-PRO)")},
        {"PDR objective", args.baseline == "greedy" ? std::string("n/a (baseline)")
                                                    : args.pdr_objective},
        {"Binding reference", num(args.binding_temp, 1) + " C, " + num(args.dna_conc, 0) +
                                  " nM per primer"},
        {"Coverage limits", "<= " + std::to_string(args.pair_max_mismatches) +
                                " mismatches; <= " +
                                std::to_string(args.pair_max_3prime_mismatches) + " in last " +
                                std::to_string(args.pair_3prime_window) + " nt"},
        {"Dimer cutoff", "bound fraction > " + sci(*cutoff_fraction) + " (dG < " +
                             num(cutoff_dg) + " cal/mol), " + num(min_c, 1) + "-" +
                             num(max_c, 1) + " C"},
        {"Dimer weight", args.dimer_weight + (args.dimer_lambda_linear != 1
                                                  ? ", lambda_linear " +
                                                        num(args.dimer_lambda_linear, 2)
                                                  : std::string())},
        {"Hard 3' rules",
         (args.dimer_forbid_3prime_match
              ? "perfect overlap >= " + std::to_string(args.dimer_forbid_3prime_match) + " nt"
              : std::string("perfect overlap off")) +
             "; " +
             (args.dimer_forbid_3prime_mismatch
                  ? ">= " + std::to_string(args.dimer_forbid_3prime_mismatch) +
                        " nt with <= 1 mismatch"
                  : std::string("1-mismatch rule off"))},
        {"Self-dimers", "scored like pairs"},
        {"PDR expansion", args.baseline == "greedy" ? std::string("n/a (baseline)")
                          : args.expand_affected_pdrs
                              ? "on (" + std::to_string(args.pdr_expansion_bases) + " bp, up to " +
                                    std::to_string(args.pdr_expansion_rounds) +
                                    (args.pdr_expansion_rounds == 1 ? " round)" : " rounds)")
                              : std::string("off")},
        {"Off-target reference", args.ref_file.empty() ? "none" : args.ref_file},
    };
    std::vector<std::pair<std::string, std::string>> results;
    for (const auto& c : coverage) {
        results.push_back({"Coverage " + c.segment, num(100 * c.percent, 2) + "% (" +
                                                        std::to_string(c.covered) + "/" +
                                                        std::to_string(c.length) + " bp), " +
                                                        std::to_string(c.gaps) + " gaps"});
    }
    results.push_back({"Amplicons", std::to_string(amplicons.size()) + " in " +
                                        std::to_string(pool_primers.size()) + " pools"});
    for (const auto& [pool, n] : pool_primers) {
        results.push_back({"Pool " + std::to_string(pool),
                           std::to_string(n) + " primers; worst dimer bound fraction " +
                               (pool_worst.count(pool) ? sci(pool_worst[pool]) : "n/a")});
    }
    results.push_back({"Primers past dimer cutoff", std::to_string(affected)});
    results.push_back({"Forbidden 3' pairs left", std::to_string(forbidden)});
    if (!amplicons.empty()) {
        results.push_back({"Joint coverage (mean)", pct(mean_cov) + "; lowest " +
                                                        pct(amplicons[weakest]->msa.joint_coverage) +
                                                        " (amplicon " + labels[weakest] + ")"});
        results.push_back({"Bound fraction (mean)", "left primers " + pct(mean_left) +
                                                        ", right primers " + pct(mean_right)});
    }

    // ---- Layout ----
    constexpr double kX0 = 190;      // Left edge of the per-amplicon tracks.
    constexpr double kSlot = 40;     // Horizontal space per amplicon.
    constexpr double kBar = 11;      // Width of one bar / column.
    constexpr double kTrack = 150;   // Height of a track.
    constexpr double kLine = 18;     // Text line height.
    const std::size_t text_rows = std::max(settings.size(), results.size());
    const double width = std::max(1100.0, kX0 + amplicons.size() * kSlot + 40);
    const double y_text = 40;
    const double y_rob = y_text + 26 + text_rows * kLine + 50;    // Robustness track top.
    const double y_mm = y_rob + kTrack + 90;                       // Mismatch track top.
    const double height = y_mm + kTrack + 110;

    const auto path = output_prefix + ".summary.svg";
    std::ofstream svg(path);
    if (!svg) throw std::runtime_error("Cannot write " + path);
    svg << std::fixed << std::setprecision(1);
    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << width << "\" height=\""
        << height << "\" viewBox=\"0 0 " << width << ' ' << height
        << "\" font-family=\"Arial, sans-serif\" font-size=\"13\">\n"
        << "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n"
        << "<text x=\"16\" y=\"26\" font-size=\"18\" font-weight=\"bold\" "
           "class=\"figure-title\">Panel summary</text>\n";

    // 1. Run summary: two key/value columns.
    auto column = [&](double x, const char* heading,
                      const std::vector<std::pair<std::string, std::string>>& rows) {
        svg << "<text x=\"" << x << "\" y=\"" << y_text + 16
            << "\" font-size=\"15\" font-weight=\"bold\">" << heading << "</text>\n";
        double y = y_text + 16 + kLine + 4;
        for (const auto& [key, value] : rows) {
            svg << "<text x=\"" << x << "\" y=\"" << y << "\"><tspan font-weight=\"bold\" "
                << "fill=\"#334155\">" << esc(key) << ": </tspan>" << esc(value) << "</text>\n";
            y += kLine;
        }
    };
    column(16, "Settings", settings);
    column(std::max(560.0, width / 2), "Results", results);

    // Shared amplicon axis for tracks 2 and 3.
    // Left edge of the first of `bars` adjacent bars centred in amplicon i's slot.
    auto slot_x = [&](std::size_t i, int bars) {
        return kX0 + i * kSlot + (kSlot - bars * kBar) / 2;
    };
    auto axis = [&](double top, const std::string& title, const std::string& note) {
        svg << "<text x=\"16\" y=\"" << top - 30 << "\" font-size=\"15\" font-weight=\"bold\">"
            << esc(title) << "</text>\n<text x=\"16\" y=\"" << top - 12
            << "\" fill=\"#475569\">" << esc(note) << "</text>\n";
        for (int k = 0; k <= 4; ++k) {
            const double y = top + kTrack * (1 - k / 4.0);
            svg << "<line x1=\"" << kX0 - 4 << "\" x2=\"" << kX0 + amplicons.size() * kSlot
                << "\" y1=\"" << y << "\" y2=\"" << y << "\" stroke=\""
                << (k ? "#e5e7eb" : "#334155") << "\"/>\n<text x=\"" << kX0 - 8 << "\" y=\""
                << y + 4 << "\" text-anchor=\"end\" font-size=\"11\">" << 25 * k
                << "%</text>\n";
        }
        for (std::size_t i = 0; i < amplicons.size(); ++i) {
            svg << "<text x=\"" << kX0 + i * kSlot + kSlot / 2 << "\" y=\"" << top + kTrack + 15
                << "\" text-anchor=\"middle\" font-size=\"10\">" << esc(labels[i]) << "</text>\n";
        }
    };

    // 2. Per-amplicon robustness.
    axis(y_rob, "Amplicon robustness across the alignment",
         "Per amplicon: left and right primers' mean bound fractions over all MSA rows; "
         "translucent cap: best candidate in the PDR.");
    for (std::size_t i = 0; i < amplicons.size(); ++i) {
        const auto& m = amplicons[i]->msa;
        const double x = slot_x(i, 2);
        const std::string tip = "Amplicon " + labels[i] + " (pool " +
                                std::to_string(amplicons[i]->pool) + ", " +
                                std::to_string(amplicons[i]->left.start) + "-" +
                                std::to_string(amplicons[i]->right.start +
                                               amplicons[i]->right.length) +
                                ")\nJoint coverage " + pct(m.joint_coverage) +
                                "\nBound fraction: left " + pct(m.left_bound_fraction) +
                                ", right " + pct(m.right_bound_fraction) +
                                "\nBest candidate in PDR: left " +
                                pct(m.best_left_bound_fraction) + ", right " +
                                pct(m.best_right_bound_fraction) +
                                "\nBest pair (per-genome min): " +
                                pct(m.best_joint_bound_fraction) + " vs selected " +
                                pct(m.joint_bound_fraction) +
                                "\n(per-genome min, used for ranking: " +
                                pct(m.joint_bound_fraction) + ")" +
                                "\nExact 3' match " + pct(m.joint_3prime_match) +
                                "\nUnknown rows " + pct(m.unknown_fraction);
        const double values[2] = {m.left_bound_fraction, m.right_bound_fraction};
        const double bests[2] = {m.best_left_bound_fraction, m.best_right_bound_fraction};
        const char* fills[2] = {"#f59e0b", "#a16207"};
        for (int b = 0; b < 2; ++b) {
            const double v = std::clamp(values[b], 0.0, 1.0);
            // Translucent cap up to the best candidate in the PDR: what the selection gave up.
            const double best = std::clamp(bests[b], 0.0, 1.0);
            if (best > v) {
                svg << "<rect x=\"" << x + b * kBar << "\" y=\"" << y_rob + kTrack * (1 - best)
                    << "\" width=\"" << kBar - 1 << "\" height=\"" << kTrack * (best - v)
                    << "\" fill=\"" << fills[b] << "\" fill-opacity=\"0.3\"><title>"
                    << esc(tip) << "</title></rect>\n";
            }
            svg << "<rect x=\"" << x + b * kBar << "\" y=\"" << y_rob + kTrack * (1 - v)
                << "\" width=\"" << kBar - 1 << "\" height=\"" << kTrack * v << "\" fill=\""
                << fills[b] << "\"><title>" << esc(tip) << "</title></rect>\n";
        }
    }
    {
        const double ly = y_rob + kTrack + 34;
        const std::pair<const char*, const char*> keys[] = {
            {"#f59e0b", "left primer bound fraction"},
            {"#a16207", "right primer bound fraction"},
            {"", "translucent cap: best candidate in PDR"}};
        double lx = kX0;
        for (const auto& [colour, name] : keys) {
            svg << "<rect x=\"" << lx << "\" y=\"" << ly - 10 << "\" width=\"12\" height=\"12\" "
                << (*colour ? "fill=\"" + std::string(colour) + "\""
                            : std::string("fill=\"#a16207\" fill-opacity=\"0.3\""))
                << "/><text x=\"" << lx + 18 << "\" y=\"" << ly
                << "\">" << name << "</text>\n";
            lx += 40 + 7.2 * std::string(name).size();
        }
    }

    // 3. Per-primer mismatch profile: L and R columns under each amplicon.
    axis(y_mm, "Primer mismatch profile",
         "Per primer (left column L, right column R): share of MSA rows by mismatch class; "
         "3'-window = last " + std::to_string(args.pair_3prime_window) +
             " nt, counted before the total.");
    for (std::size_t i = 0; i < amplicons.size(); ++i) {
        const auto& seqs = segments.at(amplicons[i]->segment_id).sequences;
        for (int side = 0; side < 2; ++side) {
            const auto& oligo = side ? amplicons[i]->right : amplicons[i]->left;
            const auto share = mismatch_profile(oligo, side == 1, seqs, args.pair_3prime_window);
            std::string tip = "Amplicon " + labels[i] + (side ? " right" : " left") + " primer " +
                              (side ? revcomp(oligo.seq) : oligo.seq);
            for (int c = 0; c < kClasses; ++c) {
                tip += std::string("\n") + kClassName[c] + ": " + pct(share[c]);
            }
            double y = y_mm + kTrack;
            for (int c = 0; c < kClasses; ++c) {
                const double h = kTrack * share[c];
                if (h <= 0) continue;
                y -= h;
                svg << "<rect x=\"" << slot_x(i, 2) + side * kBar << "\" y=\"" << y
                    << "\" width=\"" << kBar - 1 << "\" height=\"" << h << "\" fill=\""
                    << kClassColour[c] << "\"><title>" << esc(tip) << "</title></rect>\n";
            }
        }
    }
    {
        const double ly = y_mm + kTrack + 34;
        double lx = kX0;
        for (int c = 0; c < kClasses; ++c) {
            svg << "<rect x=\"" << lx << "\" y=\"" << ly - 10 << "\" width=\"12\" height=\"12\" "
                << "fill=\"" << kClassColour[c] << "\"/><text x=\"" << lx + 18 << "\" y=\"" << ly
                << "\">" << esc(kClassName[c]) << "</text>\n";
            lx += 40 + 7.2 * std::string(kClassName[c]).size();
        }
        svg << "<text x=\"" << kX0 << "\" y=\"" << ly + 24 << "\" fill=\"#475569\">"
            << esc("Coverage counts a row when both primers have <= " +
                   std::to_string(args.pair_max_mismatches) + " mismatches and <= " +
                   std::to_string(args.pair_max_3prime_mismatches) + " in the 3'-window.")
            << "</text>\n";
    }
    svg << "</svg>\n";
    svg.close();
    if (!svg) throw std::runtime_error("Failed writing " + path);
    std::cout << "Panel summary written to: " << path << "\n";
}

namespace {

struct ExpansionPoolTerms {
    double forbidden = 0, load = 0, binding_min = 1, binding_sum = 0;
    std::size_t affected = 0, primers = 0, binding_count = 0;
};

// Pool selection terms and each primer's worst dimer bound fraction (self included),
// computed like the selection: same weight, cutoff, temperatures and bound fraction.
std::map<std::size_t, ExpansionPoolTerms>
expansion_terms(const std::vector<PrimerResult>& panel, const Args& args,
                std::vector<std::array<double, 2>>& worst) {
    const double cutoff = args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff);
    const double lo = args.dimer_temp_min.value_or(args.temp);
    const double hi = args.dimer_temp_max.value_or(args.temp);
    const double conc = Thal::dna_conc_nM();
    std::map<std::size_t, ExpansionPoolTerms> pools;
    worst.assign(panel.size(), {0, 0});
    struct Member {
        std::size_t index;
        int side;
        std::string seq;
    };
    std::map<std::size_t, std::vector<Member>> members;
    for (std::size_t i = 0; i < panel.size(); ++i) {
        const auto& p = panel[i];
        members[p.pool].push_back({i, 0, p.left.seq});
        members[p.pool].push_back({i, 1, revcomp(p.right.seq)});
        auto& terms = pools[p.pool];
        terms.primers += 2;
        if (p.msa.sequence_count) {
            terms.binding_min = std::min(terms.binding_min, p.msa.joint_bound_fraction);
            terms.binding_sum += p.msa.joint_bound_fraction;
            ++terms.binding_count;
        }
    }
    for (const auto& [pool, list] : members) {
        auto& terms = pools[pool];
        std::vector<bool> affected(list.size(), false);
        for (std::size_t a = 0; a < list.size(); ++a) {
            for (std::size_t b = a; b < list.size(); ++b) {
                const double dg = Thal::compute_dimer_worst_dg(list[a].seq, list[b].seq, lo, hi);
                const double f = dimer_bound_fraction(dg, lo, conc, false);
                terms.load += f;
                terms.forbidden += dg <= kForbiddenDimerDg / 2;
                for (const auto* m : {&list[a], &list[b]}) {
                    auto& w = worst[m->index][m->side];
                    w = std::max(w, f);
                }
                if (dg < cutoff) {
                    affected[a] = affected[b] = true;
                }
            }
        }
        terms.affected = std::count(affected.begin(), affected.end(), true);
    }
    return pools;
}

// PDR window [start, end) of panel target i, side 0/1, from the segment layout.
std::array<long long, 2> expansion_window(const std::vector<SegmentContext>& segments,
                                          const std::vector<PrimerResult>& panel, std::size_t i,
                                          int side, const Args& args) {
    std::size_t n = 0;
    for (std::size_t j = 0; j < i; ++j) {
        n += panel[j].segment_id == panel[i].segment_id;
    }
    const auto& seg = segments.at(panel[i].segment_id);
    const std::size_t slot = 2 * n + side;
    const long long start = slot < seg.pdr_regions.size()
                                ? (long long)seg.pdr_regions[slot]
                                : (long long)(side ? panel[i].pdr_right : panel[i].pdr_left);
    const long long length = slot < seg.pdr_region_lengths.size()
                                 ? (long long)seg.pdr_region_lengths[slot]
                                 : (long long)args.len_PDR;
    return {start, start + length};
}

// A tab-separated audit: header row, data rows, and "# key<TAB>value" lines.
struct AuditTable {
    std::vector<std::string> header;
    std::vector<std::map<std::string, std::string>> rows;
    std::map<std::string, std::string> meta;
};

AuditTable read_audit(const std::string& path) {
    AuditTable table;
    std::ifstream in(path);
    std::string line;
    auto split = [](const std::string& text) {
        std::vector<std::string> fields;
        std::stringstream stream(text);
        std::string field;
        while (std::getline(stream, field, '\t')) fields.push_back(field);
        return fields;
    };
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') line.pop_back();
        if (line.empty()) continue;
        if (line.compare(0, 2, "# ") == 0) {
            const auto tab = line.find('\t');
            if (tab != std::string::npos) table.meta[line.substr(2, tab - 2)] = line.substr(tab + 1);
            continue;
        }
        const auto fields = split(line);
        if (table.header.empty()) {
            table.header = fields;
            continue;
        }
        std::map<std::string, std::string> row;
        for (std::size_t i = 0; i < fields.size() && i < table.header.size(); ++i) {
            row[table.header[i]] = fields[i];
        }
        table.rows.push_back(std::move(row));
    }
    return table;
}

std::string field(const std::map<std::string, std::string>& row, const std::string& key) {
    const auto it = row.find(key);
    return it == row.end() ? std::string() : it->second;
}

} // namespace

bool write_expansion_changes_svg(const std::string& output_prefix, const Args& args,
                                 const std::vector<SegmentContext>& segments_before,
                                 const std::vector<SegmentContext>& segments_after,
                                 const std::vector<PrimerResult>& before,
                                 const std::vector<PrimerResult>& after) {
    if (before.size() != after.size() || after.empty()) {
        return false;
    }
    struct Row {
        std::size_t index;
        int side;
        bool oligo_changed, window_changed;
        std::array<long long, 2> window_before, window_after;
    };
    std::vector<Row> rows;
    for (std::size_t i = 0; i < after.size(); ++i) {
        for (int side = 0; side < 2; ++side) {
            const Oligo& a = side ? before[i].right : before[i].left;
            const Oligo& b = side ? after[i].right : after[i].left;
            const bool oligo_changed = a.start != b.start || a.length != b.length || a.seq != b.seq;
            const auto wa = expansion_window(segments_before, before, i, side, args);
            const auto wb = expansion_window(segments_after, after, i, side, args);
            const bool window_changed = wa != wb;
            if (oligo_changed || window_changed) {
                rows.push_back({i, side, oligo_changed, window_changed, wa, wb});
            }
        }
    }
    if (rows.empty()) {
        return false;
    }
    std::vector<std::array<double, 2>> worst_before, worst_after;
    const auto terms_before = expansion_terms(before, args, worst_before);
    const auto terms_after = expansion_terms(after, args, worst_after);

    // Amplicon labels in genome order per segment, as in the other figures.
    std::vector<std::size_t> order(after.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        return std::make_pair(after[a].segment_id, after[a].left.start) <
               std::make_pair(after[b].segment_id, after[b].left.start);
    });
    std::vector<std::string> labels(after.size());
    std::map<std::size_t, std::size_t> per_segment;
    for (const auto i : order) {
        const auto sid = after[i].segment_id;
        labels[i] = (segments_after.size() > 1 ? segments_after[sid].name + ":" : std::string()) +
                    std::to_string(++per_segment[sid]);
    }
    std::sort(rows.begin(), rows.end(), [&](const Row& a, const Row& b) {
        const auto pa = std::find(order.begin(), order.end(), a.index) - order.begin();
        const auto pb = std::find(order.begin(), order.end(), b.index) - order.begin();
        return std::make_pair(pa, a.side) < std::make_pair(pb, b.side);
    });

    constexpr double kLine = 20;
    // How the stage ran: one row per expansion round, one per binding search.
    const auto rounds = read_audit(output_prefix + ".expansion-rounds.tsv");
    const auto searches_tsv = read_audit(output_prefix + ".binding-search.tsv");
    struct SearchRow {
        std::string probes;     // "0.750✗ 0.625✓ ..."
        double best = -1;       // Best clean search probe (-1: none).
        std::string binding;    // Pair binding min/mean at `best`.
    };
    std::map<int, SearchRow> searches;
    for (const auto& row : searches_tsv.rows) {
        if (field(row, "probe") != "search") continue;
        auto& entry = searches[std::stoi(field(row, "search"))];
        const double tau = std::stod(field(row, "floor"));
        const bool clean = field(row, "clean") == "1";
        std::ostringstream item;
        item << std::fixed << std::setprecision(3) << tau << (clean ? "\u2713" : "\u2717");
        entry.probes += (entry.probes.empty() ? "" : "  ") + item.str();
        if (clean && tau > entry.best) {
            entry.best = tau;
            entry.binding = pct(std::stod(field(row, "binding_min"))) + " / " +
                            pct(std::stod(field(row, "binding_mean")));
        }
    }
    const bool have_rounds = !rounds.rows.empty();
    const double rounds_top = 86;
    const double search_top =
        rounds_top + (have_rounds ? kLine * (rounds.rows.size() + 1) + 46 : 0);
    const double pool_top = have_rounds || !searches.empty()
                                ? search_top + (searches.empty() ? 0 : kLine * (searches.size() + 1) + 46)
                                : 70;
    const double primer_top = pool_top + kLine * (terms_after.size() + 1) + 46;
    const double width = 1240;
    const double height = primer_top + kLine * (rows.size() + 1) + 30;
    const auto path = output_prefix + ".expansion-changes.svg";
    std::ofstream svg(path);
    if (!svg) throw std::runtime_error("Cannot write " + path);
    svg << std::fixed << std::setprecision(1);
    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << width << "\" height=\""
        << height << "\" viewBox=\"0 0 " << width << ' ' << height
        << "\" font-family=\"Arial, sans-serif\" font-size=\"13\">\n"
        << "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n"
        << "<text x=\"16\" y=\"26\" font-size=\"18\" font-weight=\"bold\" "
           "class=\"figure-title\">What PDR expansion changed</text>\n"
        << "<text x=\"16\" y=\"48\" fill=\"#475569\">Compared with the panel before PDR "
           "expansion; purple = changed. Per-round and before-expansion figures: --separate-svgs.</text>\n";
    // A cell "before -> after", purple and bold when the values differ.
    auto cell = [&](double x, double y, const std::string& a, const std::string& b,
                    const std::string& tip = "") {
        const bool changed = a != b;
        svg << "<text x=\"" << x << "\" y=\"" << y << "\""
            << (changed ? " fill=\"#6d28d9\" font-weight=\"bold\"" : "") << ">"
            << esc(changed ? a + " → " + b : a);
        if (!tip.empty()) svg << "<title>" << esc(tip) << "</title>";
        svg << "</text>\n";
    };
    auto header = [&](double y, const std::vector<std::pair<double, std::string>>& cols) {
        for (const auto& [x, name] : cols) {
            svg << "<text x=\"" << x << "\" y=\"" << y << "\" font-weight=\"bold\" "
                << "fill=\"#334155\">" << esc(name) << "</text>\n";
        }
        svg << "<line x1=\"16\" x2=\"" << width - 16 << "\" y1=\"" << y + 6 << "\" y2=\""
            << y + 6 << "\" stroke=\"#cbd5e1\"/>\n";
    };

    // 0a. Expansion rounds.
    const std::string stop = field(rounds.meta, "stop_reason");
    if (have_rounds) {
        const std::vector<double> rx = {16, 80, 170, 520, 820};
        svg << "<text x=\"16\" y=\"" << rounds_top - 4
            << "\" font-size=\"15\" font-weight=\"bold\">Expansion rounds</text>\n";
        header(rounds_top + kLine, {{rx[0], "Round"}, {rx[1], "Step"}, {rx[2], "Result"},
                                    {rx[3], "Primers past cutoff (pool 1 / 2)"},
                                    {rx[4], "Candidate pairs added"}});
        double ry = rounds_top + 2 * kLine + 4;
        std::size_t last_binding = rounds.rows.size();
        for (std::size_t i = 0; i < rounds.rows.size(); ++i) {
            if (field(rounds.rows[i], "step") == "binding") last_binding = i;
        }
        for (std::size_t i = 0; i < rounds.rows.size(); ++i) {
            const auto& row = rounds.rows[i];
            const bool binding = field(row, "step") == "binding";
            std::string result = field(row, "status");
            if (binding) {
                result = result == "grown" ? "widened PDRs of blocking primers" : result;
                if (i == last_binding && stop == "binding_expansion_no_gain") {
                    result += " (undone: no floor gain)";
                }
            }
            const std::string before = field(row, "pool1_before") + " / " +
                                       field(row, "pool2_before");
            const std::string after = field(row, "pool1_after") + " / " +
                                      field(row, "pool2_after");
            svg << "<text x=\"" << rx[0] << "\" y=\"" << ry << "\">" << esc(field(row, "round"))
                << "</text>\n<text x=\"" << rx[1] << "\" y=\"" << ry << "\">"
                << esc(field(row, "step")) << "</text>\n<text x=\"" << rx[2] << "\" y=\"" << ry
                << "\">" << esc(result) << "</text>\n";
            if (binding) {
                svg << "<text x=\"" << rx[3] << "\" y=\"" << ry << "\">" << esc(before)
                    << " at the blocking floor</text>\n";
            } else {
                cell(rx[3], ry, before, after);
            }
            svg << "<text x=\"" << rx[4] << "\" y=\"" << ry << "\">"
                << esc(field(row, "added_filtered_pairs")) << "</text>\n";
            ry += kLine;
        }
    }
    // 0b. Binding search.
    if (!searches.empty()) {
        const std::vector<double> sx = {16, 90, 640, 900};
        const std::string floor_start = field(searches_tsv.meta, "floor_start");
        auto fixed3 = [](const std::string& text) {
            if (text.empty()) return text;
            std::ostringstream out;
            out << std::fixed << std::setprecision(3) << std::stod(text);
            return out.str();
        };
        const std::string floor_final = fixed3(field(searches_tsv.meta, "floor_final"));
        svg << "<text x=\"16\" y=\"" << search_top - 4
            << "\" font-size=\"15\" font-weight=\"bold\">Binding search: floor "
            << esc(fixed3(floor_start)) << " \u2192 " << esc(floor_final) << " (stop: "
            << esc(field(searches_tsv.meta, "stop_reason"))
            << "; progressive filling: floor = minimum joint bound fraction of the "
               "active PDRs)</text>\n";
        header(search_top + kLine, {{sx[0], "Search"}, {sx[1], "Probes (\u2713 clean, \u2717 not)"},
                                    {sx[2], "Best clean floor"},
                                    {sx[3], "Pair binding min / mean"}});
        double sy = search_top + 2 * kLine + 4;
        double previous = floor_start.empty() ? 0 : std::stod(floor_start);
        for (const auto& [index, entry] : searches) {
            const bool gain = entry.best > previous + 1e-12;
            std::ostringstream best;
            best << std::fixed << std::setprecision(3);
            if (entry.best < 0) {
                best << "none";
            } else {
                best << entry.best;
            }
            svg << "<text x=\"" << sx[0] << "\" y=\"" << sy << "\">" << index
                << "</text>\n<text x=\"" << sx[1] << "\" y=\"" << sy << "\">"
                << esc(entry.probes) << "</text>\n<text x=\"" << sx[2] << "\" y=\"" << sy << "\""
                << (gain ? " fill=\"#6d28d9\" font-weight=\"bold\"" : "") << ">"
                << esc(best.str()) << (gain ? "" : " (no gain)") << "</text>\n<text x=\""
                << sx[3] << "\" y=\"" << sy << "\">" << esc(entry.binding) << "</text>\n";
            if (gain) previous = entry.best;
            sy += kLine;
        }
    }

    // 1. Pool selection terms, in comparison order.
    const std::vector<double> px = {16, 90, 250, 470, 760, 980};
    svg << "<text x=\"16\" y=\"" << pool_top - 4 << "\" font-size=\"15\" font-weight=\"bold\">"
        << "Selection terms per pool (min-affected-primers order)</text>\n";
    header(pool_top + kLine, {{px[0], "Pool"}, {px[1], "Forbidden 3'"},
                              {px[2], "Primers past cutoff"}, {px[3], "Dimer load (band)"},
                              {px[4], "Pair binding, min"}, {px[5], "Pair binding, mean"}});
    double y = pool_top + 2 * kLine + 4;
    for (const auto& [pool, after_terms] : terms_after) {
        const auto found = terms_before.find(pool);
        const ExpansionPoolTerms before_terms =
            found == terms_before.end() ? ExpansionPoolTerms{} : found->second;
        auto load_text = [](const ExpansionPoolTerms& t) {
            return sci(t.load) + " (" + num(dimer_load_band(t.load)) + ")";
        };
        auto bind = [](const ExpansionPoolTerms& t, bool mean) {
            if (!t.binding_count) return std::string("n/a");
            return pct(mean ? t.binding_sum / t.binding_count : t.binding_min);
        };
        svg << "<text x=\"" << px[0] << "\" y=\"" << y << "\">" << pool << "</text>\n";
        cell(px[1], y, num(before_terms.forbidden), num(after_terms.forbidden));
        cell(px[2], y, std::to_string(before_terms.affected) + "/" + std::to_string(before_terms.primers),
             std::to_string(after_terms.affected) + "/" + std::to_string(after_terms.primers));
        cell(px[3], y, load_text(before_terms), load_text(after_terms));
        cell(px[4], y, bind(before_terms, false), bind(after_terms, false));
        cell(px[5], y, bind(before_terms, true), bind(after_terms, true));
        y += kLine;
    }

    // 2. Changed primers.
    const std::vector<double> cx = {16, 100, 150, 200, 470, 760, 980};
    svg << "<text x=\"16\" y=\"" << primer_top - 4 << "\" font-size=\"15\" font-weight=\"bold\">"
        << "Changed primers (" << rows.size() << " of " << 2 * after.size()
        << "; hover a primer for its sequences)</text>\n";
    header(primer_top + kLine, {{cx[0], "Amplicon"}, {cx[1], "Side"}, {cx[2], "Pool"},
                                {cx[3], "Primer (reference coordinates)"}, {cx[4], "PDR window"},
                                {cx[5], "Own mean bound fraction"},
                                {cx[6], "Worst dimer bound fraction"}});
    y = primer_top + 2 * kLine + 4;
    for (const auto& r : rows) {
        const auto& ob = r.side ? before[r.index].right : before[r.index].left;
        const auto& oa = r.side ? after[r.index].right : after[r.index].left;
        auto coords = [](const Oligo& o) {
            return std::to_string(o.start) + "-" + std::to_string(o.start + o.length);
        };
        auto window = [](const std::array<long long, 2>& w) {
            return std::to_string(w[0]) + "-" + std::to_string(w[1]);
        };
        const double fb = r.side ? before[r.index].msa.right_bound_fraction
                                 : before[r.index].msa.left_bound_fraction;
        const double fa = r.side ? after[r.index].msa.right_bound_fraction
                                 : after[r.index].msa.left_bound_fraction;
        svg << "<text x=\"" << cx[0] << "\" y=\"" << y << "\">" << esc(labels[r.index])
            << "</text>\n<text x=\"" << cx[1] << "\" y=\"" << y << "\">" << (r.side ? "R" : "L")
            << "</text>\n<text x=\"" << cx[2] << "\" y=\"" << y << "\">" << after[r.index].pool
            << "</text>\n";
        const auto physical = [&](const Oligo& o) { return r.side ? revcomp(o.seq) : o.seq; };
        cell(cx[3], y, coords(ob), coords(oa),
             "Before: " + physical(ob) + "\nAfter:  " + physical(oa) + "\n(physical 5'->3')");
        cell(cx[4], y, window(r.window_before), window(r.window_after));
        cell(cx[5], y, pct(fb), pct(fa));
        cell(cx[6], y, sci(worst_before[r.index][r.side]), sci(worst_after[r.index][r.side]));
        y += kLine;
    }
    svg << "</svg>\n";
    if (!svg) throw std::runtime_error("Failed writing " + path);
    std::cout << "PDR expansion changes written to: " << path << "\n";
    return true;
}
