#include "dimer_topology_report.hpp"
#include "duplex_binding.hpp"
#include "thal.hpp"

namespace {

// Matrix colour scale (log10 bound fraction) and strip axis range.
constexpr double kColourLogMin = kDimerColourLogMin;
constexpr double kColourLogMax = kDimerColourLogMax;
constexpr double kStripLogMin = -9.0;
constexpr double kStripLogMax = -1.0;
constexpr double kCell = 14.0;
constexpr double kX0 = 110.0;      // matrix left edge (row labels to its left)
constexpr double kHeader = 196.0;  // header and legend height
constexpr double kStripRow = 22.0; // strip row height

std::string esc(const std::string& text) {
    std::string out;
    for (char c : text) {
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

// Pale grey, violet, indigo; also used for the coverage SVG primers (dimer_fraction_colour).
std::string colour(double fraction) {
    if (!(fraction > 0)) {
        return "rgb(244,244,245)";
    }
    static const int stops[3][3] = {{228, 228, 231}, {139, 92, 246}, {30, 27, 75}};
    const double t = std::clamp((std::log10(fraction) - kColourLogMin) /
                                    (kColourLogMax - kColourLogMin),
                                0.0, 1.0) *
                     2.0;
    const int segment = std::min(1, static_cast<int>(t));
    const double u = t - segment;
    std::ostringstream out;
    out << "rgb(";
    for (int k = 0; k < 3; ++k) {
        out << (k ? "," : "")
            << std::lround(stops[segment][k] + (stops[segment + 1][k] - stops[segment][k]) * u);
    }
    out << ")";
    return out.str();
}

double bound(double dg, double temperature_c, double conc_nM, bool homodimer) {
    if (!std::isfinite(dg)) {
        return 0;
    }
    return duplex_binding_from_dg(dg, temperature_c, conc_nM, conc_nM, homodimer).fraction1;
}

std::string sci(double value) {
    if (!(value > 0)) {
        return "0";
    }
    std::ostringstream out;
    out << std::scientific << std::setprecision(1) << value;
    return out.str();
}

std::string energy(double dg) {
    if (!std::isfinite(dg)) {
        return "none";
    }
    std::ostringstream out;
    out << std::fixed << std::setprecision(0) << dg << " cal/mol";
    return out.str();
}

// "<segment>_<n>_LEFT_1" -> "<n>L" (prefixed by the segment when several exist).
std::string short_label(const std::string& name, bool with_segment) {
    for (const auto& [tag, side] : {std::make_pair(std::string("_LEFT_"), 'L'),
                                    std::make_pair(std::string("_RIGHT_"), 'R')}) {
        const auto at = name.rfind(tag);
        if (at == std::string::npos) {
            continue;
        }
        const auto head = name.substr(0, at);
        const auto cut = head.rfind('_');
        if (cut == std::string::npos) {
            break;
        }
        const auto label = head.substr(cut + 1) + side;
        return with_segment ? head.substr(0, cut) + ":" + label : label;
    }
    return name;
}

std::string segment_of(const std::string& name) {
    for (const char* tag : {"_LEFT_", "_RIGHT_"}) {
        const auto at = name.rfind(tag);
        if (at != std::string::npos) {
            const auto head = name.substr(0, at);
            const auto cut = head.rfind('_');
            return cut == std::string::npos ? head : head.substr(0, cut);
        }
    }
    return name;
}

const char* term_name(int dominant) {
    return dominant == 2 ? "3'-3' overlap (amplifiable)"
                         : dominant == 1 ? "one 3' end paired" : "best structure (any)";
}

std::string lower(std::string text) {
    for (char& c : text) {
        c = static_cast<char>(std::tolower(static_cast<unsigned char>(c)));
    }
    return text;
}

// A potential amplification product: the dimer drawn with its paired 3'-3' block
// in uppercase and '|' per base pair, and the extended strand (primer in uppercase,
// copied partner tail in lowercase). Lines are monospace-aligned.
struct ProductSketch {
    std::string title;
    std::vector<std::string> lines;
    double f_two = 0;
};

ProductSketch sketch_product(const std::string& name_a, const std::string& a,
                             const std::string& name_b, const std::string& b,
                             const Thal::DimerTopologyTerms& t, double f_two,
                             double cutoff_fraction, bool self) {
    const auto& at = a;
    const auto& bt = b;
    const std::size_t k = t.overlap;
    const std::string b_drawn(bt.rbegin(), bt.rend()); // 3'->5'
    // Top: 5' unpaired | PAIRED 3'. Bottom: 3' PAIRED | unpaired 5'.
    std::string top = "5' " + lower(at.substr(0, at.size() - k)) + at.substr(at.size() - k) + " 3'";
    std::string bottom = "3' " + b_drawn.substr(0, k) + lower(b_drawn.substr(k)) + " 5'";
    const long paired_top = 3 + static_cast<long>(at.size() - k);
    const long paired_bottom = 3;
    long shift_top = 0, shift_bottom = paired_top - paired_bottom;
    if (shift_bottom < 0) {
        shift_top = -shift_bottom;
        shift_bottom = 0;
    }
    ProductSketch sketch;
    sketch.f_two = f_two;
    const std::string product = at + lower(revcomp(bt.substr(0, bt.size() - k)));
    std::ostringstream title;
    title << name_a << " x " << name_b << ": " << k << "-nt 3'-3' overlap"
          << ", bound fraction " << sci(f_two) << " (" << std::fixed << std::setprecision(2)
          << (cutoff_fraction > 0 ? f_two / cutoff_fraction : 0) << "x cutoff)";
    sketch.title = title.str();
    sketch.lines.push_back(std::string(shift_top, ' ') + top + "   " + name_a);
    sketch.lines.push_back(std::string(shift_top + paired_top, ' ') + std::string(k, '|'));
    sketch.lines.push_back(std::string(shift_bottom, ' ') + bottom + "   " + name_b);
    std::ostringstream extended;
    extended << "product " << product.size() << " bp: 5' " << product << " 3'";
    sketch.lines.push_back(extended.str());
    sketch.lines.push_back(self ? "next cycles: " + name_a +
                                      " primes both strands (full-length match): grows every cycle"
                                : "next cycles: " + name_a + " and " + name_b +
                                      " each prime one strand (full-length match): grows every "
                                      "cycle");
    return sketch;
}

constexpr std::size_t kMaxSketches = 4;
constexpr double kSketchHeight = 6 * 13.0 + 10.0;

double strip_x(double fraction, double x0, double width) {
    const double v = std::clamp(std::log10(fraction), kStripLogMin, kStripLogMax);
    return x0 + (v - kStripLogMin) / (kStripLogMax - kStripLogMin) * width;
}
} // namespace

std::string dimer_fraction_colour(double fraction) { return colour(fraction); }

double dimer_bound_fraction(double dg, double temperature_c, double conc_nM, bool homodimer) {
    return bound(dg, temperature_c, conc_nM, homodimer);
}


void write_dimer_topology_svg(const std::string& output_prefix,
                              const std::vector<DimerReportPrimer>& primers, double cutoff_dg,
                              double min_c, double max_c,
                              const std::map<std::size_t, std::string>& pool_tooltips) {
    const auto& weight = Thal::dimer_topology();
    const bool topology = weight.enabled;
    // lambda_linear = 1 (default) makes the topology weight equal dG_any, so the lambda
    // formula, RT ln L and the 3'-anchored triangles only carry information above 1.
    const bool lambda_on = topology && weight.lambda_linear != 1;
    const double conc = Thal::dna_conc_nM();
    const double cutoff_fraction = bound(cutoff_dg, min_c, conc, false);
    const double rt = 1.98720425864083 * (min_c + 273.15);
    const bool rules_on = weight.forbid_perfect_3prime || weight.forbid_mismatch_window;
    std::string rules_text;
    if (weight.forbid_perfect_3prime) {
        rules_text += "no perfect 3'-3' match >= " + std::to_string(weight.forbid_perfect_3prime) +
                      " nt";
    }
    if (weight.forbid_mismatch_window) {
        rules_text += std::string(rules_text.empty() ? "" : "; ") + "no terminal " +
                      std::to_string(weight.forbid_mismatch_window) + " nt or longer with <= 1 mismatch";
    }

    std::map<std::size_t, std::vector<std::size_t>> pools;
    std::set<std::string> segments;
    for (std::size_t i = 0; i < primers.size(); ++i) {
        pools[primers[i].pool].push_back(i);
        segments.insert(segment_of(primers[i].name));
    }
    const bool multi_segment = segments.size() > 1;

    struct Cell {
        Thal::DimerTopologyTerms terms;
        double weight_dg = 0, f_weight = 0, f_eff = 0, f_any = 0, f_one = 0, f_two = 0;
        bool self = false;
        std::string forbidden; // 3' rule that forbids the pair, "" if allowed
    };
    std::size_t widest = 0;
    std::map<std::size_t, std::vector<std::vector<Cell>>> cells;
    std::map<std::size_t, std::vector<ProductSketch>> sketches;
    for (const auto& [pool, members] : pools) {
        widest = std::max(widest, members.size());
        auto& matrix = cells[pool];
        matrix.resize(members.size());
        for (std::size_t r = 0; r < members.size(); ++r) {
            for (std::size_t c = 0; c <= r; ++c) {
                const auto& a = primers[members[r]].sequence;
                const auto& b = primers[members[c]].sequence;
                Cell cell;
                cell.self = r == c;
                cell.terms = Thal::compute_dimer_topology_terms(a, b, min_c, max_c);
                cell.weight_dg = topology ? cell.terms.effective : cell.terms.any;
                cell.f_weight = bound(cell.weight_dg, min_c, conc, cell.self);
                cell.f_eff = bound(cell.terms.effective, min_c, conc, cell.self);
                cell.forbidden = Thal::dimer_forbidden_reason(a, b);
                cell.f_any = bound(cell.terms.any, min_c, conc, cell.self);
                cell.f_one = bound(cell.terms.one_end, min_c, conc, cell.self);
                cell.f_two = bound(cell.terms.both_ends, min_c, conc, cell.self);
                matrix[r].push_back(cell);
            }
        }
        // Strongest potential amplification products in this pool.
        std::vector<std::pair<std::size_t, std::size_t>> overlaps;
        for (std::size_t r = 0; r < members.size(); ++r) {
            for (std::size_t c = 0; c <= r; ++c) {
                if (matrix[r][c].terms.overlap) {
                    overlaps.emplace_back(r, c);
                }
            }
        }
        std::sort(overlaps.begin(), overlaps.end(), [&](const auto& x, const auto& y) {
            return matrix[x.first][x.second].f_two > matrix[y.first][y.second].f_two;
        });
        if (overlaps.size() > kMaxSketches) {
            overlaps.resize(kMaxSketches);
        }
        for (const auto& [r, c] : overlaps) {
            const auto& pr = primers[members[r]];
            const auto& pc = primers[members[c]];
            sketches[pool].push_back(sketch_product(
                short_label(pr.name, multi_segment), pr.sequence,
                short_label(pc.name, multi_segment), pc.sequence, matrix[r][c].terms,
                matrix[r][c].f_two, cutoff_fraction, r == c));
        }
    }

    const double strip_width = std::max(widest * kCell, 420.0);
    double width = std::max(kX0 + std::max(widest * kCell, strip_width) + 60.0, 980.0);
    std::size_t widest_sketch = 0;
    for (const auto& [pool, list] : sketches) {
        for (const auto& sketch : list) {
            for (const auto& line : sketch.lines) {
                widest_sketch = std::max(widest_sketch, line.size());
            }
        }
    }
    auto block_height = [&](std::size_t pool, std::size_t n) {
        const std::size_t products = sketches[pool].size();
        return 26.0 + n * kCell + 46.0 + 2 * kStripRow + 58.0 +
               (products ? 26.0 + products * kSketchHeight : 0.0);
    };
    double height = kHeader;
    for (const auto& [pool, members] : pools) {
        height += block_height(pool, members.size());
    }
    width = std::max(width, 40.0 + widest_sketch * 6.6); // 11 px monospace

    const auto path = output_prefix + ".dimer-topology.svg";
    std::ofstream svg(path);
    if (!svg) {
        throw std::runtime_error("Cannot write " + path);
    }
    svg << std::fixed << std::setprecision(1);
    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << width << "\" height=\""
        << height << "\" viewBox=\"0 0 " << width << ' ' << height
        << "\" font-family=\"Helvetica, Arial, sans-serif\" font-size=\"11\">\n"
        << "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n";

    // Header: what the selection optimized and what it leaves out.
    std::ostringstream formula;
    formula << std::fixed << std::setprecision(0);
    if (lambda_on) {
        formula << "Optimized dimer weight: topology. dG_eff = min( dG_any, dG_3'end - RT ln "
                << std::setprecision(2) << weight.lambda_linear << " ), RT ln L = "
                << std::setprecision(0) << rt * std::log(weight.lambda_linear) << " cal/mol at "
                << std::setprecision(1) << min_c << " C.";
    } else {
        formula << "Optimized dimer weight: best-structure dG"
                << (topology ? "" : " (experimental)") << ".";
    }
    formula << " Amplifiable 3'-3' matches are handled by the hard 3' rules.";
    std::ostringstream cutoff_text;
    cutoff_text << std::fixed << "Cutoff: dG < " << std::setprecision(0) << cutoff_dg
                << " cal/mol, i.e. bound fraction > " << sci(cutoff_fraction) << " at "
                << std::setprecision(1) << min_c << " C and " << conc
                << " nM per primer. dG is the worst over " << min_c << "-" << max_c
                << " C. Colours: bound fraction of the optimized weight"
                << (lambda_on ? " (lambda-weighted)" : "") << ".";
    svg << "<text x=\"16\" y=\"24\" font-size=\"15\" font-weight=\"bold\" "
           "class=\"figure-title\">Dimer topology: "
        << esc(fs::path(output_prefix).filename().string()) << "</text>\n"
        << "<text x=\"16\" y=\"44\">" << esc(formula.str()) << "</text>\n"
        << "<text x=\"16\" y=\"60\">" << esc(cutoff_text.str()) << "</text>\n"
        << "<text x=\"16\" y=\"76\" fill=\"#b91c1c\">"
        << "Self-dimers (diagonal, dashed) are scored like pairs. Not in the objective: "
           "third-primer chaining.</text>\n"
        << "<text x=\"16\" y=\"92\">"
        << (weight.forbid_perfect_3prime
                ? "Circles mark exact 3'-3' overlaps of >= " +
                      std::to_string(weight.forbid_perfect_3prime) +
                      " nt (forbidden by the perfect-match rule); "
                : std::string("3'-3' overlap detection is off (--dimer-forbid-3prime-match 0). "))
        << (lambda_on ? "triangles mark a 3'-anchored structure setting the weight within 10x "
                        "of the cutoff. "
                      : "")
        << "Hover a cell for energies and sequences."
        << (rules_on ? esc(" Hard 3' rules: " + rules_text + " (forbidden pairs outlined).") : "")
        << "</text>\n";

    // Colour bar with the cutoff marked.
    const double bar_x = 16, bar_y = 114, bar_w = 300, bar_h = 12;
    for (int k = 0; k < 60; ++k) {
        const double v = kColourLogMin + (kColourLogMax - kColourLogMin) * (k + 0.5) / 60;
        svg << "<rect x=\"" << bar_x + bar_w * k / 60 << "\" y=\"" << bar_y << "\" width=\""
            << bar_w / 60 + 0.3 << "\" height=\"" << bar_h << "\" fill=\""
            << colour(std::pow(10, v)) << "\"/>\n";
    }
    for (int e = static_cast<int>(kColourLogMin); e <= static_cast<int>(kColourLogMax); ++e) {
        const double x = bar_x + bar_w * (e - kColourLogMin) / (kColourLogMax - kColourLogMin);
        svg << "<line x1=\"" << x << "\" x2=\"" << x << "\" y1=\"" << bar_y + bar_h
            << "\" y2=\"" << bar_y + bar_h + 4 << "\" stroke=\"#374151\"/>\n"
            << "<text x=\"" << x << "\" y=\"" << bar_y + bar_h + 15
            << "\" text-anchor=\"middle\" font-size=\"10\">1e" << e << "</text>\n";
    }
    if (cutoff_fraction > 0) {
        const double v =
            std::clamp(std::log10(cutoff_fraction), kColourLogMin, kColourLogMax);
        const double x = bar_x + bar_w * (v - kColourLogMin) / (kColourLogMax - kColourLogMin);
        svg << "<line x1=\"" << x << "\" x2=\"" << x << "\" y1=\"" << bar_y - 4 << "\" y2=\""
            << bar_y + bar_h + 2 << "\" stroke=\"#dc2626\" stroke-width=\"2\"/>\n"
            << "<text x=\"" << x << "\" y=\"" << bar_y - 7
            << "\" text-anchor=\"middle\" font-size=\"10\" fill=\"#dc2626\">cutoff</text>\n";
    }
    svg << "<text x=\"" << bar_x << "\" y=\"" << bar_y + 42
        << "\" font-size=\"10\">bound fraction</text>\n";

    // Symbol legend, one row per symbol in use.
    const double lx = 360;
    double ly = 122;
    auto legend_row = [&](const std::string& swatch, const std::string& label) {
        svg << swatch << "<text x=\"" << lx + 20 << "\" y=\"" << ly + 3 << "\">" << esc(label)
            << "</text>\n";
        ly += 20;
    };
    auto cell_rect = [&](double fraction, const std::string& stroke) {
        std::ostringstream r;
        r << std::fixed << std::setprecision(1) << "<rect x=\"" << lx << "\" y=\"" << ly - 8
          << "\" width=\"" << kCell << "\" height=\"" << kCell << "\" fill=\""
          << colour(fraction) << "\"" << stroke << "/>\n";
        return r.str();
    };
    if (lambda_on) {
        std::ostringstream tri;
        tri << std::fixed << std::setprecision(1) << "<path d=\"M" << lx + 4 << ',' << ly - 4
            << " L" << lx + 10.5 << ',' << ly - 1 << " L" << lx + 4 << ',' << ly + 2
            << " Z\" fill=\"#ffffff\" stroke=\"#111827\" stroke-width=\"0.6\"/>\n";
        legend_row(cell_rect(1e-5, "") + tri.str(), "one 3' end paired sets the weight");
    }
    if (weight.forbid_perfect_3prime) {
        std::ostringstream circle;
        circle << std::fixed << std::setprecision(1) << "<circle cx=\"" << lx + kCell / 2
               << "\" cy=\"" << ly - 8 + kCell / 2
               << "\" r=\"3.3\" fill=\"#f59e0b\" stroke=\"#78350f\" stroke-width=\"0.7\"/>\n";
        legend_row(cell_rect(1e-5, "") + circle.str(),
                   "exact 3'-3' overlap >= " + std::to_string(weight.forbid_perfect_3prime) +
                       " nt (both 3' ends paired: amplifiable; forbidden)");
    }
    legend_row(cell_rect(1e-3, " stroke=\"#dc2626\" stroke-width=\"1.6\""),
               rules_on ? "past the cutoff, or forbidden by a hard 3' rule"
                        : "past the cutoff under the optimized weight");
    legend_row(cell_rect(1e-6, " stroke=\"#6b7280\" stroke-dasharray=\"2,1\""),
               "self-dimer (diagonal): scored like a pair");

    double top = kHeader;
    for (const auto& [pool, members] : pools) {
        const auto& matrix = cells[pool];
        const std::size_t n = members.size();
        std::size_t past = 0, amplifiable = 0, forbidden = 0;
        for (const auto& row : matrix) {
            for (const auto& cell : row) {
                forbidden += !cell.forbidden.empty();
                if (cell.self) {
                    continue;
                }
                past += cell.weight_dg < cutoff_dg;
                amplifiable += cell.terms.overlap > 0;
            }
        }
        svg << "<text x=\"16\" y=\"" << top + 16 << "\" font-size=\"13\" font-weight=\"bold\">Pool "
            << pool << "</text>\n"
            << "<text x=\"80\" y=\"" << top + 16 << "\""
            << (pool_tooltips.count(pool) ? " style=\"cursor:help\"" : "") << ">" << n
            << " primers; pairs past cutoff: " << past
            << "; pairs with an exact 3'-3' overlap: " << amplifiable
            << (rules_on ? "; forbidden 3' matches: " + std::to_string(forbidden) : "");
        if (const auto tip = pool_tooltips.find(pool); tip != pool_tooltips.end()) {
            svg << " (hover: selection terms)<title>" << esc(tip->second) << "</title>";
        }
        svg << "</text>\n";
        const double y0 = top + 26;
        for (std::size_t r = 0; r < n; ++r) {
            const auto& pr = primers[members[r]];
            svg << "<text x=\"" << kX0 - 4 << "\" y=\"" << y0 + r * kCell + 10.5
                << "\" text-anchor=\"end\" font-size=\"10\">"
                << esc(short_label(pr.name, multi_segment)) << "<title>" << esc(pr.name) << ' '
                << esc(pr.sequence) << "</title></text>\n";
            for (std::size_t c = 0; c <= r; ++c) {
                const auto& cell = matrix[r][c];
                const auto& pc = primers[members[c]];
                const double x = kX0 + c * kCell, y = y0 + r * kCell;
                const bool over =
                    (!cell.self && cell.weight_dg < cutoff_dg) || !cell.forbidden.empty();
                svg << "<g><rect x=\"" << x << "\" y=\"" << y << "\" width=\"" << kCell
                    << "\" height=\"" << kCell << "\" fill=\"" << colour(cell.f_weight) << "\"";
                if (over) {
                    svg << " stroke=\"#dc2626\" stroke-width=\"1.6\"";
                } else if (cell.self) {
                    svg << " stroke=\"#6b7280\" stroke-width=\"0.8\" stroke-dasharray=\"2,1\"";
                } else {
                    svg << " stroke=\"#ffffff\" stroke-width=\"0.5\"";
                }
                svg << "/>";
                // Mark the topology term only where it matters: lambda-weighted
                // fraction within 10x of the cutoff.
                const bool relevant = cell.f_eff >= 0.1 * cutoff_fraction;
                if (cell.terms.overlap > 0) {
                    svg << "<circle cx=\"" << x + kCell / 2 << "\" cy=\"" << y + kCell / 2
                        << "\" r=\"3.3\" fill=\"#f59e0b\" stroke=\"#78350f\" "
                           "stroke-width=\"0.7\"/>";
                } else if (lambda_on && relevant && cell.terms.dominant == 1) {
                    svg << "<path d=\"M" << x + 4 << ',' << y + 4 << " L" << x + 10.5 << ','
                        << y + 7 << " L" << x + 4 << ',' << y + 10
                        << " Z\" fill=\"#ffffff\" stroke=\"#111827\" stroke-width=\"0.6\"/>";
                }
                svg << "<title>" << esc(short_label(pr.name, multi_segment)) << " x "
                    << esc(short_label(pc.name, multi_segment)) << " (pool " << pool << ")\n"
                    << esc(pr.name) << ": " << esc(pr.sequence) << '\n'
                    << esc(pc.name) << ": " << esc(pc.sequence) << '\n'
                    << (cell.self ? "Self-dimer weight (" : "Optimized weight (")
                    << (topology ? "topology" : "best-structure") << "): " << energy(cell.weight_dg) << ", fraction " << sci(cell.f_weight)
                    << (over ? "  PAST CUTOFF" : "") << '\n'
                    << (cell.forbidden.empty() ? ""
                                               : esc("FORBIDDEN by 3' rule: " + cell.forbidden) + "\n")
                    << "Topology term setting dG_eff: " << term_name(cell.terms.dominant)
                    << " (dG_eff " << energy(cell.terms.effective) << ", weighted fraction "
                    << sci(cell.f_eff) << ")\n"
                    << "dG any structure: " << energy(cell.terms.any) << " (fraction "
                    << sci(cell.f_any) << ")\n"
                    << "dG one 3' end paired: " << energy(cell.terms.one_end) << " (fraction "
                    << sci(cell.f_one) << ")\n"
                    << "dG 3'-3' overlap: " << energy(cell.terms.both_ends);
                if (cell.terms.overlap) {
                    const auto& t = cell.terms;
                    const auto& at = pr.sequence;
                    const auto& bt = pc.sequence;
                    svg << ", " << t.overlap << " nt (fraction " << sci(cell.f_two) << ")\n"
                        << "Potential amplification product: "
                        << at.size() + bt.size() - t.overlap << " bp, re-primed by "
                        << (cell.self ? "this primer on both strands"
                                      : "both primers, one per strand");
                }
                if (cell.self) {
                    svg << "\nSelf-dimer: scored by the selection like a pair";
                }
                svg << "</title></g>\n";
            }
        }
        for (std::size_t c = 0; c < n; ++c) {
            const double x = kX0 + c * kCell + kCell / 2 + 3;
            const double y = y0 + n * kCell + 4;
            svg << "<text x=\"" << x << "\" y=\"" << y << "\" font-size=\"10\" "
                << "text-anchor=\"end\" transform=\"rotate(-60 " << x << ' ' << y << ")\">"
                << esc(short_label(primers[members[c]].name, multi_segment)) << "</text>\n";
        }

        // Strips: optimized weight of every pair, and amplifiable overlaps.
        const double sy = y0 + n * kCell + 46;
        const double sx = kX0;
        // Self-dimer overlaps are not drawn in the strips; the diagonal cells show them.
        const char* labels[2] = {"weight, pairs", "3'-3' overlap, pairs"};
        for (int row = 0; row < 2; ++row) {
            const double cy = sy + row * kStripRow + kStripRow / 2;
            svg << "<text x=\"" << sx - 4 << "\" y=\"" << cy + 3.5
                << "\" text-anchor=\"end\" font-size=\"10\">" << labels[row] << "</text>\n"
                << "<line x1=\"" << sx << "\" x2=\"" << sx + strip_width << "\" y1=\"" << cy
                << "\" y2=\"" << cy << "\" stroke=\"#e5e7eb\"/>\n";
            for (std::size_t r = 0; r < n; ++r) {
                for (std::size_t c = 0; c <= r; ++c) {
                    const auto& cell = matrix[r][c];
                    double f = 0;
                    if (row == 0 && !cell.self) {
                        f = cell.f_weight;
                    } else if (row == 1 && !cell.self && cell.terms.overlap) {
                        f = cell.f_two;
                    }
                    if (!(f > 0)) {
                        continue;
                    }
                    const bool hot = f > cutoff_fraction;
                    svg << "<circle cx=\"" << strip_x(f, sx, strip_width) << "\" cy=\"" << cy
                        << "\" r=\"" << (row == 0 ? 2.2 : 3.2) << "\" fill=\""
                        << (row == 0 ? "#8b5cf6" : "#f59e0b") << "\" fill-opacity=\"0.55\""
                        << (hot ? " stroke=\"#dc2626\" stroke-width=\"1.2\"" : "")
                        << "><title>" << esc(short_label(primers[members[r]].name, multi_segment))
                        << " x " << esc(short_label(primers[members[c]].name, multi_segment))
                        << ": " << sci(f) << "</title></circle>\n";
                }
            }
        }
        const double axis_y = sy + 2 * kStripRow + 2;
        for (int e = static_cast<int>(kStripLogMin); e <= static_cast<int>(kStripLogMax); ++e) {
            const double x = strip_x(std::pow(10, e), sx, strip_width);
            svg << "<line x1=\"" << x << "\" x2=\"" << x << "\" y1=\"" << axis_y << "\" y2=\""
                << axis_y + 4 << "\" stroke=\"#374151\"/><text x=\"" << x << "\" y=\""
                << axis_y + 15 << "\" text-anchor=\"middle\" font-size=\"10\">1e" << e
                << "</text>\n";
        }
        if (cutoff_fraction > 0) {
            const double x = strip_x(cutoff_fraction, sx, strip_width);
            svg << "<line x1=\"" << x << "\" x2=\"" << x << "\" y1=\"" << sy << "\" y2=\""
                << axis_y << "\" stroke=\"#dc2626\" stroke-dasharray=\"3,2\"/>\n";
        }
        svg << "<text x=\"" << sx + strip_width / 2 << "\" y=\"" << axis_y + 29
            << "\" text-anchor=\"middle\" font-size=\"10\">bound fraction (red: cutoff)</text>\n";
        // Potential amplification products (strongest 3'-3' overlaps), only when present.
        double py = axis_y + 50;
        if (!sketches[pool].empty()) {
            svg << "<text x=\"16\" y=\"" << py
                << "\" font-size=\"12\" font-weight=\"bold\">Potential amplification products "
                   "(strongest 3'-3' overlaps; UPPERCASE paired, | base pair)</text>\n";
            py += 18;
        }
        for (const auto& sketch : sketches[pool]) {
            const bool hot = sketch.f_two > cutoff_fraction;
            svg << "<text x=\"16\" y=\"" << py << "\"" << (hot ? " fill=\"#b91c1c\"" : "")
                << ">" << esc(sketch.title) << "</text>\n";
            for (std::size_t line = 0; line < sketch.lines.size(); ++line) {
                svg << "<text x=\"24\" y=\"" << py + 13 * (line + 1)
                    << "\" font-family=\"Courier New, Courier, monospace\" font-size=\"11\" "
                       "xml:space=\"preserve\""
                    << (line >= 3 ? " fill=\"#374151\"" : "") << ">" << esc(sketch.lines[line])
                    << "</text>\n";
            }
            py += kSketchHeight;
        }
        top += block_height(pool, n);
    }
    svg << "</svg>\n";
    svg.close();
    if (!svg) {
        throw std::runtime_error("Failed writing " + path);
    }
    std::cout << "Dimer topology report written to: " << path << "\n";
}
