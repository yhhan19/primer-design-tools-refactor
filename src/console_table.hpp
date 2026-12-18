#pragma once
#include <iomanip>
#include <ostream>
#include <sstream>
#include <string>
#include <vector>

// Console tables in one style (as the final "Solution Primers" table): a dashed rule
// above the header, below the header and after the last row; columns separated by
// two spaces; numbers right-aligned. left[c] = true left-aligns column c (text).
inline void print_table(std::ostream& out, const std::vector<std::vector<std::string>>& rows,
                        const std::vector<bool>& left = {}) {
    if (rows.empty()) {
        return;
    }
    std::vector<std::size_t> widths(rows.front().size(), 0);
    for (const auto& row : rows) {
        for (std::size_t c = 0; c < row.size() && c < widths.size(); ++c) {
            widths[c] = std::max(widths[c], row[c].size());
        }
    }
    std::size_t total = 0;
    for (std::size_t c = 0; c < widths.size(); ++c) {
        total += widths[c] + (c ? 2 : 0);
    }
    const std::string rule(total, '-');
    auto line = [&](const std::vector<std::string>& row) {
        std::ostringstream text;
        for (std::size_t c = 0; c < widths.size(); ++c) {
            const std::string cell = c < row.size() ? row[c] : "";
            const bool l = c < left.size() && left[c];
            text << (c ? "  " : "") << (l ? std::left : std::right)
                 << std::setw(int(widths[c])) << cell;
        }
        std::string s = text.str();
        while (!s.empty() && s.back() == ' ') {
            s.pop_back();
        }
        out << s << '\n';
    };
    out << rule << '\n';
    line(rows.front());
    out << rule << '\n';
    for (std::size_t r = 1; r < rows.size(); ++r) {
        line(rows[r]);
    }
    out << rule << '\n';
}

// All columns right-aligned.
inline void print_aligned_rows(std::ostream& out,
                               const std::vector<std::vector<std::string>>& rows) {
    print_table(out, rows);
}
