#include "utility.hpp"
#include "thal.hpp"
#include "dimer_topology_report.hpp"

#include <chrono>
#include <fstream>
#include <sstream>
#include <tuple>

std::size_t read_fasta(const std::string& file_name, std::vector<std::string>& labels,
                       std::vector<std::string>& data) {
    std::ifstream fin(file_name);
    if (!fin.is_open()) {
        std::cout << "unable to open file " << file_name << std::endl;
        return 1;
    }
    labels.clear();
    data.clear();
    std::string line;
    static const std::string valid = "ATCGNRYSWKMBDHV-";
    while (getline(fin, line)) {
        if (line[0] == '>') {
            labels.push_back(line.substr(1));
            data.push_back("");
        } else {
            for (std::size_t i = 0; i < line.size(); i++) {
                if (line[i] >= 'a' && line[i] <= 'z') {
                    line[i] = line[i] - 32;
                }
            }
            for (char c : line) {
                if (valid.find(c) != std::string::npos) {
                    data[data.size() - 1] += c;
                }
            }
        }
    }
    fin.close();

    return labels.size();
}

void write_fasta(const std::string& filename, const std::vector<std::string>& headers,
                 const std::vector<std::string>& sequences, int line_width) {
    if (headers.size() != sequences.size()) {
        throw std::invalid_argument("Headers and sequences must have the same length");
    }

    std::ofstream file(filename);
    if (!file.is_open()) {
        throw std::runtime_error("Could not open file: " + filename);
    }

    for (size_t i = 0; i < headers.size(); i++) {
        file << ">" << headers[i] << "\n";
        for (size_t j = 0; j < sequences[i].size(); j += line_width) {
            file << sequences[i].substr(j, line_width) << "\n";
        }
    }
}

bool is_ws(char c) {
    return c == '\n' || c == '\r' || c == '\t' || c == ' ';
}

char comp(char c) {
    switch (c) {
    case 'A':
        return 'T';
    case 'T':
        return 'A';
    case 'C':
        return 'G';
    case 'G':
        return 'C';
    case 'a':
        return 't';
    case 't':
        return 'a';
    case 'c':
        return 'g';
    case 'g':
        return 'c';
    default:
        return 'N';
    }
}

bool is_gc(char c) {
    return c == 'G' || c == 'C';
}

std::string revcomp(const std::string& s) {
    std::string rc;
    for (auto it = s.rbegin(); it != s.rend(); ++it) {
        rc.push_back(comp(*it));
    }
    return rc;
}

std::unordered_map<std::string, std::vector<Result>>
group_by_label(const std::vector<Result>& results) {
    std::unordered_map<std::string, std::vector<Result>> grouped;
    grouped.reserve(results.size());

    // label -> set(ref_index already seen)
    std::unordered_map<std::string, std::unordered_set<std::size_t>> seen;
    seen.reserve(results.size());

    for (const auto& r : results) {
        auto& s = seen[r.label];
        if (s.insert(r.ref_index).second) {
            grouped[r.label].push_back(r);
        }
    }

    return grouped;
}

void write_results(const std::string& output_file, const std::vector<Result>& results,
                   const std::vector<std::string>& labels) {
    std::ofstream out(output_file);
    if (!out) {
        throw std::runtime_error("Cannot open file: " + output_file);
    }

    auto grouped = group_by_label(results);

    std::size_t count = 0;

    for (const auto& label : labels) {
        auto it = grouped.find(label);
        if (it == grouped.end()) {
            continue;
        }

        auto& vec = it->second;

        std::sort(vec.begin(), vec.end(), [](const Result& a, const Result& b) {
            if (a.flag != b.flag) {
                return a.flag < b.flag;
            }
            if (a.dg != b.dg) {
                return a.dg < b.dg;
            }
            return a.ref_index < b.ref_index;
        });

        out << ">" << label << "\n";

        for (const auto& r : vec) {
            out << r.data << '\t' << r.ref_seq << '\t' << r.ref_label << '\t' << r.ref_index << '\t'
                << r.flag << '\t' << r.dg << '\n';
            count++;
        }
        out << "\n";
    }

    // std::cout << "Output saved in  : " << output_file    << "\n";
}

std::vector<risk_t> random_risk(std::size_t size) {
    std::vector<risk_t> input;
    for (std::size_t i = 0; i < size; i++) {
        input.push_back(4 * random_unit());
    }
    return input;
}

namespace {
std::mt19937_64& random_engine() {
    static std::mt19937_64 engine; // Default seed until seed_random() is called.
    return engine;
}
} // namespace

void seed_random(std::uint64_t seed) {
    random_engine().seed(seed);
}

std::uint64_t random_u64() {
    return random_engine()();
}

std::size_t random_between(std::size_t min, std::size_t max) {
    if (max < min) {
        throw std::invalid_argument("random_between requires min <= max");
    }
    const std::uint64_t span = std::uint64_t(max - min) + 1; // Wraps to 0 for the full range.
    if (span == 0) {
        return min + random_u64();
    }
    // Rejection sampling removes modulo bias: reject the 2^64 mod span lowest draws.
    const std::uint64_t reject_below = (0 - span) % span;
    std::uint64_t draw;
    do {
        draw = random_u64();
    } while (draw < reject_below);
    return min + draw % span;
}

double random_unit() {
    return (random_u64() >> 11) * 0x1.0p-53;
}

key_t to_key(index_t f, index_t r, index_t f_, index_t r_) {
    return (key_t)f + ((key_t)r << 16) + ((key_t)f_ << 32) + ((key_t)r_ << 48);
}

key_t to_key_2(index_t r, index_t r_) {
    return (static_cast<key_t>(r) << 32) | r_;
}

void to_index(key_t k, index_t& f, index_t& r, index_t& f_, index_t& r_) {
    f = k & 0xffff;
    r = (k >> 16) & 0xffff;
    f_ = (k >> 32) & 0xffff;
    r_ = (k >> 48) & 0xffff;
}

void to_index_2(key_t k, index_t& r, index_t& r_) {
    r = static_cast<index_t>(k >> 32);
    r_ = static_cast<index_t>(k);
}

std::size_t read_rate(std::string filename, std::vector<risk_t>& input) {
    std::ifstream fin(filename);
    if (!fin.is_open()) {
        std::cout << "file not open" << std::endl;
        return -1;
    }
    input.clear();
    std::string line;
    while (std::getline(fin, line)) {
        std::stringstream ss(line);
        risk_t rate;
        ss >> rate >> rate;
        input.push_back(rate);
    }
    fin.close();
    return 0;
}

std::size_t read_rate_2(std::string filename, std::vector<risk_t>& input, std::string& ref) {
    std::ifstream fin(filename);
    if (!fin.is_open()) {
        std::cout << "file not open" << std::endl;
        return -1;
    }
    input.clear();
    std::string line;
    std::vector<std::pair<index_t, risk_t>> temp;
    index_t max = 0;
    std::getline(fin, line);
    while (std::getline(fin, line)) {
        std::stringstream ss(line);
        index_t i;
        risk_t rate;
        char comma, nc;
        ss >> i >> comma >> nc >> comma >> rate >> comma >> rate >> comma >> rate >> comma >>
            rate >> comma >> rate;
        temp.push_back(std::make_pair(i, rate));
        ref += nc;
        max = std::max(max, i);
    }
    for (index_t i = 0; i < max; i++) {
        input.push_back(0);
    }
    for (auto elem : temp) {
        input[elem.first] = elem.second;
    }
    fin.close();
    return 0;
}

std::size_t read_rate_ref(std::string filename, std::vector<risk_t>& input, std::string& ref) {
    std::ifstream fin(filename);
    if (!fin.is_open()) {
        std::cout << "file not open" << std::endl;
        return 1;
    }
    input.clear();
    std::string line;
    std::vector<std::pair<index_t, risk_t>> temp;
    index_t max = 0;
    std::getline(fin, line);
    while (std::getline(fin, line)) {
        std::stringstream ss(line);
        index_t i;
        risk_t rate;
        char comma, nc;
        ss >> i >> comma >> nc >> comma >> rate;
        temp.push_back(std::make_pair(i, rate));
        ref += nc;
        max = std::max(max, i);
    }
    for (index_t i = 0; i < max; i++) {
        input.push_back(0);
    }
    for (auto elem : temp) {
        input[elem.first] = elem.second;
    }
    fin.close();
    return 0;
}

std::string display_PDR(std::vector<index_t> PDR) {
    std::string PDRs = "";
    for (index_t i = 0; i < PDR.size(); i++) {
        PDRs += std::to_string(PDR[i]) + " ";
    }
    return PDRs;
}

void char_freq(const std::string& seq) {
    std::map<char, int> freq;
    for (char c : seq) {
        freq[c]++;
    }
    for (const auto& [c, count] : freq) {
        std::cout << "'" << c << "' (ASCII " << (int)c << "): " << count << " ("
                  << 100.0 * count / seq.size() << "%)\n";
    }
}

std::string msa_consensus(const std::vector<std::string>& msa) {
    char gap = '-';
    if (msa.empty()) {
        return {};
    }

    const std::size_t width = msa[0].size();
    for (const auto& seq : msa) {
        if (seq.size() != width) {
            throw std::invalid_argument("msa_consensus: sequences differ in length");
        }
    }

    std::string consensus;
    consensus.reserve(width);

    for (std::size_t col = 0; col < width; ++col) {
        std::array<int, ALPHABET_SIZE> freq{};
        int gap_count = 0;
        int total = 0;

        for (const auto& seq : msa) {
            unsigned char c = static_cast<unsigned char>(seq[col]);
            if (seq[col] == gap) {
                ++gap_count;
            } else {
                ++freq[c];
                ++total;
            }
        }

        if (total == 0) {
            consensus += gap;
            continue;
        }

        char best = gap;
        int best_f = gap_count;

        for (int i = 0; i < 128; ++i) {
            if (best == gap || freq[i] > best_f) {
                best_f = freq[i];
                best = static_cast<char>(i);
            }
        }

        consensus += best;
    }

    return consensus;
}

void display_primer_output(const PrimerOutput& out) {

    std::cout << out.pairs.size() << "\t" << out.left_oligos.size() << "\t"
              << out.right_oligos.size() << "\n";

    return;
    auto print_oligo = [](const Oligo& o, const std::string& label) {
        std::cout << "  " << label << "  seq=" << o.seq << "  start=" << o.start
                  << "  len=" << o.length << "  Tm=" << std::fixed << std::setprecision(2) << o.tm
                  << "  GC=" << std::fixed << std::setprecision(2) << o.gc << "\n";
    };

    std::cout << "=== Pairs (" << out.pairs.size() << ") ===\n";
    for (std::size_t i = 0; i < out.pairs.size(); i++) {
        const PrimerResult& p = out.pairs[i];
        std::cout << "Pair " << i << "  product=" << p.product_size << "\n";
        print_oligo(p.left, "L");
        print_oligo(p.right, "R");
    }

    std::cout << "\n=== Left oligos (" << out.left_oligos.size() << ") ===\n";
    for (std::size_t i = 0; i < out.left_oligos.size(); i++) {
        std::cout << "[" << i << "]";
        print_oligo(out.left_oligos[i], "");
    }

    std::cout << "\n=== Right oligos (" << out.right_oligos.size() << ") ===\n";
    for (std::size_t i = 0; i < out.right_oligos.size(); i++) {
        std::cout << "[" << i << "]";
        print_oligo(out.right_oligos[i], "");
    }
}

void convert(const std::vector<PrimerOutput>& primer_outputs, std::vector<std::string>& labels,
             std::vector<std::string>& sequences) {

    labels.clear();
    sequences.clear();

    for (size_t i = 0; i < primer_outputs.size(); ++i) {
        const auto& output = primer_outputs[i];

        // Extract primer pairs
        for (size_t j = 0; !output.pairs_required && j < output.pairs.size(); ++j) {
            // Forward primer
            labels.push_back("OUT" + std::to_string(i) + "_P" + std::to_string(j) + "_F");
            sequences.push_back(output.pairs[j].left.seq);

            // Reverse primer
            labels.push_back("OUT" + std::to_string(i) + "_P" + std::to_string(j) + "_R");
            sequences.push_back(output.pairs[j].right.seq);
        }

        // Extract standalone left oligos
        for (size_t j = 0; j < output.left_oligos.size(); ++j) {
            labels.push_back("OUT" + std::to_string(i) + "_L" + std::to_string(j));
            sequences.push_back(output.left_oligos[j].seq);
        }

        // Extract standalone right oligos
        for (size_t j = 0; j < output.right_oligos.size(); ++j) {
            labels.push_back("OUT" + std::to_string(i) + "_R" + std::to_string(j));
            sequences.push_back(output.right_oligos[j].seq);
        }
    }
}

Oligo extract_oligo(const primer_rec& p, const char* sequence, bool is_right) {
    Oligo o;
    o.length = p.length;
    o.tm = p.temp;
    o.gc = p.gc_content;
    o.start = is_right ? p.start - p.length + 1 : p.start;
    o.seq = std::string(sequence + o.start, p.length);
    return o;
}

PrimerOutput extract_all(const p3retval* retval, const seq_args* sa) {
    PrimerOutput out;

    out.pairs.reserve(retval->best_pairs.num_pairs);
    for (int i = 0; i < retval->best_pairs.num_pairs; i++) {
        const primer_pair& pp = retval->best_pairs.pairs[i];
        PrimerResult r;
        r.left = extract_oligo(*pp.left, sa->sequence, false);
        r.right = extract_oligo(*pp.right, sa->sequence, true);
        r.product_size = pp.product_size;
        out.pairs.push_back(r);
    }

    out.left_oligos.reserve(retval->fwd.num_elem);
    for (int i = 0; i < retval->fwd.num_elem; i++) {
        out.left_oligos.push_back(extract_oligo(retval->fwd.oligo[i], sa->sequence, false));
    }

    out.right_oligos.reserve(retval->rev.num_elem);
    for (int i = 0; i < retval->rev.num_elem; i++) {
        out.right_oligos.push_back(extract_oligo(retval->rev.oligo[i], sa->sequence, true));
    }

    return out;
}

RemovalSets computeRemoval(const std::vector<const Result*>& output_results, double threshold,
                           std::size_t num_return) {
    RemovalSets rs;
    rs.num_return = num_return;
    for (const auto* result : output_results) {
        if (result->dg > threshold) {
            continue;
        }
        const std::string& label = result->label;
        if (label.find("_P") != std::string::npos) {
            size_t p_pos = label.find("_P"), f_pos = label.find("_F"), r_pos = label.find("_R");
            if (p_pos != std::string::npos &&
                (f_pos != std::string::npos || r_pos != std::string::npos)) {
                try {
                    int pair_idx = std::stoi(label.substr(
                        p_pos + 2, (f_pos != std::string::npos ? f_pos : r_pos) - p_pos - 2));
                    if (f_pos != std::string::npos) {
                        rs.remove_pair_F.insert(pair_idx);
                    } else {
                        rs.remove_pair_R.insert(pair_idx);
                    }
                } catch (...) {
                }
            }
        } else if (label.find("_L") != std::string::npos) {
            try {
                rs.remove_left.insert(std::stoi(label.substr(label.find("_L") + 2)));
            } catch (...) {
            }
        } else if (label.find("_R") != std::string::npos) {
            try {
                rs.remove_right.insert(std::stoi(label.substr(label.find("_R") + 2)));
            } catch (...) {
            }
        }
    }
    return rs;
}

std::vector<PrimerOutput> filterByDG_relax(const std::vector<Result>& results, double dg_threshold,
                                           const std::vector<PrimerOutput>& original_primers,
                                           std::size_t num_return) {

    const double RELAX_STEP = 500;
    const int MAX_RELAX_STEPS = 10;

    // Group ALL results by output index (not just those meeting threshold)
    std::unordered_map<int, std::vector<const Result*>> results_by_output;
    for (const auto& result : results) {
        if (result.label.length() >= 3 && result.label.substr(0, 3) == "OUT") {
            size_t pos = result.label.find('_');
            if (pos != std::string::npos) {
                try {
                    int output_idx = std::stoi(result.label.substr(3, pos - 3));
                    if (output_idx >= 0 && output_idx < static_cast<int>(original_primers.size())) {
                        results_by_output[output_idx].push_back(&result);
                    }
                } catch (...) {
                }
            }
        }
    }

    // Count total to remove at the global threshold (for header line)
    size_t total_to_remove = 0;
    for (const auto& result : results) {
        if (result.dg <= dg_threshold) {
            total_to_remove++;
        }
    }

    std::cout << "Total primers to remove: " << total_to_remove << "/" << results.size()
              << " (dG <= " << dg_threshold << ")" << std::endl;

    std::vector<PrimerOutput> filtered_outputs(original_primers.size());

    // Collect worst-dG per unique primer for reporting tables
    std::map<std::tuple<int, std::string, int>, const Result*> worst_pairs;
    std::map<std::tuple<int, std::string, int>, const Result*> worst_standalone;

    // Per-output effective thresholds (may differ from global if relaxed)
    std::vector<double> effective_threshold(original_primers.size(), dg_threshold);

    struct OutputSummary {
        size_t original_pairs, original_left, original_right;
        size_t final_pairs, final_left, final_right;
        bool has_removal;
        bool was_relaxed;
    };

    std::vector<OutputSummary> output_summaries;
    size_t total_pairs_kept = 0, total_left_kept = 0, total_right_kept = 0;

    for (size_t output_idx = 0; output_idx < original_primers.size(); ++output_idx) {
        const auto& original = original_primers[output_idx];
        PrimerOutput filtered_output;

        OutputSummary summary;
        summary.original_pairs = original.pairs.size();
        summary.original_left = original.left_oligos.size();
        summary.original_right = original.right_oligos.size();
        summary.has_removal = false;
        summary.was_relaxed = false;

        auto& output_results = results_by_output[output_idx]; // empty vec if not in map

        double local_threshold = dg_threshold;
        RemovalSets rs = computeRemoval(output_results, local_threshold, num_return);

        if (rs.all_removed(original)) {
            for (int step = 1; step <= MAX_RELAX_STEPS; ++step) {
                local_threshold -= RELAX_STEP;
                rs = computeRemoval(output_results, local_threshold, num_return);
                if (!rs.all_removed(original)) {
                    std::cout << "[PDR " << output_idx << "] threshold relaxed " << dg_threshold
                              << " -> " << local_threshold << " kcal/mol\n";
                    effective_threshold[output_idx] = local_threshold;
                    summary.was_relaxed = true;
                    break;
                }
            }
            if (rs.all_removed(original)) {
                std::cerr << "[PDR " << output_idx
                          << "] WARNING: still empty after max relaxation ("
                          << (dg_threshold - MAX_RELAX_STEPS * RELAX_STEP) << " kcal/mol)\n";
            }
        }

        summary.has_removal = (!rs.remove_pair_F.empty() || !rs.remove_pair_R.empty() ||
                               !rs.remove_left.empty() || !rs.remove_right.empty());

        // Collect worst-dG entries for reporting tables (at effective threshold)
        for (const auto* result : output_results) {
            if (result->dg > local_threshold) {
                continue;
            }
            const std::string& label = result->label;

            if (label.find("_P") != std::string::npos) {
                size_t p_pos = label.find("_P"), f_pos = label.find("_F"), r_pos = label.find("_R");
                if (p_pos != std::string::npos &&
                    (f_pos != std::string::npos || r_pos != std::string::npos)) {
                    try {
                        int pair_idx = std::stoi(label.substr(
                            p_pos + 2, (f_pos != std::string::npos ? f_pos : r_pos) - p_pos - 2));
                        std::string direction = (f_pos != std::string::npos) ? "F" : "R";
                        auto key = std::make_tuple((int)output_idx,
                                                   "P" + std::to_string(pair_idx) + "_" + direction,
                                                   pair_idx);
                        if (!worst_pairs.count(key) || result->dg < worst_pairs[key]->dg) {
                            worst_pairs[key] = result;
                        }
                    } catch (...) {
                    }
                }
            } else if (label.find("_L") != std::string::npos ||
                       label.find("_R") != std::string::npos) {
                char type = (label.find("_L") != std::string::npos) ? 'L' : 'R';
                size_t type_pos = label.find(std::string("_") + type);
                try {
                    int idx = std::stoi(label.substr(type_pos + 2));
                    auto key = std::make_tuple((int)output_idx, std::string(1, type), idx);
                    if (!worst_standalone.count(key) || result->dg < worst_standalone[key]->dg) {
                        worst_standalone[key] = result;
                    }
                } catch (...) {
                }
            }
        }

        // Apply filtering
        summary.final_pairs = 0;
        for (size_t i = 0; i < original.pairs.size(); ++i) {
            if (!rs.remove_pair_F.count(i) && !rs.remove_pair_R.count(i)) {
                filtered_output.pairs.push_back(original.pairs[i]);
                summary.final_pairs++;
            }
        }

        summary.final_left = 0;
        for (size_t i = 0; i < original.left_oligos.size(); ++i) {
            if (!rs.remove_left.count(i)) {
                filtered_output.left_oligos.push_back(original.left_oligos[i]);
                summary.final_left++;
            }
        }

        summary.final_right = 0;
        for (size_t i = 0; i < original.right_oligos.size(); ++i) {
            if (!rs.remove_right.count(i)) {
                filtered_output.right_oligos.push_back(original.right_oligos[i]);
                summary.final_right++;
            }
        }

        filtered_output.pairs_required = original.pairs_required;
        filtered_output.segment_id = original.segment_id;
        filtered_output.pdr_left = original.pdr_left;
        filtered_output.pdr_right = original.pdr_right;
        if (filtered_output.pairs_required) {
            retain_surviving_pairs(filtered_output);
            if (filtered_output.pairs.empty()) {
                throw std::runtime_error(
                    "Off-target filtering left no valid candidate pair for output " +
                    std::to_string(output_idx));
            }
            summary.final_pairs = filtered_output.pairs.size();
        }
        total_pairs_kept += summary.final_pairs;
        total_left_kept += summary.final_left;
        total_right_kept += summary.final_right;

        output_summaries.push_back(summary);
        filtered_outputs[output_idx] = std::move(filtered_output);
    }

    // TABLE A1: Filtered Primer Pairs
    if (!worst_pairs.empty()) {
        /*
        std::cout << "\nFiltered Primer Pairs" << std::endl;
        std::cout << std::string(73, '-') << std::endl;
        std::cout << std::setw(8)  << "PDR pair"
                  << std::setw(8)  << "Index"
                  << std::setw(10) << "Direction"
                  << std::setw(12) << "dG"
                  << std::setw(35) << "Sequence"
                  << std::endl;
        std::cout << std::string(73, '-') << std::endl;
        */

        std::vector<std::pair<std::tuple<int, std::string, int>, const Result*>> sorted_pairs(
            worst_pairs.begin(), worst_pairs.end());
        std::sort(sorted_pairs.begin(), sorted_pairs.end(), [](const auto& a, const auto& b) {
            if (std::get<0>(a.first) != std::get<0>(b.first)) {
                return std::get<0>(a.first) < std::get<0>(b.first);
            }
            if (std::get<2>(a.first) != std::get<2>(b.first)) {
                return std::get<2>(a.first) < std::get<2>(b.first);
            }
            return std::get<1>(a.first) < std::get<1>(b.first);
        });

        for (const auto& [key, result] : sorted_pairs) {
            int output_idx = std::get<0>(key);
            int pair_idx = std::get<2>(key);
            std::string type_dir = std::get<1>(key);
            std::string direction = type_dir.substr(type_dir.length() - 1);
            std::string display_seq = result->data;
            if (display_seq.length() > 30) {
                display_seq = display_seq.substr(0, 27) + "...";
            }
            /*
            std::cout << std::setw(8)  << output_idx
                      << std::setw(8)  << pair_idx
                      << std::setw(10) << direction
                      << std::setw(12) << std::fixed << std::setprecision(1) << result->dg
                      << std::setw(35) << display_seq
                      << std::endl;
            */
        }
        // std::cout << std::string(73, '-') << std::endl;
    }

    // TABLE A2: Filtered Standalone Primers
    if (!worst_standalone.empty()) {
        /*
        std::cout << "\nFiltered Oligos" << std::endl;
        std::cout << std::string(73, '-') << std::endl;
        std::cout << std::setw(8)  << "PDR pair"
                  << std::setw(8)  << "Index"
                  << std::setw(10) << "Type"
                  << std::setw(12) << "dG"
                  << std::setw(35) << "Sequence"
                  << std::endl;
        std::cout << std::string(73, '-') << std::endl;
        */

        std::vector<std::pair<std::tuple<int, std::string, int>, const Result*>> sorted_standalone(
            worst_standalone.begin(), worst_standalone.end());
        std::sort(sorted_standalone.begin(), sorted_standalone.end(),
                  [](const auto& a, const auto& b) {
                      if (std::get<0>(a.first) != std::get<0>(b.first)) {
                          return std::get<0>(a.first) < std::get<0>(b.first);
                      }
                      if (std::get<1>(a.first) != std::get<1>(b.first)) {
                          return std::get<1>(a.first) < std::get<1>(b.first);
                      }
                      return std::get<2>(a.first) < std::get<2>(b.first);
                  });

        for (const auto& [key, result] : sorted_standalone) {
            int output_idx = std::get<0>(key);
            std::string type = std::get<1>(key);
            int idx = std::get<2>(key);
            std::string display_seq = result->data;
            if (display_seq.length() > 30) {
                display_seq = display_seq.substr(0, 27) + "...";
            }
            /*
            std::cout << std::setw(8)  << output_idx
                      << std::setw(8)  << idx
                      << std::setw(10) << type
                      << std::setw(12) << std::fixed << std::setprecision(1) << result->dg
                      << std::setw(35) << display_seq
                      << std::endl;
            */
        }
        // std::cout << std::string(73, '-') << std::endl;
    }

    // TABLE B: Summary
    std::cout << "\nSummary" << std::endl;
    std::cout << std::string(80, '-') << std::endl;
    std::cout << std::setw(8) << "PDR pair" << std::setw(18) << "Original (P/L/R)" << std::setw(18)
              << "Removed (P/L/R)" << std::setw(18) << "Final (P/L/R)" << std::setw(18)
              << "Threshold" << std::endl;
    std::cout << std::string(80, '-') << std::endl;

    size_t total_original = 0;
    for (size_t i = 0; i < output_summaries.size(); ++i) {
        const auto& summary = output_summaries[i];
        total_original += summary.original_pairs + summary.original_left + summary.original_right;

        std::string original_str = std::to_string(summary.original_pairs) + "/" +
                                   std::to_string(summary.original_left) + "/" +
                                   std::to_string(summary.original_right);
        std::string final_str = std::to_string(summary.final_pairs) + "/" +
                                std::to_string(summary.final_left) + "/" +
                                std::to_string(summary.final_right);
        std::string removed_str = std::to_string(summary.original_pairs - summary.final_pairs) +
                                  "/" + std::to_string(summary.original_left - summary.final_left) +
                                  "/" +
                                  std::to_string(summary.original_right - summary.final_right);
        std::string thresh_str = std::to_string(effective_threshold[i]);
        if (summary.was_relaxed) {
            thresh_str += "*";
        } else {
            thresh_str += " ";
        }

        std::cout << std::setw(8) << i << std::setw(18) << original_str << std::setw(18)
                  << removed_str << std::setw(18) << final_str << std::setw(18) << thresh_str
                  << std::endl;
    }

    size_t total_final = total_pairs_kept + total_left_kept + total_right_kept,
           total_remove = total_original - total_final;

    std::cout << std::string(80, '-') << std::endl;
    std::cout << std::setw(8) << "TOTAL" << std::setw(18) << std::to_string(total_original)
              << std::setw(18) << std::to_string(total_remove) << std::setw(18)
              << std::to_string(total_final) << std::setw(18) << "" << std::endl;
    std::cout << std::string(80, '-') << std::endl;
    std::cout << "* threshold auto-relaxed to preserve at least one oligo per type" << std::endl;

    return filtered_outputs;
}

void print_solution(const std::vector<PrimerResult>& solution) {
    const int W_IDX = 6;
    const int W_POOL = 6;
    const int W_SEG = 6;
    const int W_PDR = 16;
    const int W_SEQ = 28;
    const int W_TM = 7;
    const int W_GC = 7;
    const int W_SIZE = 7;
    const int TOTAL = W_IDX + W_POOL + W_SEG + W_PDR + W_SEQ * 2 + W_TM * 2 + W_GC * 2 + W_SIZE + 2;

    std::cout << "\nSolution Primers\n"
              << std::string(TOTAL, '-') << "\n"
              << std::right << std::setw(W_IDX) << "idx" << std::setw(W_POOL) << "pool"
              << std::setw(W_SEG) << "seg" << std::setw(W_PDR) << "PDR" << std::setw(W_SEQ)
              << "left seq" << std::setw(W_TM) << "Tm" << std::setw(W_GC) << "GC%"
              << std::setw(W_SEQ) << "right seq" << std::setw(W_TM) << "Tm" << std::setw(W_GC)
              << "GC%" << std::setw(W_SIZE) << "size"
              << "\n"
              << std::string(TOTAL, '-') << "\n";

    auto trunc = [](const std::string& s, int w) {
        return (int)s.size() <= w ? s : s.substr(0, w - 2) + "..";
    };

    for (std::size_t i = 0; i < solution.size(); i++) {
        const PrimerResult& r = solution[i];
        std::string pdr_str =
            "[" + std::to_string(r.pdr_left) + ", " + std::to_string(r.pdr_right) + "]";

        std::cout << std::right << std::setw(W_IDX) << i << std::setw(W_POOL) << r.pool
                  << std::setw(W_SEG) << r.segment_id << std::setw(W_PDR) << trunc(pdr_str, W_PDR)
                  << std::setw(W_SEQ) << trunc(r.left.seq, W_SEQ) << std::setw(W_TM) << std::fixed
                  << std::setprecision(1) << r.left.tm << std::setw(W_GC) << std::fixed
                  << std::setprecision(1) << r.left.gc << std::setw(W_SEQ)
                  << trunc(r.right.seq, W_SEQ) << std::setw(W_TM) << std::fixed
                  << std::setprecision(1) << r.right.tm << std::setw(W_GC) << std::fixed
                  << std::setprecision(1) << r.right.gc << std::setw(W_SIZE) << r.product_size
                  << "\n";
    }

    std::cout << std::string(TOTAL, '-') << "\n\n";
}

struct PoolDimerSummary {
    std::size_t amplicons = 0, affected_amplicons = 0, bad_pairs = 0;
    std::size_t affected_primers = 0;
    double severity = 0;
    double cutoff = 0;
    // Selection tie-break terms of the final panel (see pool_selection_tooltip).
    double load = 0, forbidden = 0;
    double binding_min = 1, binding_sum = 0;
    std::size_t binding_count = 0;
};

static std::map<std::size_t, PoolDimerSummary>
summarize_dimers(const std::vector<PrimerResult>& solution) {
    std::map<std::size_t, PoolDimerSummary> pools;
    for (const auto& pair : solution) {
        if (!pair.left.dimer_risk.cutoff || !pair.right.dimer_risk.cutoff) {
            continue;
        }
        auto& pool = pools[pair.pool];
        ++pool.amplicons;
        pool.affected_amplicons +=
            !pair.left.dimer_risk.partners.empty() || !pair.right.dimer_risk.partners.empty();
        pool.cutoff = *pair.left.dimer_risk.cutoff;
        if (pair.msa.sequence_count) {
            pool.binding_min = std::min(pool.binding_min, pair.msa.joint_bound_fraction);
            pool.binding_sum += pair.msa.joint_bound_fraction;
            ++pool.binding_count;
        }
        for (const auto* primer : {&pair.left, &pair.right}) {
            pool.load += primer->dimer_risk.load_share;
            pool.forbidden += primer->dimer_risk.forbidden_share;
            pool.affected_primers += !primer->dimer_risk.partners.empty();
            for (const auto& partner : primer->dimer_risk.partners) {
                // A self-dimer is listed once; count it twice to survive the halving below.
                const std::size_t times = partner.self ? 2 : 1;
                pool.bad_pairs += times;
                pool.severity += times * (*primer->dimer_risk.cutoff - partner.dg);
            }
        }
    }
    for (auto& entry : pools) {
        entry.second.bad_pairs /= 2;
        entry.second.severity /= 2; // Each pair appears at both primer endpoints.
    }
    return pools;
}

// Hover text for a pool: the final panel's values of each min-affected-primers term,
// in comparison order. Plain text; the writers escape it.
static std::string pool_selection_tooltip(const PoolDimerSummary& pool) {
    std::ostringstream text;
    text << "Selection order (min-affected-primers), final panel:"
         << "\n1. forbidden 3' matches: " << std::llround(pool.forbidden)
         << "\n2. primers past the dimer cutoff: " << pool.affected_primers << "/" << 2 * pool.amplicons
         << "\n3. dimer-load band: " << dimer_load_band(pool.load) << " (load "
         << std::scientific << std::setprecision(2) << pool.load << std::defaultfloat
         << " = sum of bound fractions, self-dimers included; band = floor(log10 load / "
         << kDimerLoadBandDecades << "))";
    if (pool.binding_count) {
        text << std::fixed << std::setprecision(3)
             << "\n4. pair binding, min: " << pool.binding_min
             << "\n5. pair binding, mean: " << pool.binding_sum / pool.binding_count;
    } else {
        text << "\n4-5. pair binding: not evaluated";
    }
    return text.str();
}

static std::map<std::size_t, std::string>
pool_selection_tooltips(const std::vector<PrimerResult>& solution) {
    std::map<std::size_t, std::string> tips;
    for (const auto& [pool, summary] : summarize_dimers(solution)) {
        tips[pool] = pool_selection_tooltip(summary);
    }
    return tips;
}

void annotate_solution_dimers(const std::vector<SegmentContext>& segments,
                              std::vector<PrimerResult>& solution, double cutoff, double min_c,
                              double max_c, const std::string& output_prefix) {
    if (!std::isfinite(cutoff)) {
        throw std::invalid_argument("Dimer annotation cutoff must be finite");
    }
    Thal::validate_dimer_range(min_c, max_c);
    std::vector<std::size_t> order(solution.size());
    std::iota(order.begin(), order.end(), 0);
    std::sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) {
        const auto& first = solution[a];
        const auto& second = solution[b];
        if (first.segment_id != second.segment_id) {
            return first.segment_id < second.segment_id;
        }
        return std::min(first.left.start, first.right.start) <
               std::min(second.left.start, second.right.start);
    });

    struct FinalPrimer {
        Oligo* oligo;
        std::string name;
        std::string sequence;
        std::size_t pool;
    };

    std::vector<FinalPrimer> primers(solution.size() * 2);
    std::map<std::size_t, std::size_t> segment_counts;
    for (const auto index : order) {
        auto& result = solution[index];
        const auto prefix = segments.at(result.segment_id).name + "_" +
                            std::to_string(++segment_counts[result.segment_id]);
        result.left.dimer_risk = {cutoff, {}};
        result.right.dimer_risk = {cutoff, {}};
        primers[2 * index] = {&result.left, prefix + "_LEFT_1", result.left.seq, result.pool};
        primers[2 * index + 1] = {&result.right, prefix + "_RIGHT_1", revcomp(result.right.seq),
                                  result.pool};
    }

    const auto path = output_prefix + ".bad-dimers.tsv";
    std::ofstream report(path);
    if (!report) {
        throw std::runtime_error("Cannot write " + path);
    }
    report << "pool\tprimer_a\tprimer_b\tdg_cal_per_mol\tcutoff_cal_per_mol"
           << "\ttemp_min_c\ttemp_max_c\n"
           << std::setprecision(std::numeric_limits<double>::max_digits10);
    // j == i is the primer's self-dimer, scored like a pair (as in the selection graph).
    const double load_conc_nM = Thal::dna_conc_nM();
    for (std::size_t i = 0; i < primers.size(); ++i) {
        for (std::size_t j = i; j < primers.size(); ++j) {
            auto& a = primers[i];
            auto& b = primers[j];
            if (a.pool != b.pool) {
                continue;
            }
            const double dg = Thal::compute_dimer_worst_dg(a.sequence, b.sequence, min_c, max_c);
            if (!std::isfinite(dg)) {
                throw std::runtime_error("Non-finite selected primer dimer score");
            }
            {
                const double f = dimer_bound_fraction(dg, min_c, load_conc_nM, false);
                const double forbidden = dg <= kForbiddenDimerDg / 2 ? 1.0 : 0.0;
                const double share = i == j ? 1.0 : 0.5;
                for (auto* end : {&a, &b}) {
                    end->oligo->dimer_risk.load_share += share * f;
                    end->oligo->dimer_risk.forbidden_share += share * forbidden;
                    if (i == j) {
                        break;
                    }
                }
            }
            for (auto endpoints : {std::make_pair(&a, &b), std::make_pair(&b, &a)}) {
                auto& risk = endpoints.first->oligo->dimer_risk;
                if (!risk.worst_dg || dg < *risk.worst_dg) {
                    risk.worst_dg = dg;
                    risk.worst_partner = endpoints.second->name;
                }
            }
            if (dg >= cutoff) {
                continue;
            }
            if (i == j) {
                a.oligo->dimer_risk.partners.push_back({a.name, dg, true});
            } else {
                a.oligo->dimer_risk.partners.push_back({b.name, dg});
                b.oligo->dimer_risk.partners.push_back({a.name, dg});
            }
            report << a.pool << '\t' << a.name << '\t' << b.name << '\t' << dg << '\t' << cutoff
                   << '\t' << min_c << '\t' << max_c << '\n';
        }
    }
    const double conc_nM = Thal::dna_conc_nM();
    for (auto& primer : primers) {
        auto& risk = primer.oligo->dimer_risk;
        risk.cutoff_fraction = dimer_bound_fraction(cutoff, min_c, conc_nM, false);
        if (risk.worst_dg) {
            risk.worst_fraction = dimer_bound_fraction(*risk.worst_dg, min_c, conc_nM, false);
        }
        std::sort(primer.oligo->dimer_risk.partners.begin(),
                  primer.oligo->dimer_risk.partners.end(),
                  [](const DimerPartner& a, const DimerPartner& b) { return a.dg < b.dg; });
    }
    report.close();
    if (!report) {
        throw std::runtime_error("Failed writing " + path);
    }
    std::cout << "Selected below-cutoff dimer pairs written to: " << path << "\n";
    const auto summary_path = output_prefix + ".dimer-summary.tsv";
    std::ofstream summary(summary_path);
    if (!summary) {
        throw std::runtime_error("Cannot write " + summary_path);
    }
    summary << "pool\taffected_amplicons\tamplicons\taffected_amplicon_percent"
            << "\tseverity_cal_per_mol\tbelow_cutoff_pairs\tcutoff_cal_per_mol"
            << "\taffected_primers\tprimers\taffected_primer_percent\n"
            << std::setprecision(std::numeric_limits<double>::max_digits10);
    for (const auto& entry : summarize_dimers(solution)) {
        const auto& pool = entry.second;
        summary << entry.first << '\t' << pool.affected_amplicons << '\t' << pool.amplicons << '\t'
                << 100.0 * pool.affected_amplicons / pool.amplicons << '\t' << pool.severity << '\t'
                << pool.bad_pairs << '\t' << pool.cutoff << '\t' << pool.affected_primers << '\t'
                << 2 * pool.amplicons << '\t'
                << 100.0 * pool.affected_primers / (2 * pool.amplicons) << '\n';
    }
    summary.close();
    if (!summary) {
        throw std::runtime_error("Failed writing " + summary_path);
    }
    std::cout << "Dimer impact summary written to: " << summary_path << "\n";

    // Hard 3' rules: report any forbidden pair the selection could not avoid.
    const auto& rules = Thal::dimer_topology();
    if (rules.forbid_perfect_3prime || rules.forbid_mismatch_window) {
        std::size_t violations = 0;
        for (std::size_t i = 0; i < primers.size(); ++i) {
            for (std::size_t j = i; j < primers.size(); ++j) {
                if (primers[i].pool != primers[j].pool) {
                    continue;
                }
                const auto reason =
                    Thal::dimer_forbidden_reason(primers[i].sequence, primers[j].sequence);
                if (!reason.empty()) {
                    ++violations;
                    std::cerr << "Warning: forbidden 3' match in final panel (no alternative "
                                 "found): pool "
                              << primers[i].pool << ' ' << primers[i].name << " x "
                              << primers[j].name << ": " << reason << "\n";
                }
            }
        }
        std::cout << "Forbidden 3' matches in final panel (" << output_prefix
                  << "): " << violations << "\n";
    }

    std::vector<DimerReportPrimer> report_primers;
    for (const auto& primer : primers) {
        report_primers.push_back({primer.name, primer.sequence, primer.pool});
    }
    write_dimer_topology_svg(output_prefix, report_primers, cutoff, min_c, max_c,
                             pool_selection_tooltips(solution));
}

void save_solution(std::vector<SegmentContext>& seg, std::vector<PrimerResult>& solution,
                   const std::string& filename) {
    std::ofstream out(filename);
    if (!out) {
        std::cerr << "Error: could not open output file: " << filename << "\n";
        return;
    }

    // Sort by segment_id, then by the earliest start in the pair
    std::vector<PrimerResult> sorted = solution;
    std::sort(sorted.begin(), sorted.end(), [](const PrimerResult& a, const PrimerResult& b) {
        if (a.segment_id != b.segment_id) {
            return a.segment_id < b.segment_id;
        }
        std::size_t a_min = std::min(a.left.start, a.right.start);
        std::size_t b_min = std::min(b.left.start, b.right.start);
        return a_min < b_min;
    });

    // Flatten into individual primer entries with their strand
    struct PrimerEntry {
        std::size_t segment_id;
        std::size_t start;
        std::size_t end;
        std::size_t pool;
        std::string seq;
        char strand;
        int amp_idx; // filled after per-seg counting
        PrimerDimerRisk dimer_risk;
    };

    std::vector<PrimerEntry> entries;
    std::unordered_map<std::size_t, int> seg_amp_count;

    for (const PrimerResult& r : sorted) {
        int& cnt = seg_amp_count[r.segment_id];
        cnt++;

        entries.push_back({r.segment_id, static_cast<std::size_t>(r.left.start),
                           static_cast<std::size_t>(r.left.start + r.left.length), r.pool,
                           r.left.seq, '+', cnt, r.left.dimer_risk});

        entries.push_back({r.segment_id, static_cast<std::size_t>(r.right.start),
                           static_cast<std::size_t>(r.right.start + r.right.length), r.pool,
                           r.right.seq, '-', cnt, r.right.dimer_risk});
    }

    // Sort all individual primers by segment then start position
    std::sort(entries.begin(), entries.end(), [](const PrimerEntry& a, const PrimerEntry& b) {
        if (a.segment_id != b.segment_id) {
            return a.segment_id < b.segment_id;
        }
        return a.start < b.start;
    });

    for (const PrimerEntry& e : entries) {
        std::string strand_name = (e.strand == '+') ? "LEFT" : "RIGHT";
        std::string name =
            seg[e.segment_id].name + "_" + std::to_string(e.amp_idx) + "_" + strand_name + "_1";

        out << seg[e.segment_id].name << "\t" << e.start << "\t" << e.end << "\t" << name << "\t"
            << e.pool << "\t" << e.strand << "\t" << e.seq << "\t";
        if (!e.dimer_risk.cutoff) {
            out << "NOT_EVALUATED\t.\t.\t.\t.\t.\t.\n";
            continue;
        }
        const auto& partners = e.dimer_risk.partners;
        out << (partners.empty() ? "NONE_BELOW_CUTOFF" : "BELOW_CUTOFF") << '\t' << partners.size()
            << '\t' << std::setprecision(std::numeric_limits<double>::max_digits10);
        if (partners.empty()) {
            out << '.';
        } else {
            out << partners.front().dg;
        }
        out << '\t' << *e.dimer_risk.cutoff << '\t';
        if (partners.empty()) {
            out << '.';
        }
        for (std::size_t i = 0; i < partners.size(); ++i) {
            if (i) {
                out << ',';
            }
            out << partners[i].primer_name;
        }
        out << '\t';
        if (e.dimer_risk.worst_dg) {
            out << *e.dimer_risk.worst_dg;
        } else {
            out << '.';
        }
        out << '\t' << (e.dimer_risk.worst_partner.empty() ? "." : e.dimer_risk.worst_partner)
            << '\n';
    }

    std::cout << "Solution written to: " << filename << "\n";
}

static std::string xml_escape(const std::string& text) {
    std::string escaped;
    escaped.reserve(text.size());
    for (char c : text) {
        switch (c) {
        case '&':
            escaped += "&amp;";
            break;
        case '<':
            escaped += "&lt;";
            break;
        case '>':
            escaped += "&gt;";
            break;
        case '\"':
            escaped += "&quot;";
            break;
        case '\'':
            escaped += "&apos;";
            break;
        default:
            escaped += c;
            break;
        }
    }
    return escaped;
}

// Short scientific notation for bound fractions, e.g. 3.2e-04.
static std::string fraction_text(double fraction) {
    std::ostringstream text;
    text << std::scientific << std::setprecision(1) << fraction;
    return text.str();
}

static std::string dimer_tooltip(const PrimerDimerRisk& risk) {
    if (!risk.worst_dg) {
        return "&#10;Dimer worst bound fraction: NOT_EVALUATED";
    }
    std::ostringstream text;
    text << "&#10;Dimer worst bound fraction: "
         << (risk.worst_fraction ? fraction_text(*risk.worst_fraction) : "unavailable")
         << " (dG " << std::fixed << std::setprecision(0) << *risk.worst_dg
         << " cal/mol; selected same-pool primers)"
         << "&#10;Dimer worst partner: " << xml_escape(risk.worst_partner);
    return text.str();
}

// Same log bound-fraction scale as the dimer-topology matrix; grey when unavailable.
static std::string dimer_color(const PrimerDimerRisk& risk) {
    return risk.worst_fraction ? dimer_fraction_colour(*risk.worst_fraction) : "#9ca3af";
}

static std::string pair_msa_tooltip(const PairMsaMetrics& msa) {
    if (!msa.sequence_count) {
        return "&#10;Pair MSA status: NOT_EVALUATED";
    }
    std::ostringstream text;
    text << std::fixed << std::setprecision(1)
         << "&#10;Pair MSA joint coverage: " << 100 * msa.joint_coverage << "%"
         << "&#10;Pair MSA exact 3-prime match: " << 100 * msa.joint_3prime_match << "%"
         << "&#10;Pair MSA bound fraction: left " << 100 * msa.left_bound_fraction << "%, right "
         << 100 * msa.right_bound_fraction << "% (ranking uses the per-genome min: "
         << 100 * msa.joint_bound_fraction << "%)"
         << std::defaultfloat << std::setprecision(10)
         << "&#10;Pair MSA binding reference: " << msa.binding_temperature_c << " C; "
         << msa.binding_concentration_nM << " nM each"
         << "&#10;Pair MSA variants: " << msa.sequence_count;
    return text.str();
}

void save_coverage_report(const std::vector<SegmentContext>& segments,
                          const std::vector<PrimerResult>& solution,
                          const std::string& output_prefix) {
    struct Amplicon {
        std::size_t index;
        std::size_t start;
        std::size_t end;
        std::size_t left_start;
        std::size_t left_end;
        std::size_t right_start;
        std::size_t right_end;
        std::size_t pool;
        Oligo left;
        Oligo right;
        PairMsaMetrics msa;
        bool valid;
        std::string problem;
    };

    const std::string tsv_name = output_prefix + ".coverage.tsv";
    const std::string svg_name = output_prefix + ".coverage.svg";
    const std::string variation_name = output_prefix + ".variation.tsv";
    std::ofstream tsv(tsv_name);
    std::ofstream svg(svg_name);
    std::ofstream variation_out(variation_name);
    if (!tsv || !svg || !variation_out) {
        std::cerr << "Error: could not create coverage report files\n";
        return;
    }

    constexpr double X0 = 170.0;
    constexpr double PIXELS_PER_BASE = 2.0;
    constexpr double RIGHT_MARGIN = 50.0;
    // Wrap long templates into rows of BASES_PER_ROW, keeping PIXELS_PER_BASE, so the
    // panel stays about as wide as the other figures instead of one ~20,000 px strip.
    constexpr std::size_t BASES_PER_ROW = 1000;
    constexpr double SEGMENT_HEADER_HEIGHT = 42.0;

    // PDR windows, when PDR expansion wrote them for this prefix (<prefix>.pdr-windows.tsv);
    // spans added relative to <base>.before-expansion.pdr-windows.tsv are highlighted.
    struct PdrWindow {
        std::size_t target = 0;
        long long bounds[2][2] = {{0, 0}, {0, 0}};  // [left/right][start/end), half-open.
    };
    auto read_windows = [](const std::string& path) {
        std::map<std::size_t, std::vector<PdrWindow>> windows;
        std::ifstream in(path);
        std::string line;
        if (!in || !std::getline(in, line)) {
            return windows;
        }
        while (std::getline(in, line)) {
            std::istringstream row(line);
            std::size_t segment = 0;
            PdrWindow w;
            if (row >> segment >> w.target >> w.bounds[0][0] >> w.bounds[0][1] >> w.bounds[1][0] >>
                w.bounds[1][1]) {
                windows[segment].push_back(w);
            }
        }
        return windows;
    };
    std::string base_prefix = output_prefix;
    for (const std::string suffix : {".expanded", ".before-expansion"}) {
        if (base_prefix.size() > suffix.size() &&
            base_prefix.compare(base_prefix.size() - suffix.size(), suffix.size(), suffix) == 0) {
            base_prefix.resize(base_prefix.size() - suffix.size());
        }
    }
    const auto pdr_windows = read_windows(output_prefix + ".pdr-windows.tsv");
    const auto source_windows =
        output_prefix == base_prefix + ".before-expansion"
            ? decltype(pdr_windows){}
            : read_windows(base_prefix + ".before-expansion.pdr-windows.tsv");
    // One header line per widened PDR side: "<segment> target T left/right: a-b -> c-d".
    std::vector<std::string> expansion_lines;
    for (const auto& [segment, windows] : pdr_windows) {
        const auto source = source_windows.find(segment);
        if (source == source_windows.end()) {
            continue;
        }
        for (const auto& w : windows) {
            for (const auto& s : source->second) {
                if (s.target != w.target) {
                    continue;
                }
                for (int side = 0; side < 2; ++side) {
                    if (s.bounds[side][0] != w.bounds[side][0] ||
                        s.bounds[side][1] != w.bounds[side][1]) {
                        std::ostringstream text;
                        text << (segment < segments.size() ? segments[segment].name
                                                           : std::to_string(segment))
                             << " target " << w.target << ' ' << (side ? "right" : "left")
                             << " PDR: " << s.bounds[side][0] << '-' << s.bounds[side][1]
                             << " -> " << w.bounds[side][0] << '-' << w.bounds[side][1];
                        expansion_lines.push_back(text.str());
                    }
                }
            }
        }
    }
    const double pdr_lane = 0.0;  // PDR windows share the pool rows (no extra lane).
    const double ROW_HEIGHT = 120.0 + pdr_lane;
    auto rows_for = [&](std::size_t length) {
        return std::max<std::size_t>(1, (length + BASES_PER_ROW - 1) / BASES_PER_ROW);
    };
    std::size_t widest_row = 0;
    std::size_t total_rows = 0;
    for (const auto& segment : segments) {
        widest_row = std::max(widest_row, std::min(segment.tmpl.size(), BASES_PER_ROW));
        total_rows += rows_for(segment.tmpl.size());
    }
    const double svg_width =
        std::max(1500.0, X0 + RIGHT_MARGIN + std::max(1.0, widest_row * PIXELS_PER_BASE));
    const auto pool_summaries = summarize_dimers(solution);
    const double summary_height =
        16.0 * (pool_summaries.size() + (expansion_lines.empty() ? 0 : 1 + expansion_lines.size()));
    const double svg_height = 61.0 + summary_height + total_rows * ROW_HEIGHT +
                              segments.size() * (SEGMENT_HEADER_HEIGHT + 15.0);

    svg << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << svg_width << "\" height=\""
        << svg_height << "\" viewBox=\"0 0 " << svg_width << " " << svg_height << "\">\n"
        << "<style>text{font-family:Arial,sans-serif;font-size:12px}"
        << ".title{font-size:18px;font-weight:bold}.label{font-weight:bold}"
        << ".axis{stroke:#334155;stroke-width:1}.gap{fill:#ef4444;opacity:.75}"
        << ".p1{fill:#2563eb;stroke:#1d4ed8}.p2{fill:#16a34a;stroke:#15803d}"
        << ".primer{cursor:pointer}.primer-label{font-size:10px;pointer-events:none}"
        << ".primer:hover{opacity:.78}.primer-tooltip text{font-size:12px;fill:#f8fafc}"
        << ".primer-tooltip .heading{font-weight:bold;font-size:13px}"
        << ".primer-tooltip .sequence{font-family:Consolas,monospace;white-space:pre}"
        << ".invalid{fill:#9ca3af;stroke:#dc2626;stroke-width:2}</style>\n"
        << "<rect width=\"100%\" height=\"100%\" fill=\"white\"/>\n"
        << "<text x=\"20\" y=\"27\" class=\"title figure-title\">Multiplex amplicon "
           "coverage</text>\n"
        << "<text x=\"430\" y=\"27\">Variation/missing: pale = conserved, red = variable or "
           "missing</text>\n"
        << "<text x=\"20\" y=\"45\">Primer dimer severity: worst same-pool bound fraction, "
           "light grey to violet to ink; gray = unavailable</text>\n";
    // One swatch per decade of the shared log scale.
    const int decades = static_cast<int>(kDimerColourLogMax - kDimerColourLogMin);
    for (int step = 0; step <= decades; ++step) {
        svg << "<rect class=\"dimer-scale\" x=\"" << 560 + step * 30
            << "\" y=\"34\" width=\"30\" height=\"12\" fill=\""
            << dimer_fraction_colour(std::pow(10.0, kDimerColourLogMin + step)) << "\"/>\n";
    }
    std::optional<double> cutoff_fraction;
    for (const auto& pair : solution) {
        if (pair.left.dimer_risk.cutoff_fraction) {
            cutoff_fraction = pair.left.dimer_risk.cutoff_fraction;
            break;
        }
    }
    svg << "<text x=\"" << 570 + (decades + 1) * 30 << "\" y=\"45\">1e"
        << static_cast<int>(kDimerColourLogMin) << " to 1e"
        << static_cast<int>(kDimerColourLogMax) << " (clamped outside)"
        << (cutoff_fraction ? "; cutoff " + fraction_text(*cutoff_fraction) : std::string())
        << "</text>\n";
    double summary_y = 63.0;
    for (const auto& entry : pool_summaries) {
        const auto& pool = entry.second;
        std::optional<double> worst;
        for (const auto& pair : solution) {
            if (pair.pool == entry.first) {
                for (const auto* primer : {&pair.left, &pair.right}) {
                    if (primer->dimer_risk.worst_fraction &&
                        (!worst || *primer->dimer_risk.worst_fraction > *worst)) {
                        worst = primer->dimer_risk.worst_fraction;
                    }
                }
            }
        }
        svg << "<text x=\"20\" y=\"" << summary_y << "\" style=\"cursor:help\">Pool "
            << entry.first << ": " << 2 * pool.amplicons
            << " primers; worst dimer bound fraction "
            << (worst ? fraction_text(*worst) : "unavailable")
            << " (hover: selection terms)<title>" << xml_escape(pool_selection_tooltip(pool))
            << "</title>";
        svg << "</text>\n";
        summary_y += 16.0;
    }
    if (!expansion_lines.empty()) {
        svg << "<text x=\"20\" y=\"" << summary_y << "\" font-weight=\"bold\" fill=\"#6d28d9\">"
            << "PDR expansion (purple: span added relative to before expansion)</text>\n";
        summary_y += 16.0;
        for (const auto& line : expansion_lines) {
            svg << "<text x=\"32\" y=\"" << summary_y << "\" fill=\"#6d28d9\">"
                << xml_escape(line) << "</text>\n";
            summary_y += 16.0;
        }
    }

    tsv << "record\tsegment\tindex\tstart\tend\tlength\tpool\tvalid"
        << "\tcovered_bases\tcoverage_percent\tgap_count\tproblem\n";
    variation_out << "segment\tposition\ttemplate_base\tvalid_sequences\ttotal_sequences"
                  << "\tvariation_rate\tmissing_rate\tA\tC\tG\tT\n";

    double segment_top = 64.0 + summary_height;
    for (std::size_t segment_id = 0; segment_id < segments.size(); ++segment_id) {
        const auto& segment = segments[segment_id];
        const std::size_t template_length = segment.tmpl.size();
        std::vector<Amplicon> amplicons;

        struct SiteVariation {
            std::size_t valid = 0;
            std::size_t counts[4] = {0, 0, 0, 0};
            double variation = 0.0;
            double missing = 1.0;
        };

        std::vector<SiteVariation> site_variation(template_length);

        auto base_index = [](char base) -> int {
            switch (static_cast<char>(std::toupper(static_cast<unsigned char>(base)))) {
            case 'A':
                return 0;
            case 'C':
                return 1;
            case 'G':
                return 2;
            case 'T':
                return 3;
            default:
                return -1;
            }
        };

        for (std::size_t pos = 0; pos < template_length; ++pos) {
            SiteVariation& site = site_variation[pos];
            for (const std::string& sequence : segment.sequences) {
                if (pos >= sequence.size()) {
                    continue;
                }
                const int index = base_index(sequence[pos]);
                if (index < 0) {
                    continue;
                }
                ++site.counts[index];
                ++site.valid;
            }

            if (site.valid > 0) {
                const std::size_t major =
                    *std::max_element(std::begin(site.counts), std::end(site.counts));
                site.variation = 1.0 - static_cast<double>(major) / static_cast<double>(site.valid);
            }
            if (!segment.sequences.empty()) {
                site.missing = 1.0 - static_cast<double>(site.valid) /
                                         static_cast<double>(segment.sequences.size());
            }

            variation_out << segment.name << "\t" << pos << "\t"
                          << (pos < segment.tmpl.size() ? segment.tmpl[pos] : 'N') << "\t"
                          << site.valid << "\t" << segment.sequences.size() << "\t" << std::fixed
                          << std::setprecision(6) << site.variation << "\t" << site.missing << "\t"
                          << site.counts[0] << "\t" << site.counts[1] << "\t" << site.counts[2]
                          << "\t" << site.counts[3] << "\n";
        }

        for (const PrimerResult& result : solution) {
            if (result.segment_id != segment_id) {
                continue;
            }

            Amplicon amp{};
            amp.left_start = result.left.start;
            amp.left_end = result.left.start + result.left.length;
            amp.right_start = result.right.start;
            amp.right_end = result.right.start + result.right.length;
            amp.start = amp.left_start;
            amp.end = amp.right_end;
            amp.pool = result.pool;
            amp.left = result.left;
            amp.right = result.right;
            amp.msa = result.msa;
            amp.valid = true;

            if (result.left.length == 0 || result.right.length == 0) {
                amp.valid = false;
                amp.problem = "zero-length primer";
            } else if (amp.left_start >= amp.right_start) {
                amp.valid = false;
                amp.problem = "invalid primer orientation/order";
            } else if (amp.left_end > template_length || amp.right_end > template_length) {
                amp.valid = false;
                amp.problem = "primer outside template bounds";
            }
            amplicons.push_back(std::move(amp));
        }

        std::sort(amplicons.begin(), amplicons.end(), [](const Amplicon& a, const Amplicon& b) {
            if (a.start != b.start) {
                return a.start < b.start;
            }
            return a.end < b.end;
        });

        // Match save_solution() BED numbering: genomic order within segment.
        for (std::size_t i = 0; i < amplicons.size(); ++i) {
            amplicons[i].index = i + 1;
        }

        std::vector<std::pair<std::size_t, std::size_t>> merged;
        for (const Amplicon& amp : amplicons) {
            if (!amp.valid) {
                continue;
            }
            if (merged.empty() || amp.start > merged.back().second) {
                merged.push_back({amp.start, amp.end});
            } else {
                merged.back().second = std::max(merged.back().second, amp.end);
            }
        }

        std::vector<std::pair<std::size_t, std::size_t>> gaps;
        std::size_t cursor = 0;
        std::size_t covered = 0;
        for (const auto& interval : merged) {
            if (cursor < interval.first) {
                gaps.push_back({cursor, interval.first});
            }
            covered += interval.second - interval.first;
            cursor = interval.second;
        }
        if (cursor < template_length) {
            gaps.push_back({cursor, template_length});
        }

        const double coverage_percent =
            template_length == 0
                ? 0.0
                : 100.0 * static_cast<double>(covered) / static_cast<double>(template_length);

        tsv << "SUMMARY\t" << segment.name << "\t.\t0\t" << template_length << "\t"
            << template_length << "\t.\t.\t" << covered << "\t" << std::fixed
            << std::setprecision(3) << coverage_percent << "\t" << gaps.size() << "\t.\n";

        for (const Amplicon& amp : amplicons) {
            tsv << "AMPLICON\t" << segment.name << "\t" << amp.index << "\t" << amp.start << "\t"
                << amp.end << "\t" << (amp.end >= amp.start ? amp.end - amp.start : 0) << "\t"
                << amp.pool << "\t" << (amp.valid ? 1 : 0) << "\t.\t.\t.\t"
                << (amp.problem.empty() ? "." : amp.problem) << "\n";
        }
        for (const auto& gap : gaps) {
            tsv << "GAP\t" << segment.name << "\t.\t" << gap.first << "\t" << gap.second << "\t"
                << gap.second - gap.first << "\t.\t.\t.\t.\t.\tuncovered\n";
        }

        svg << "<text x=\"20\" y=\"" << segment_top + 14 << "\" class=\"label\">"
            << xml_escape(segment.name) << "</text>\n"
            << "<text x=\"20\" y=\"" << segment_top + 31 << "\">" << covered << "/"
            << template_length << " bp (" << std::fixed << std::setprecision(2) << coverage_percent
            << "%), gaps: " << gaps.size() << "</text>\n";

        // Wrap the template into rows of BASES_PER_ROW at a fixed PIXELS_PER_BASE (the
        // last row is shorter). Amplicons and gaps are clipped at row edges; a primer is
        // drawn whole in the row holding its start, overhanging into the right margin.
        const std::size_t row_count = rows_for(template_length);

        for (std::size_t row = 0; row < row_count; ++row) {
            const std::size_t row_start = row * BASES_PER_ROW;
            const std::size_t row_end = std::min(template_length, row_start + BASES_PER_ROW);
            const double plot_width =
                std::max(1.0, static_cast<double>(row_end - row_start) * PIXELS_PER_BASE);
            const double base_y = segment_top + SEGMENT_HEADER_HEIGHT + row * ROW_HEIGHT;

            auto xraw = [&](std::size_t position) {
                return X0 + PIXELS_PER_BASE * (static_cast<double>(position) -
                                               static_cast<double>(row_start));
            };
            auto xpos = [&](std::size_t position) {
                return xraw(std::min(row_end, std::max(row_start, position)));
            };

            svg << "<line x1=\"" << X0 << "\" y1=\"" << base_y << "\" x2=\"" << X0 + plot_width
                << "\" y2=\"" << base_y << "\" class=\"axis\"/>\n";

            // Non-major fraction among all alignment rows, including missing
            // calls in the denominator. Gaps never become a conserved base.
            for (std::size_t pos = row_start; pos < row_end; ++pos) {
                const SiteVariation& site = site_variation[pos];
                const auto major =
                    *std::max_element(std::begin(site.counts), std::end(site.counts));
                const double normalized =
                    segment.sequences.empty()
                        ? 1.0
                        : 1.0 - static_cast<double>(major) / segment.sequences.size();
                const int red = 255;
                const int green = static_cast<int>(255.0 * (1.0 - normalized));
                const int blue = static_cast<int>(220.0 * (1.0 - normalized));
                const double x1 = xpos(pos);
                const double x2 = xpos(pos + 1);

                svg << "<rect x=\"" << x1 << "\" y=\"" << base_y + 10 << "\" width=\""
                    << std::max(0.05, x2 - x1) << "\" height=\"10\" fill=\"";
                svg << "rgb(" << red << "," << green << "," << blue << ")";
                svg << "\" data-variation=\"" << std::setprecision(12) << site.variation
                    << "\" data-missing=\"" << site.missing << "\" data-major-count=\"" << major
                    << "\" data-total-sequences=\"" << segment.sequences.size();
                svg << "\"><title>Position " << pos << "; template "
                    << xml_escape(std::string(1, segment.tmpl[pos])) << "; variation " << std::fixed
                    << std::setprecision(4) << site.variation << "; missing " << site.missing
                    << "; A/C/G/T " << site.counts[0] << "/"
                    << site.counts[1] << "/" << site.counts[2] << "/" << site.counts[3]
                    << "</title></rect>\n";
            }

            for (const auto& gap : gaps) {
                const std::size_t start = std::max(gap.first, row_start);
                const std::size_t end = std::min(gap.second, row_end);
                if (start >= end) {
                    continue;
                }
                svg << "<rect x=\"" << xpos(start) << "\" y=\"" << base_y - 5 << "\" width=\""
                    << std::max(1.0, xpos(end) - xpos(start))
                    << "\" height=\"10\" class=\"gap\"><title>Gap " << gap.first << "-"
                    << gap.second << " (" << gap.second - gap.first << " bp)</title></rect>\n";
            }

            // PDR windows, drawn in the amplicon's own pool row behind its bar and primers
            // (amplicons in one pool do not overlap): grey boxes; purple = span added by
            // PDR expansion relative to before expansion.
            const auto found_windows = pdr_windows.find(segment_id);
            const auto source_found = source_windows.find(segment_id);
            auto draw_windows = [&](const Amplicon& amp, double y) {
                if (found_windows == pdr_windows.end()) {
                    return;
                }
                const PdrWindow* w = nullptr;
                for (const auto& candidate : found_windows->second) {
                    if (amp.left_start >= std::size_t(std::max<long long>(0, candidate.bounds[0][0])) &&
                        amp.left_end <= std::size_t(std::max<long long>(0, candidate.bounds[0][1]))) {
                        w = &candidate;
                    }
                }
                if (!w) {
                    return;
                }
                const PdrWindow* s = nullptr;
                if (source_found != source_windows.end()) {
                    for (const auto& candidate : source_found->second) {
                        if (candidate.target == w->target) {
                            s = &candidate;
                        }
                    }
                }
                auto box = [&](long long a, long long b, const char* style, const std::string& tip) {
                    const auto start = std::max<long long>(a, row_start);
                    const auto end = std::min<long long>(b, row_end);
                    if (start >= end) {
                        return;
                    }
                    svg << "<rect x=\"" << xpos(start) << "\" y=\"" << y - 5 << "\" width=\""
                        << std::max(1.0, xpos(end) - xpos(start)) << "\" height=\"22\" "
                        << style << "><title>" << xml_escape(tip) << "</title></rect>\n";
                };
                for (int side = 0; side < 2; ++side) {
                    const auto a = w->bounds[side][0], b = w->bounds[side][1];
                    std::ostringstream tip;
                    tip << "Amplicon " << amp.index << ' ' << (side ? "right" : "left")
                        << " PDR (target " << w->target << "): " << a << '-' << b;
                    const bool widened =
                        s && (s->bounds[side][0] != a || s->bounds[side][1] != b);
                    if (widened) {
                        tip << " (before expansion " << s->bounds[side][0] << '-'
                            << s->bounds[side][1] << ")";
                    }
                    box(a, b,
                        "fill=\"#f1f5f9\" stroke=\"#94a3b8\" stroke-width=\"0.8\" "
                        "stroke-dasharray=\"3,2\"",
                        tip.str());
                    if (widened) {
                        const char* added = "fill=\"#c4b5fd\" stroke=\"#7c3aed\" stroke-width=\"0.8\"";
                        box(a, std::min(b, s->bounds[side][0]), added, tip.str());
                        box(std::max(a, s->bounds[side][1]), b, added, tip.str());
                    }
                }
            };

            for (const Amplicon& amp : amplicons) {
                const std::size_t visible_start = std::max(amp.start, row_start);
                const std::size_t visible_end = std::min(amp.end, row_end);
                const double y = base_y + pdr_lane + (amp.pool == 2 ? 68.0 : 41.0);
                draw_windows(amp, y);  // A PDR can reach into a row the amplicon does not.
                if (visible_start >= visible_end) {
                    continue;
                }

                const std::string cls = amp.valid ? (amp.pool == 2 ? "p2" : "p1") : "invalid";
                svg << "<rect x=\"" << xpos(visible_start) << "\" y=\"" << y << "\" width=\""
                    << std::max(1.0, xpos(visible_end) - xpos(visible_start))
                    << "\" height=\"12\" rx=\"2\" class=\"" << cls << "\"><title>Amplicon "
                    << amp.index << ", pool " << amp.pool << ": " << amp.start << "-" << amp.end;
                if (!amp.problem.empty()) {
                    svg << "; " << xml_escape(amp.problem);
                }
                svg << "</title></rect>\n";

                const auto name_prefix = segment.name + "_" + std::to_string(amp.index);
                auto primer_detail_attributes = [&](const Oligo& oligo, std::size_t start,
                                                    std::size_t end, bool is_right) {
                    const std::string primer_sequence = is_right ? revcomp(oligo.seq) : oligo.seq;
                    std::string target_sequence;
                    target_sequence.reserve(primer_sequence.size());
                    for (char base : primer_sequence) {
                        target_sequence.push_back(comp(base));
                    }

                    std::ostringstream variation;
                    std::ostringstream positions;
                    variation << std::fixed << std::setprecision(1);
                    for (std::size_t j = 0; j < primer_sequence.size(); ++j) {
                        if (j != 0) {
                            variation << ',';
                            positions << ',';
                        }
                        const std::size_t position = is_right ? end - 1 - j : start + j;
                        positions << position;
                        variation << (position < site_variation.size()
                                          ? 100.0 * site_variation[position].variation
                                          : 0.0);
                    }

                    std::ostringstream attributes;
                    attributes << " data-primer-id=\""
                               << xml_escape(name_prefix + (is_right ? "_RIGHT_1" : "_LEFT_1"))
                               << "\" data-primer-seq=\"" << xml_escape(primer_sequence)
                               << "\" data-target-seq=\"" << xml_escape(target_sequence)
                               << "\" data-site-variation=\"" << variation.str()
                               << "\" data-site-positions=\"" << positions.str() << "\"";
                    if (oligo.dimer_risk.worst_dg) {
                        attributes << " data-worst-dg=\"" << std::setprecision(17)
                                   << *oligo.dimer_risk.worst_dg << "\"";
                    }
                    return attributes.str();
                };

                if (amp.valid && amp.left_start >= row_start && amp.left_start < row_end) {
                    const double lx1 = xraw(amp.left_start);
                    const double lx2 = xraw(amp.left_end);
                    svg << "<polygon points=\"" << lx1 << "," << y - 3 << " " << lx1 << ","
                        << y + 15 << " " << lx2 << "," << y + 6 << "\" fill=\""
                        << dimer_color(amp.left.dimer_risk) << "\" class=\"primer\""
                        << " stroke=\"#6b21a8\" stroke-width=\"0.8\""
                        << primer_detail_attributes(amp.left, amp.left_start, amp.left_end, false)
                        << "><title>LEFT primer " << amp.index << "&#10;Pool: " << amp.pool
                        << "&#10;Sequence: " << xml_escape(amp.left.seq)
                        << "&#10;Coordinates: " << amp.left_start << "-" << amp.left_end
                        << "&#10;Length: " << amp.left.length << "&#10;Tm: " << std::fixed
                        << std::setprecision(2) << amp.left.tm << " C&#10;GC: " << amp.left.gc
                        << "%" << pair_msa_tooltip(amp.msa) << dimer_tooltip(amp.left.dimer_risk)
                        << "</title></polygon>\n";
                    svg << "<text x=\"" << (lx1 + lx2) / 2.0 << "\" y=\"" << y - 5
                        << "\" text-anchor=\"middle\" class=\"primer-label\">L" << amp.index
                        << "</text>\n";
                }
                if (amp.valid && amp.right_start >= row_start && amp.right_start < row_end) {
                    const double rx1 = xraw(amp.right_start);
                    const double rx2 = xraw(amp.right_end);
                    svg << "<polygon points=\"" << rx2 << "," << y - 3 << " " << rx2 << ","
                        << y + 15 << " " << rx1 << "," << y + 6 << "\" fill=\""
                        << dimer_color(amp.right.dimer_risk) << "\" class=\"primer\""
                        << " stroke=\"#6b21a8\" stroke-width=\"0.8\""
                        << primer_detail_attributes(amp.right, amp.right_start, amp.right_end, true)
                        << "><title>RIGHT primer " << amp.index << "&#10;Pool: " << amp.pool
                        << "&#10;Sequence: " << xml_escape(amp.right.seq)
                        << "&#10;Coordinates: " << amp.right_start << "-" << amp.right_end
                        << "&#10;Length: " << amp.right.length << "&#10;Tm: " << std::fixed
                        << std::setprecision(2) << amp.right.tm << " C&#10;GC: " << amp.right.gc
                        << "%" << pair_msa_tooltip(amp.msa) << dimer_tooltip(amp.right.dimer_risk)
                        << "</title></polygon>\n";
                    svg << "<text x=\"" << (rx1 + rx2) / 2.0 << "\" y=\"" << y - 5
                        << "\" text-anchor=\"middle\" class=\"primer-label\">R" << amp.index
                        << "</text>\n";
                }
            }

            svg << "<text x=\"105\" y=\"" << base_y + 19 << "\">Variation</text>\n"
                << "<text x=\"120\" y=\"" << base_y + pdr_lane + 52
                << "\" fill=\"#2563eb\">Pool 1</text>\n"
                << "<text x=\"120\" y=\"" << base_y + pdr_lane + 79
                << "\" fill=\"#16a34a\">Pool 2</text>\n"
                << "<text x=\"" << X0 << "\" y=\"" << base_y + pdr_lane + 100 << "\">" << row_start
                << "</text><text x=\"" << X0 + plot_width << "\" y=\"" << base_y + pdr_lane + 100
                << "\" text-anchor=\"end\">" << row_end << " bp</text>\n";
        }

        segment_top += SEGMENT_HEADER_HEIGHT + row_count * ROW_HEIGHT + 15.0;
    }

    // A native SVG <title> is useful as a no-script fallback, but its tooltip
    // is delayed and varies by viewer.  Upgrade primer titles to a consistent,
    // pointer-following tooltip when the SVG is opened in a browser.
    svg << R"SVG(<g id="primer-tooltip" class="primer-tooltip" visibility="hidden" pointer-events="none">
<rect x="0" y="0" width="10" height="10" rx="4" fill="#0f172a" opacity="0.96"/>
<text x="10" y="18"></text>
</g>
<script><![CDATA[
(function () {
  // Scope to the enclosing <svg>, so the script still works when the panel is
  // nested inside the combined <prefix>.svg next to other coverage panels.
  const script = document.currentScript;
  const root = (script && script.closest && script.closest('svg')) || document.documentElement;
  const tooltip = root.querySelector('.primer-tooltip');
  const box = tooltip.querySelector('rect');
  const text = tooltip.querySelector('text');
  const padding = 10;
  const lineHeight = 17;

  function point(event) {
    const p = root.createSVGPoint();
    p.x = event.clientX;
    p.y = event.clientY;
    return p.matrixTransform(root.getScreenCTM().inverse());
  }

  function visibleBounds() {
    const rect = root.getBoundingClientRect();
    const matrix = root.getScreenCTM().inverse();
    const corner = function (clientX, clientY) {
      const p = root.createSVGPoint();
      p.x = clientX;
      p.y = clientY;
      return p.matrixTransform(matrix);
    };
    const topLeft = corner(Math.max(0, rect.left) + 4,
                           Math.max(0, rect.top) + 4);
    const bottomRight = corner(Math.min(window.innerWidth, rect.right) - 4,
                               Math.min(window.innerHeight, rect.bottom) - 4);
    return {
      left: topLeft.x,
      top: topLeft.y,
      right: bottomRight.x,
      bottom: bottomRight.y
    };
  }

  function move(event) {
    const p = point(event);
    const bounds = text.getBBox();
    const visible = visibleBounds();
    const width = bounds.width + padding * 2;
    const height = bounds.height + padding * 2;
    let x = p.x + 14;
    let y = p.y + 14;
    if (x + width > visible.right) x = p.x - width - 14;
    if (y + height > visible.bottom) y = p.y - height - 14;
    x = Math.max(visible.left, Math.min(x, visible.right - width));
    y = Math.max(visible.top, Math.min(y, visible.bottom - height));
    tooltip.setAttribute('transform', `translate(${x},${y})`);
  }

  root.querySelectorAll('.primer').forEach(function (primer) {
    const title = primer.querySelector('title');
    if (!title) return;
    const detail = title.textContent;
    primer.setAttribute('aria-label', detail.replace(/\n/g, '; '));
    title.remove();

    primer.addEventListener('pointerenter', function (event) {
      text.replaceChildren();
      const metadata = Object.fromEntries(detail.split('\n').slice(1).map(function (line) {
        const separator = line.indexOf(':');
        return separator < 0 ? [line, ''] : [line.slice(0, separator), line.slice(separator + 1).trim()];
      }));
      const primerBases = (primer.dataset.primerSeq || '').split('');
      const targetBases = (primer.dataset.targetSeq || '').split('');
      const positions = (primer.dataset.sitePositions || '').split(',');
      const variation = (primer.dataset.siteVariation || '').split(',');
      const cellWidth = 1 + Math.max(3, ...positions.concat(variation).map(function (value) {
        return String(value).length;
      }));
      const availableWidth = Math.max(240, window.innerWidth - 32);
      const columnsPerBlock = Math.max(4, Math.floor(
        (availableWidth - 100) / (cellWidth * 7.25)));
      const tokenRow = function (label, values) {
        return label.padEnd(12) + values.map(function (value) {
          return String(value).padStart(cellWidth);
        }).join('');
      };
      const lines = [
        detail.split('\n')[0],
        'Pool ' + metadata.Pool + '  |  Coordinates ' + metadata.Coordinates,
        'Tm ' + metadata.Tm + '  |  GC ' + metadata.GC
      ];
      lines.push(...detail.split('\n').filter(function (line) {
        return line.startsWith('Dimer ') || line.startsWith('Pair MSA ');
      }));
      for (let start = 0; start < primerBases.length; start += columnsPerBlock) {
        const end = start + columnsPerBlock;
        lines.push(tokenRow('Position', positions.slice(start, end)));
        lines.push(tokenRow("Primer 5'", primerBases.slice(start, end)));
        lines.push(tokenRow("Target 3'", targetBases.slice(start, end)));
        lines.push(tokenRow('Variation %', variation.slice(start, end)));
      }
      lines.forEach(function (line, index) {
        const tspan = document.createElementNS('http://www.w3.org/2000/svg', 'tspan');
        tspan.setAttribute('x', padding);
        tspan.setAttribute('y', padding + 13 + index * lineHeight);
        if (index === 0) tspan.setAttribute('class', 'heading');
        if (index >= 2) {
          tspan.setAttribute('class', 'sequence');
          tspan.setAttributeNS('http://www.w3.org/XML/1998/namespace',
                               'xml:space', 'preserve');
        }
        tspan.textContent = line;
        text.appendChild(tspan);
      });
      const bounds = text.getBBox();
      box.setAttribute('width', bounds.width + padding * 2);
      box.setAttribute('height', bounds.height + padding * 2);
      tooltip.setAttribute('visibility', 'visible');
      move(event);
    });
    primer.addEventListener('pointermove', move);
    primer.addEventListener('pointerleave', function () {
      tooltip.setAttribute('visibility', 'hidden');
    });
  });
}());
]]></script>
</svg>
)SVG";
    std::cout << "Coverage plot written to: " << svg_name << "\n"
              << "Coverage audit written to: " << tsv_name << "\n"
              << "Site variation written to: " << variation_name << "\n";
}


namespace {

struct SvgPart {
    fs::path path;
    std::string label;  // File name with "<prefix>." and ".svg" removed.
    int group = 0;      // 0 = final panel, 1 = before expansion.
    int rank = 0;       // Figure order within a group.
    // Per-round and per-probe figures from PDR expansion (<prefix>.roundN.*,
    // <prefix>.binding-*): summarized in expansion-changes.svg, not bundled.
    bool intermediate = false;
};

// Read a numeric attribute from an SVG opening tag ("12", "12.5", "12px").
std::optional<double> svg_attr_number(const std::string& tag, const std::string& name) {
    const auto at = tag.find(" " + name + "=\"");
    if (at == std::string::npos) return std::nullopt;
    const auto begin = at + name.size() + 3;
    try {
        return std::stod(tag.substr(begin, tag.find('"', begin) - begin));
    } catch (const std::exception&) {
        return std::nullopt;
    }
}

}  // namespace

void bundle_svgs(const std::string& output_prefix, fs::file_time_type since, bool keep_parts) {
    const fs::path prefix_path(output_prefix);
    const fs::path dir = prefix_path.has_parent_path() ? prefix_path.parent_path() : fs::path(".");
    const std::string stem = prefix_path.filename().string() + ".";
    const fs::path bundle_path = output_prefix + ".svg";
    // Allow for coarse file-system timestamps (FAT/exFAT store 2 s).
    since -= std::chrono::seconds(2);

    std::vector<SvgPart> parts;
    std::error_code ec;
    for (const auto& entry : fs::directory_iterator(dir, ec)) {
        if (!entry.is_regular_file()) continue;
        const std::string name = entry.path().filename().string();
        if (name.size() <= stem.size() + 4 || name.compare(0, stem.size(), stem) != 0 ||
            name.compare(name.size() - 4, 4, ".svg") != 0) {
            continue;
        }
        if (entry.last_write_time() < since) continue;  // Left over from an earlier run.

        SvgPart part{entry.path(), name.substr(stem.size(), name.size() - stem.size() - 4)};
        part.intermediate = part.label.compare(0, 5, "round") == 0 ||
                            part.label.compare(0, 8, "binding-") == 0;
        std::string kind = part.label;
        const std::string before = "before-expansion.";
        if (kind.compare(0, before.size(), before) == 0) {
            part.group = 1;
            kind = kind.substr(before.size());
        }
        part.rank = kind == "summary"                  ? -1
                    : kind == "coverage"               ? 0
                    : kind == "dimer-topology"         ? 1
                    : kind == "landscape"              ? 2
                    : kind.compare(0, 4, "pool") == 0  ? 3
                    : kind.compare(0, 9, "expanded.") == 0 ? 5
                                                       : 4;
        parts.push_back(std::move(part));
    }
    if (parts.empty()) return;
    std::sort(parts.begin(), parts.end(), [](const SvgPart& a, const SvgPart& b) {
        return std::tie(a.group, a.rank, a.label) < std::tie(b.group, b.rank, b.label);
    });

    // When PDR expansion left the panel unchanged (byte-identical BEDs), the
    // before-expansion figures repeat the final ones: omit them and say so instead.
    auto slurp = [](const fs::path& path) -> std::optional<std::string> {
        std::ifstream in(path, std::ios::binary);
        if (!in) return std::nullopt;
        std::stringstream buffer;
        buffer << in.rdbuf();
        return buffer.str();
    };
    const auto final_bed = slurp(output_prefix + ".bed");
    const auto before_bed = slurp(output_prefix + ".before-expansion.bed");
    const bool before_unchanged = final_bed && before_bed && *final_bed == *before_bed;
    bool before_omitted = false;
    // An accepted expansion candidate is the final panel: its figures repeat the final ones.
    const auto expanded_bed = slurp(output_prefix + ".expanded.bed");
    const bool expanded_is_final = final_bed && expanded_bed && *final_bed == *expanded_bed;
    // When expansion changed the panel, <prefix>.expansion-changes.svg (a diff, shown after
    // the final figures) replaces the full before-expansion figures.
    const bool have_changes = std::any_of(parts.begin(), parts.end(), [](const SvgPart& p) {
        return p.label == "expansion-changes";
    });

    // Read every part first: full-width section bands need the final canvas width.
    struct Panel {
        const SvgPart* part;
        std::string tag, inner;  // Opening <svg ...> tag and the rest through </svg>.
        double width, height;
    };
    std::vector<Panel> panels;
    double width = 0;
    for (const auto& part : parts) {
        if (part.intermediate) {
            continue;
        }
        if (part.group == 1 && (before_unchanged || have_changes)) {
            before_omitted = before_unchanged;
            continue;
        }
        if (expanded_is_final && part.label.compare(0, 9, "expanded.") == 0) {
            continue;
        }
        std::ifstream in(part.path, std::ios::binary);
        std::stringstream buffer;
        buffer << in.rdbuf();
        const std::string text = buffer.str();

        // Drop any <?xml ...?> / <!DOCTYPE ...> prologue: keep only the <svg> element.
        const auto open = text.find("<svg");
        const auto open_end = open == std::string::npos ? open : text.find('>', open);
        const auto close = text.rfind("</svg>");
        if (open_end == std::string::npos || close == std::string::npos || close < open_end) {
            std::cerr << "Warning: skipping unreadable SVG " << part.path.string() << "\n";
            continue;
        }
        const std::string tag = text.substr(open, open_end - open);
        auto w = svg_attr_number(tag, "width");
        auto h = svg_attr_number(tag, "height");
        if ((!w || !h) && tag.find(" viewBox=\"") != std::string::npos) {
            std::istringstream vb(tag.substr(tag.find(" viewBox=\"") + 10));
            double x0, y0, vw, vh;
            if (vb >> x0 >> y0 >> vw >> vh) {
                if (!w) w = vw;
                if (!h) h = vh;
            }
        }
        std::string inner = text.substr(open_end, close + 6 - open_end);
        // The section band names the figure, so drop the figure's own title text.
        if (const auto mark = inner.find("figure-title"); mark != std::string::npos) {
            const auto begin = inner.rfind("<text", mark);
            const auto end = inner.find("</text>", mark);
            if (begin != std::string::npos && end != std::string::npos) {
                inner.erase(begin, end + 7 - begin);
            }
        }
        panels.push_back({&part, tag, std::move(inner), w.value_or(1000), h.value_or(1000)});
        width = std::max(width, panels.back().width);
    }
    if (panels.empty()) return;

    // Human-readable section titles from the file suffix.
    auto title_of = [](std::string label) {
        const std::string before = "before-expansion.";
        if (label.compare(0, before.size(), before) == 0) label = label.substr(before.size());
        std::string prefix;
        const std::string expanded = "expanded.";
        if (label.compare(0, expanded.size(), expanded) == 0) {
            prefix = "Expansion candidate: ";
            label = label.substr(expanded.size());
        }
        if (label == "summary") return prefix + "Run summary, amplicon robustness, primer mismatches";
        if (label == "expansion-changes") return prefix + "What PDR expansion changed";
        if (label == "coverage") return prefix + "Coverage";
        if (label == "dimer-topology") return prefix + "Dimer topology";
        if (label == "landscape") return prefix + "Dimer cutoff landscape (all pools)";
        if (label.compare(0, 4, "pool") == 0) {
            const auto dot = label.find('.');
            const std::string pool = label.substr(4, dot == std::string::npos ? dot : dot - 4);
            const std::string rest = dot == std::string::npos ? "" : label.substr(dot + 1);
            return prefix + "Pool " + pool + (rest == "landscape" ? " dimer cutoff landscape"
                                                                  : " " + rest);
        }
        for (char& c : label) {
            if (c == '.' || c == '-') c = ' ';
        }
        return prefix + label;
    };
    const char* group_title[] = {"Final panel", "Before PDR expansion"};

    constexpr double kMargin = 24;       // Left/right inset of headers and frames.
    constexpr double kGroupBand = 64;    // Dark band opening each group.
    constexpr double kSectionBand = 52;  // Light band naming each figure.
    constexpr double kPad = 16;          // Space between a band and its figure.
    constexpr double kGap = 72;          // Space between sections.
    const double canvas = width + 2 * kMargin;
    std::ostringstream body;
    body << std::fixed << std::setprecision(1);
    double y = kMargin;
    int group = -1;
    std::size_t section = 0;
    for (const auto& panel : panels) {
        const auto& part = *panel.part;
        if (part.group != group) {
            if (group != -1) y += kGap / 2;
            group = part.group;
            body << "<rect x=\"0\" y=\"" << y << "\" width=\"" << canvas << "\" height=\""
                 << kGroupBand << "\" fill=\"#0f172a\"/>\n"
                 << "<text x=\"" << kMargin << "\" y=\"" << y + 43
                 << "\" font-family=\"Arial, sans-serif\" font-size=\"32\" font-weight=\"bold\" "
                    "fill=\"#ffffff\">"
                 << group_title[std::min(group, 1)] << "</text>\n";
            y += kGroupBand + kPad;
        }
        ++section;
        body << "<g id=\"section-" << section << "\">\n"
             << "<rect x=\"0\" y=\"" << y << "\" width=\"" << canvas << "\" height=\""
             << kSectionBand << "\" fill=\"#e2e8f0\"/>\n"
             << "<rect x=\"0\" y=\"" << y << "\" width=\"8\" height=\"" << kSectionBand
             << "\" fill=\"#2563eb\"/>\n"
             << "<text x=\"" << kMargin << "\" y=\"" << y + 35
             << "\" font-family=\"Arial, sans-serif\" font-size=\"26\" font-weight=\"bold\" "
                "fill=\"#0f172a\">"
             << section << ". " << title_of(part.label)
             << "<tspan font-size=\"15\" font-weight=\"normal\" fill=\"#475569\" dx=\"16\">"
             << part.path.filename().string() << "</tspan></text>\n";
        y += kSectionBand + kPad;
        // Frame, then the original document as-is; nested <svg> keeps its own viewBox,
        // styles and (scoped) tooltip script.
        body << "<rect x=\"" << kMargin - 1 << "\" y=\"" << y - 1 << "\" width=\""
             << panel.width + 2 << "\" height=\"" << panel.height + 2
             << "\" fill=\"none\" stroke=\"#94a3b8\" stroke-width=\"1\"/>\n"
             << "<svg x=\"" << kMargin << "\" y=\"" << y << "\"" << panel.tag.substr(4)
             << panel.inner << "\n</g>\n";
        y += panel.height + kGap;
    }
    if (before_omitted) {
        y += kGap / 2;
        body << "<rect x=\"0\" y=\"" << y << "\" width=\"" << canvas << "\" height=\""
             << kGroupBand << "\" fill=\"#0f172a\"/>\n"
             << "<text x=\"" << kMargin << "\" y=\"" << y + 43
             << "\" font-family=\"Arial, sans-serif\" font-size=\"32\" font-weight=\"bold\" "
                "fill=\"#ffffff\">"
             << group_title[1] << "</text>\n";
        y += kGroupBand + kPad;
        body << "<text x=\"" << kMargin << "\" y=\"" << y + 20
             << "\" font-family=\"Arial, sans-serif\" font-size=\"20\" fill=\"#334155\">"
                "Unchanged: PDR expansion kept the same amplicons and primers "
                "(identical BED), so these figures are omitted.</text>\n";
        y += 32 + kGap;
    }
    y -= kGap - kMargin;

    const fs::path tmp = bundle_path.string() + ".tmp";
    {
        std::ofstream out(tmp, std::ios::binary);
        out << std::fixed << std::setprecision(1);
        out << "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"" << canvas << "\" height=\""
            << y << "\" viewBox=\"0 0 " << canvas << ' ' << y << "\">\n"
            << "<rect width=\"100%\" height=\"100%\" fill=\"#ffffff\"/>\n"
            << body.str() << "</svg>\n";
        if (!out) throw std::runtime_error("Cannot write " + bundle_path.string());
    }
    fs::rename(tmp, bundle_path);

    if (!keep_parts) {
        for (const auto& part : parts) fs::remove(part.path, ec);
    }
    std::cout << "  Figures: " << bundle_path.string() << " (" << panels.size() << " panels"
              << (keep_parts ? "; separate SVGs kept" : "") << ")\n";
}
