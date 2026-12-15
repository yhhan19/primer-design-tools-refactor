// Standalone diagnostic: per-candidate, per-sequence thermodynamics and mismatch
// statistics for primer candidates recorded in *.pair-msa.tsv outputs.
//
// Not part of the dpro pipeline. Built with `make tools` and run separately; it
// reads finished run outputs and writes one TSV. It never writes into a run's
// output prefix and never calls the pipeline stages.
//
// It exists because the pipeline computes the primer:target duplex free energy
// and then discards it: primer_quality.cpp and pair_msa.cpp both keep only
// DuplexBindingResult::fraction1. This tool keeps the whole result, so dG is
// reported alongside the fraction bound that the optimizer actually used.
//
// It also reports the UNGATED fraction bound. The pipeline skips the binding
// calculation when a site exceeds --pair-max-3prime-mismatches and leaves the
// fraction at zero, which makes the gate and the thermodynamics inseparable in
// run outputs. Here every known site is evaluated, with the gate verdict in its
// own column and pipeline_bound_fraction reproducing the pipeline's value.
//
// Usage:
//   bin/dump-candidate-stats --msa <aligned.fasta> --args <run.args>
//                            --out <out.tsv> <run>.segment*.pdr*.pair-msa.tsv...
// Parameters come from the run's .args file; individual flags override it.

#include "thal.hpp"
#include "utility.hpp"

namespace {

struct Options {
    std::string msa, args_file, out, primer3_config = std::string(PRIMER3_PATH) + "/src/primer3_config";
    std::size_t max_records = 0; // 0 = all alignment rows
    std::vector<std::string> inputs;
    Args args;
};

[[noreturn]] void fail(const std::string& message) {
    throw std::runtime_error(message);
}

std::string require_value(int& i, int argc, char** argv) {
    if (++i >= argc) {
        fail(std::string("missing value for ") + argv[i - 1]);
    }
    return argv[i];
}

double as_double(const std::string& text, const std::string& what) {
    std::size_t used = 0;
    const double value = std::stod(text, &used);
    if (used != text.size() || !std::isfinite(value)) {
        fail("invalid number for " + what + ": " + text);
    }
    return value;
}

std::size_t as_size(const std::string& text, const std::string& what) {
    std::size_t used = 0;
    const auto value = std::stoull(text, &used);
    if (used != text.size()) {
        fail("invalid integer for " + what + ": " + text);
    }
    return std::size_t(value);
}

// Only the handful of keys this tool needs; everything else in the file is ignored.
void read_args_file(const std::string& path, Args& args) {
    std::ifstream in(path);
    if (!in) {
        fail("cannot open args file " + path);
    }
    std::string line;
    while (std::getline(in, line)) {
        if (!line.empty() && line.back() == '\r') {
            line.pop_back();
        }
        const auto hash = line.find('#');
        if (hash != std::string::npos) {
            line = line.substr(0, hash);
        }
        const auto equals = line.find('=');
        if (equals == std::string::npos) {
            continue;
        }
        auto trim = [](std::string text) {
            const auto first = text.find_first_not_of(" \t");
            if (first == std::string::npos) {
                return std::string{};
            }
            return text.substr(first, text.find_last_not_of(" \t") - first + 1);
        };
        const auto key = trim(line.substr(0, equals));
        const auto value = trim(line.substr(equals + 1));
        if (value.empty()) {
            continue;
        }
        if (key == "off_target_temp") {
            args.temp = as_double(value, key);
        } else if (key == "input_file") {
            args.input_file = value;
        } else if (key == "pair_max_mismatches") {
            args.pair_max_mismatches = as_size(value, key);
        } else if (key == "pair_max_3prime_mismatches") {
            args.pair_max_3prime_mismatches = as_size(value, key);
        } else if (key == "pair_3prime_window") {
            args.pair_3prime_window = as_size(value, key);
        } else if (key == "binding_temp") {
            args.binding_temp = as_double(value, key);
        } else if (key == "dna") {
            args.dna_conc = as_double(value, key);
        } else if (key == "mv") {
            args.mv = as_double(value, key);
        } else if (key == "dv") {
            args.dv = as_double(value, key);
        } else if (key == "dntp") {
            args.dntp = as_double(value, key);
        }
    }
}

Options parse(int argc, char** argv) {
    Options o;
    for (int i = 1; i < argc; ++i) {
        const std::string flag = argv[i];
        if (flag == "--msa") {
            o.msa = require_value(i, argc, argv);
        } else if (flag == "--args") {
            o.args_file = require_value(i, argc, argv);
        } else if (flag == "--out") {
            o.out = require_value(i, argc, argv);
        } else if (flag == "--primer3-config") {
            o.primer3_config = require_value(i, argc, argv);
        } else if (flag == "--max-records") {
            o.max_records = as_size(require_value(i, argc, argv), flag);
        } else if (flag == "--pair-3prime-window") {
            o.args.pair_3prime_window = as_size(require_value(i, argc, argv), flag);
        } else if (flag == "--pair-max-mismatches") {
            o.args.pair_max_mismatches = as_size(require_value(i, argc, argv), flag);
        } else if (flag == "--pair-max-3prime-mismatches") {
            o.args.pair_max_3prime_mismatches = as_size(require_value(i, argc, argv), flag);
        } else if (flag == "--init-temp") {
            o.args.temp = as_double(require_value(i, argc, argv), flag);
        } else if (flag == "--binding-temp") {
            o.args.binding_temp = as_double(require_value(i, argc, argv), flag);
        } else if (flag == "--dna") {
            o.args.dna_conc = as_double(require_value(i, argc, argv), flag);
        } else if (flag == "--mv") {
            o.args.mv = as_double(require_value(i, argc, argv), flag);
        } else if (flag == "--dv") {
            o.args.dv = as_double(require_value(i, argc, argv), flag);
        } else if (flag == "--dntp") {
            o.args.dntp = as_double(require_value(i, argc, argv), flag);
        } else if (flag.rfind("--", 0) == 0) {
            fail("unknown option " + flag);
        } else {
            o.inputs.push_back(flag);
        }
    }
    if (o.out.empty() || o.inputs.empty()) {
        fail("usage: [--msa <aligned.fasta>] [--args <run.args>] --out <out.tsv> "
             "<pair-msa.tsv>...");
    }
    return o;
}

struct Candidate {
    std::string pdr;  // PDR label taken from the input file name
    bool right;
    Oligo oligo;
};

std::string pdr_label(const std::string& path) {
    auto slash = path.find_last_of("/\\");
    auto name = slash == std::string::npos ? path : path.substr(slash + 1);
    const std::string suffix = ".pair-msa.tsv";
    if (name.size() > suffix.size() && name.compare(name.size() - suffix.size(),
                                                    suffix.size(), suffix) == 0) {
        name = name.substr(0, name.size() - suffix.size());
    }
    return name;
}

std::vector<std::string> split_tabs(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    std::istringstream stream(line);
    while (std::getline(stream, field, '\t')) {
        if (!field.empty() && field.back() == '\r') {
            field.pop_back();
        }
        fields.push_back(field);
    }
    return fields;
}

// Candidates are deduplicated per file on (side, start, sequence): the same
// oligo appears in many candidate pairs within one PDR.
std::vector<Candidate> read_candidates(const std::string& path) {
    std::ifstream in(path);
    if (!in) {
        fail("cannot open " + path);
    }
    std::string line;
    if (!std::getline(in, line)) {
        fail("empty file " + path);
    }
    const auto header = split_tabs(line);
    std::map<std::string, std::size_t> column;
    for (std::size_t i = 0; i < header.size(); ++i) {
        column[header[i]] = i;
    }
    for (const char* needed : {"left_start", "right_start", "left_reference_sequence",
                               "right_reference_sequence"}) {
        if (!column.count(needed)) {
            fail(path + " has no " + needed + " column; is it a pair-msa.tsv?");
        }
    }
    const auto label = pdr_label(path);
    std::set<std::tuple<bool, int, std::string>> seen;
    std::vector<Candidate> out;
    while (std::getline(in, line)) {
        if (line.empty()) {
            continue;
        }
        const auto fields = split_tabs(line);
        for (const bool right : {false, true}) {
            const auto* start_key = right ? "right_start" : "left_start";
            const auto* seq_key = right ? "right_reference_sequence" : "left_reference_sequence";
            if (fields.size() <= std::max(column[start_key], column[seq_key])) {
                fail("short row in " + path);
            }
            const auto sequence = fields[column[seq_key]];
            const auto start = as_size(fields[column[start_key]], start_key);
            if (sequence.empty()) {
                continue;
            }
            if (!seen.emplace(right, int(start), sequence).second) {
                continue;
            }
            Candidate candidate;
            candidate.pdr = label;
            candidate.right = right;
            candidate.oligo.seq = sequence;
            candidate.oligo.start = int(start);
            candidate.oligo.length = int(sequence.size());
            candidate.oligo.tm = candidate.oligo.gc = 0;
            out.push_back(std::move(candidate));
        }
    }
    return out;
}

} // namespace

int main(int argc, char** argv) try {
    const auto options = parse(argc, argv);
    Args args = options.args;
    if (!options.args_file.empty()) {
        read_args_file(options.args_file, args);
        // Flags given after --args still win.
        const Options reparsed = parse(argc, argv);
        const Args defaults;
        if (reparsed.args.pair_3prime_window != defaults.pair_3prime_window)
            args.pair_3prime_window = reparsed.args.pair_3prime_window;
        if (reparsed.args.pair_max_mismatches != defaults.pair_max_mismatches)
            args.pair_max_mismatches = reparsed.args.pair_max_mismatches;
        if (reparsed.args.pair_max_3prime_mismatches != defaults.pair_max_3prime_mismatches)
            args.pair_max_3prime_mismatches = reparsed.args.pair_max_3prime_mismatches;
        if (reparsed.args.binding_temp != defaults.binding_temp)
            args.binding_temp = reparsed.args.binding_temp;
        if (reparsed.args.dna_conc != defaults.dna_conc) args.dna_conc = reparsed.args.dna_conc;
        if (reparsed.args.mv != defaults.mv) args.mv = reparsed.args.mv;
        if (reparsed.args.dv != defaults.dv) args.dv = reparsed.args.dv;
        if (reparsed.args.dntp != defaults.dntp) args.dntp = reparsed.args.dntp;
        if (reparsed.args.temp != defaults.temp) args.temp = reparsed.args.temp;
    }
    if (!args.pair_3prime_window) {
        fail("--pair-3prime-window must be positive");
    }
    Thal::validate_dimer_range(args.binding_temp, args.binding_temp);

    // Default to the alignment the run itself used: candidate coordinates are
    // only meaningful in that exact alignment.
    std::string msa = options.msa.empty() ? args.input_file : options.msa;
    if (msa.empty()) {
        fail("no alignment: pass --msa, or --args with an input_file entry");
    }
    std::vector<std::string> labels, sequences;
    read_fasta(msa, labels, sequences);
    if (sequences.empty()) {
        fail("no sequences read from " + msa);
    }
    for (const auto& row : sequences) {
        if (row.size() != sequences.front().size()) {
            fail(msa + " is not an alignment: rows differ in length");
        }
    }
    const std::size_t records =
        options.max_records ? std::min(options.max_records, sequences.size()) : sequences.size();

    std::cerr << "alignment: " << msa << ", " << sequences.size() << " rows, using " << records
              << "; length " << sequences.front().size() << "\n"
              << "thal init T_anneal: " << args.temp << " C (structure selection, "
              << "matches the pipeline); binding evaluated at " << args.binding_temp
              << " C, " << args.dna_conc << " nM; "
              << "limits: total <= " << args.pair_max_mismatches << ", 3-prime <= "
              << args.pair_max_3prime_mismatches << " in last " << args.pair_3prime_window
              << " bases\n";

    Thal::init(options.primer3_config, args.mv, args.dv, args.dntp, args.dna_conc, args.temp);

    std::ofstream out(options.out);
    if (!out) {
        fail("cannot write " + options.out);
    }
    out << "pdr\tside\tstart\tlength\tcandidate_sequence\trecord_index\trecord_label\t"
           "known\tmismatches\tterminal_mismatches\tpasses_3prime_limit\tpasses_total_limit\t"
           "mismatch_tier_score\tdg_cal_per_mol\tfraction_bound\thas_structure\t"
           "pipeline_bound_fraction\n";
    out << std::setprecision(std::numeric_limits<double>::max_digits10);

    // The pipeline builds candidates against msa_consensus(alignment) and records
    // them in reference orientation, so every candidate sequence must reproduce the
    // consensus at its start. A failure here means the alignment does not match the
    // one the run used, which would otherwise yield plausible but meaningless
    // mismatch counts rather than an error.
    const auto consensus = msa_consensus(sequences);
    auto check_coordinates = [&](const Candidate& candidate, const std::string& path) {
        const auto& oligo = candidate.oligo;
        if (std::size_t(oligo.start) + std::size_t(oligo.length) > consensus.size() ||
            consensus.compare(oligo.start, oligo.length, oligo.seq) != 0) {
            fail("candidate " + oligo.seq + " at " + std::to_string(oligo.start) + " (" + path +
                 ") does not match the consensus of " + msa +
                 "; this alignment is not the one the run used");
        }
    };

    std::map<std::pair<std::string, std::string>, DuplexBindingResult> cache;
    std::size_t rows = 0, candidates = 0, unknown = 0, gated = 0;
    for (const auto& path : options.inputs) {
        for (const auto& candidate : read_candidates(path)) {
            ++candidates;
            check_coordinates(candidate, path);
            const auto& oligo = candidate.oligo;
            // assess_primer_variant compares in reference orientation; the binding
            // call needs physical strands (see primer_quality.cpp).
            const auto physical = candidate.right ? revcomp(oligo.seq) : oligo.seq;
            for (std::size_t i = 0; i < records; ++i) {
                const auto match =
                    assess_primer_variant(oligo, sequences[i], candidate.right,
                                          args.pair_3prime_window);
                const bool passes_3prime =
                    match.terminal_mismatches <= args.pair_max_3prime_mismatches;
                const bool passes_total = match.mismatches <= args.pair_max_mismatches;
                double dg = 0, fraction = 0;
                bool structure = false;
                if (match.known) {
                    const auto variant = sequences[i].substr(oligo.start, oligo.length);
                    const auto target = candidate.right ? variant : revcomp(variant);
                    const auto key = std::make_pair(physical, target);
                    auto found = cache.find(key);
                    if (found == cache.end()) {
                        found = cache.emplace(key, Thal::compute_target_fraction_bound(
                                                       physical, target, args.binding_temp,
                                                       args.dna_conc))
                                    .first;
                    }
                    dg = found->second.dg_cal_per_mol;
                    fraction = found->second.fraction1;
                    structure = found->second.has_structure;
                } else {
                    ++unknown;
                }
                if (match.known && !passes_3prime) {
                    ++gated;
                }
                out << candidate.pdr << '\t' << (candidate.right ? "right" : "left") << '\t'
                    << oligo.start << '\t' << oligo.length << '\t' << oligo.seq << '\t' << i
                    << '\t' << labels[i] << '\t' << (match.known ? 1 : 0) << '\t'
                    << match.mismatches << '\t' << match.terminal_mismatches << '\t'
                    << (passes_3prime ? 1 : 0) << '\t' << (passes_total ? 1 : 0) << '\t'
                    << mismatch_tier_score(match, args) << '\t';
                if (match.known) {
                    out << dg << '\t' << fraction << '\t' << (structure ? 1 : 0) << '\t'
                        << (passes_3prime ? fraction : 0.0) << '\n';
                } else {
                    out << "NA\tNA\tNA\tNA\n";
                }
                ++rows;
            }
        }
    }
    std::cerr << "candidates: " << candidates << "; rows: " << rows << "; unknown sites: "
              << unknown << "; known sites failing the 3-prime limit: " << gated
              << "; duplex calculations: " << cache.size() << "\nwrote " << options.out << "\n";
    return 0;
} catch (const std::exception& error) {
    std::cerr << "Error: " << error.what() << "\n";
    return 2;
}
