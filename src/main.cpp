#include "utility.hpp"
#include "automaton.hpp"
#include "risk_optimizer.hpp"
#include "graph.hpp"
#include "pipeline.hpp"
#include "run_log.hpp"
#include "panel_summary.hpp"

static void print_usage(const char* prog, bool all = false) {
    const Args defaults;
    std::ostringstream usage;
    usage
        << "Usage:\n"
        << "  " << prog << " -i <input> -o <output> [options]\n"
        << "\n"
        << "I/O and configuration:\n"
        << "  -i <file>         Input FASTA file or directory of .fa/.fasta files (required)\n"
        << "  -o <file>         Output file prefix (required)\n"
        << "  -r <file>         Optional background reference; omit to skip off-target search\n"
        << "  -a <file>         Optional per-position risk file; run PDR stage only\n"
        << "  --args <file>     Load saved key = value configuration\n"
        << "  --experimental    Allow experimental/ablation settings (listed in --help-all)\n"
        << "  --log-file <file>  Full plain-text run log (default <output>.log)\n"
        << "  --console-mode <auto|live|plain>  Collapse completed blocks in live terminals; auto "
           "uses plain text when redirected\n"
        << "                    Options/configurations apply in command-line order; later values "
           "override earlier ones.\n"
        << "                    Effective settings are saved to <output>.args.\n"
        << "  --separate-svgs   Also keep each figure as its own SVG (default: all figures are\n"
        << "                    combined into <output>.svg; scripts/*.py need the separate files)\n"
        << "\n"
        << "PDR / risk optimization parameters:\n"
        << "  --amplicon-min-length <int>  Amplicon min length, bp (default "
        << defaults.len_amp_min << ")\n"
        << "  --amplicon-max-length <int>  Amplicon max length, bp (default " << defaults.len_amp
        << ")\n"
        << "  --pdr-length <int>  PDR length, bp (default " << defaults.len_PDR << ")\n"
        << "  --pdr-search <fixed|midpoint>  PDR layout algorithm (default " << defaults.pdr_search
        << ")\n"
        << "  --pdr-min-candidates <int>  Exact Primer3 candidates required per PDR side (default "
        << defaults.pdr_min_candidates << ": adaptive)\n"
        << "  --pdr-objective <binding|coverage|site>  PDR cost over left/right region pairs,\n"
           "                    averaged over MSA sequences: binding = bound fraction (alias\n"
           "                    pair-binding), coverage = mismatch tiers, site = site variation\n"
           "                    (alias site-variation, needs --experimental)\n"
           "                    (default pair-binding)\n"
        << "  --pdr-top-primers <int>  Best individual candidates averaged by primer-coverage/"
           "primer-binding (default "
        << defaults.pdr_top_primers << ")\n"
        << "  --pdr-top-pairs <int>  Best pairs averaged by binding/coverage objectives (default "
        << defaults.pdr_top_pairs << ")\n"
        << "  --pdr-max-score <double>  Max PDR score (default " << defaults.u_max << ")\n"
        << "  --pdr-min-score <double>  Min PDR score (default " << defaults.u_min << ")\n"
        << "\n"
        << "Primer3 parameters:\n"
        << "  --p3-opt-size <int>     Primer optimal size (default " << defaults.p3_opt_size
        << ")\n"
        << "  --p3-min-size <int>     Primer min size (default " << defaults.p3_min_size << ")\n"
        << "  --p3-max-size <int>     Primer max size (default " << defaults.p3_max_size << ")\n"
        << "  --p3-opt-tm <double>    Primer optimal Tm (default " << defaults.p3_opt_tm << ")\n"
        << "  --p3-min-tm <double>    Primer min Tm (default " << defaults.p3_min_tm << ")\n"
        << "  --p3-max-tm <double>    Primer max Tm (default " << defaults.p3_max_tm << ")\n"
        << "  --p3-min-gc <double>    Primer min GC% (default " << defaults.p3_min_gc << ")\n"
        << "  --p3-max-gc <double>    Primer max GC% (default " << defaults.p3_max_gc << ")\n"
        << "  --candidate-min-return <int>   Shortage warning / single-mode retention floor "
           "(default "
        << defaults.num_return << ")\n"
        << "\nMSA pair filtering (after pair geometry checks):\n"
        << "  --pair-min-relative-bound <0-1>  Minimum joint binding relative to best pair "
           "(default "
        << defaults.pair_bound_relative_min << ")\n"
        << "  --pair-max-return <int>     Optional safety cap on eligible pairs kept per PDR, "
           "boundary ties kept\n"
        << "                    (default 0: no cap; every pair passing the relative bound is "
           "kept)\n"
        << "  --pair-max-mismatches <int>  Maximum mismatches per primer for joint coverage "
           "(default "
        << defaults.pair_max_mismatches << ")\n"
        << "  --pair-max-3prime-mismatches <int>  Maximum 3-prime mismatches per primer (default "
        << defaults.pair_max_3prime_mismatches << ")\n"
        << "  --pair-3prime-window <int>  Terminal window length in bases (default "
        << defaults.pair_3prime_window << ")\n"
        << "  Rank follows the PDR objective: site = joint coverage, bound fraction;\n"
        << "  binding = bound fraction, coverage score; coverage = coverage score, bound fraction.\n"
        << "  Fractions use all MSA sequences; gaps/ambiguous sites are unknown, not matches.\n"
        << "\n"
        << "Off-target search parameters:\n"
        << "  --off-target-mode <single|paired>  Filtering unit (default "
        << defaults.off_target_mode << ")\n"
        << "  --off-target-min-product <int>  Minimum predicted off-target product, bp (default "
        << defaults.off_target_amp_min << ")\n"
        << "  --off-target-max-product <int>  Maximum predicted off-target product, bp (default "
        << defaults.off_target_amp_max << ")\n"
        << "  Paired mode checks retained candidate pairs: same contig, inward-facing sites, both "
           "dG < --off-target-dg-cutoff.\n"
        << "  Chunk overlap is max product length minus one; the left site owns each product.\n"
        << "  Reference products are not automatically excluded as intended targets.\n"
        << "  --off-target-dg-cutoff, -G <double>  Off-target dG cutoff, cal/mol (default "
        << defaults.dg_thres << ")\n"
        << "  --off-target-temp <double>  Off-target scoring temperature, C (default "
        << defaults.temp << ")\n"
        << "  --off-target-max-mismatches, -H <int>  Hamming threshold (default "
        << defaults.threshold / 2 << ")\n"
        << "  --off-target-max-adjacent-mismatches <int>  Adjacent-mismatch count instead of "
           "Hamming (same units)\n"
        << "  --off-target-seed-length, -k <int>  Maximum exact seed length (default "
        << defaults.kmer_len << ")\n"
        << "  --off-target-chunk-size, -C <int>  Reference chunk size, bases (default "
        << defaults.chunk_size << ")\n"
        << "  --off-target-block-size, -B <int>  I/O block size, bytes (default "
        << defaults.block_size << ")\n"
        << "  --threads, -t <int>  Number of threads (default " << defaults.nthreads << ")\n"
        << "\n"
        << "Dimer parameters:\n"
        << "  --dimer-objectives <list>  Comma-separated sum,min-max,top-k-bound, or one cutoff "
           "objective alone (default "
        << defaults.dimer_methods << ")\n"
        << "                           Cutoff objectives: min-below-cutoff, min-affected-amplicons, "
           "min-affected-primers.\n"
        << "                           min-affected-amplicons minimizes affected targets, then "
           "total cutoff deficit.\n"
        << "                           min-affected-primers minimizes affected primer count, "
           "then maximizes the selected\n"
        << "                           pairs' template binding (minimum, then mean joint bound "
           "fraction).\n"
        << "  --dimer-final-objective <objective>  Objective supplying the final panel (default "
           "first listed)\n"
        << "  --dimer-restarts <int>  Main selection restarts per objective/pool (default "
        << defaults.dimer_restarts << ")\n"
        << "  --dimer-landscape-points <int>  Independent cutoff optimizations, 0 disables; "
           "otherwise 2..100 (default 0)\n"
        << "  --dimer-landscape-adaptive  Allocate cutoff searches adaptively around count "
           "changes\n"
        << "  --dimer-landscape-only  Run cutoff searches without main selection or "
           "selected-panel outputs\n"
        << "  --dimer-landscape-restarts <int>  Restarts per landscape cutoff (default 200)\n"
        << "  --dimer-landscape-iterations <int>  Proposals per restart per landscape cutoff "
           "(default 1000)\n"
        << "  --dimer-landscape-min-cutoff <double>  Lowest sampled cutoff in cal/mol (default "
           "-5000)\n"
        << "  --dimer-landscape-max-cutoff <double>  Highest sampled cutoff in cal/mol (default "
           "-2000)\n"
        << "  --dimer-start-prefix <path>  Seed from <path>.poolN.<objective>.primers.tsv; candidates "
           "must match\n"
        << "  --dimer-cache <directory|auto|off>  Reuse interaction energies; auto uses "
           "<output-directory>/.dpro-dimer-cache (default auto)\n"
        << "  --dimer-bad-percent <double>  Allowed worst interactions in percent [0,100), default "
        << defaults.dimer_bad_percent << "\n"
        << "  --dimer-bound-cutoff <double>  Minimize interactions whose equilibrium fraction "
           "bound exceeds this, in (0,1)\n"
        << "                           (default " << Args::default_dimer_bound_cutoff
        << " for cutoff objectives), at --dimer-min-temp and --dna (each primer);\n"
        << "                           converted once to the equivalent dG cutoff\n"
        << "  --dimer-dg-cutoff <double>  Alternative: minimize interactions strictly below this "
           "dG (cal/mol)\n"
        << "                           The later of the two cutoff options wins; both error with "
           "incompatible objectives\n"
        << "  --dimer-weight <topology|best-structure>  Dimer edge weight (default topology): "
           "effective dG\n"
        << "                           min(G_any, G_one_3prime_end - RT ln L_lin); equals G_any "
           "at L_lin = 1\n"
        << "                           best-structure (experimental; formerly any): libthal "
           "best-structure dG only\n"
        << "  --dimer-lambda-linear <double>  Weight L_lin >= 1 for one 3'-anchored (linear) "
           "dimers (default "
        << defaults.dimer_lambda_linear << ": no extra weight)\n"
        << "  --dimer-forbid-3prime-match <int>  Forbid any pool pair (or self) whose 3' ends match "
           "perfectly\n"
        << "                           over >= N nt; minimizing such pairs comes before every "
           "other objective (default "
        << defaults.dimer_forbid_3prime_match << "; 0 = off)\n"
        << "  --dimer-forbid-3prime-mismatch <int>  Forbid pairs whose 3' ends overlap over >= N nt "
           "with <= 1 mismatch (default "
        << defaults.dimer_forbid_3prime_mismatch << "; 0 = off)\n"
        << "  --dimer-min-temp <double>  Annealing window minimum in C (default "
        << defaults.dimer_temp_min.value() << ")\n"
        << "  --dimer-max-temp <double>  Annealing window maximum in C (default "
        << defaults.dimer_temp_max.value() << ")\n"
        << "                           Use equal min/max values for a single dimer temperature.\n"
        << "  --dimer-iterations <int>  Main selection proposals per restart (default "
        << defaults.iter << ")\n"
        << "  --seed, -S <int>  Random seed (default " << defaults.seed << ")\n"
        << "\n"
        << "Thermodynamic parameters:\n"
        << "  --mv <double>     Monovalent conc, mM (default " << defaults.mv << ")\n"
        << "  --dv <double>     Divalent conc, mM (default " << defaults.dv << ")\n"
        << "  --dntp <double>   dNTP conc, mM (default " << defaults.dntp << ")\n"
        << "  --dna <double>    DNA conc, nM (default " << defaults.dna_conc << ")\n"
        << "  --binding-temp <double>  Primer/target binding (annealing) temperature for pair\n"
        << "                    scoring and binding PDR objectives, C (default "
        << defaults.binding_temp << ")\n"
        << "                    Dimer, binding and off-target temperatures are independent.\n"
        << "                    Retained oligos are paired before off-target screening.\n"
        << "                    Midpoint mode filters actual product length; repeated Primer3 pair "
           "checks are disabled.\n"
        << "                    All dimer objectives select only validated pair combinations.\n"
        << "\nFixed internal settings (reported in the run log; no CLI switches):\n"
        << "  PDR forward/reverse limits: " << defaults.len_fu << "/" << defaults.len_ru << " bp\n"
        << "  Dimer SA: configurable restarts and proposals/restart, initial temperature 1000 "
           "(1 for cutoff counts),\n"
        << "            exponential cooling toward 1e-6; each objective resets to --seed.\n"
        << "  Dimer objectives score each primer's self-dimer like a pair. Higher dG is better.\n"
        << "  top-k-bound uses k=floor(edges * percent/100), then maximizes rank k+1.\n"
        << "  Final dimer labels use the dimer cutoff as dG, or -3000 cal/mol for other objectives.\n"
        << "  BED columns 8-12 contain dimer status, partner count, worst bad dG, cutoff, partner "
           "names.\n"
        << "  .bad-dimers.tsv lists selected pairs below that cutoff; orange primer outlines mark "
           "them in the SVG.\n"
        << "  Saved args store off_target_max_mismatches or off_target_max_adjacent_mismatches.\n"
        << "\nOptional region expansion:\n"
        << "  --pdr-expansion   Expand affected/bottleneck regions, filter new pairs and rerun "
           "selection (default on in full midpoint mode)\n"
        << "  --no-pdr-expansion  Disable expansion explicitly\n"
        << "  --pdr-expansion-bases <int>  Extra bases per edge of affected/bottleneck PDRs, "
           "bounded by alternating-pool layout (default 20)\n"
        << "  --pdr-expansion-rounds <1..5>  Maximum cumulative expansion passes; stop on no "
           "accepted improvement (default 1)\n"
        << "  --pdr-expansion-binding-rounds <0..10>  Once the panel is clean: binary-search the "
           "largest relative\n"
        << "                           binding floor tau (from --pair-min-relative-bound to 1) "
           "with a clean panel,\n"
        << "                           then widen PDRs blocking tau + resolution; at most this many "
           "widenings (default 0 = off)\n"
        << "  --pdr-expansion-binding-resolution <(0,1)>  Binary-search resolution of tau "
           "(default 0.05)\n"
        << "  Original candidates are retained; final layout and configured objective are "
           "checked.\n"
        << "\nOther:\n"
        << "  -h, --help        Show common options; --help-all shows all options\n"
        << "\n";
    if (all) {
        std::cerr
            << usage.str()
            << "Deprecated spellings (accepted with a warning):\n"
            << "  --p3-num-return           -> --candidate-min-return\n"
            << "  --amplicon-min, -Lx       -> --amplicon-min-length\n"
            << "  --amplicon-max, -Ln       -> --amplicon-max-length\n"
            << "  -Lp                       -> --pdr-length\n"
            << "  -Ux                       -> --pdr-max-score\n"
            << "  -Un                       -> --pdr-min-score\n"
            << "  --pair-bound-relative-min -> --pair-min-relative-bound\n"
            << "  --off-target-amp-min      -> --off-target-min-product\n"
            << "  --off-target-amp-max      -> --off-target-max-product\n"
            << "  --temp                    -> --off-target-temp\n"
            << "  -H2                       -> --off-target-max-adjacent-mismatches\n"
            << "  --dimer-methods           -> --dimer-objectives\n"
            << "  --dimer-select            -> --dimer-final-objective\n"
            << "  --dimer-temp-min          -> --dimer-min-temp\n"
            << "  --dimer-temp-max          -> --dimer-max-temp\n"
            << "  --dimer-landscape-min     -> --dimer-landscape-min-cutoff\n"
            << "  --dimer-landscape-max     -> --dimer-landscape-max-cutoff\n"
            << "  --landscape-only          -> --dimer-landscape-only\n"
            << "  --expand-affected-pdrs    -> --pdr-expansion\n"
            << "  --no-expand-affected-pdrs -> --no-pdr-expansion\n"
            << "  -I N                      -> --dimer-iterations 5N (-I counted proposals in fifths)\n"
            << "  --dimer-rounds            -> ignored (dimer refinement rounds were removed)\n"
            << "  --dimer-self-filter       -> ignored (self-dimers are scored in the dimer "
               "objectives)\n"
            << "  --dimer-lambda-amplifiable, --dimer-min-overlap, --dimer-overhang-tolerance\n"
            << "                            -> ignored (3'-3' overlaps use the forbid rules)\n"
            << "  --pair-keep-percent, --pair-min-return -> ignored (relative bound; cap with "
               "--pair-max-return)\n"
            << "  Saved .args files with the old keys still load.\n"
            << "\nExperimental settings (rejected unless --experimental is given):\n"
            << "  -a, --pdr-search fixed,\n"
            << "  --pdr-objective site-variation|primer-coverage|primer-binding,\n"
            << "  --pdr-top-primers, --pdr-min-candidates, --pdr-max-score, --pdr-min-score,\n"
            << "  --off-target-mode single, --off-target-seed-length,\n"
            << "  --off-target-max-adjacent-mismatches, --off-target-chunk-size,\n"
            << "  --off-target-block-size, --dimer-objectives other than min-affected-primers,\n"
            << "  --dimer-final-objective, --dimer-bad-percent, --dimer-start-prefix,\n"
            << "  --dimer-weight best-structure and --dimer-landscape-*.\n"
            << "  A setting counts as used when it differs from its default. Runs that use\n"
            << "  them report it in the run log and save experimental = 1 in <output>.args.\n";
        return;
    }
    // Keep common controls concise; the full inventory remains available above.
    const std::vector<std::string> advanced = {"  -a ",
                                               "--pdr-search",
                                               "--pdr-min-candidates",
                                               "--pdr-objective",
                                               "--pdr-top-primers",
                                               "--pdr-top-pairs",
                                               "--pdr-max-score",
                                               "--pdr-min-score",
                                               "--candidate-min-return",
                                               "--dimer-final-objective",
                                               "--dimer-start-prefix",
                                               "--dimer-bad-percent",
                                               "--off-target-max-adjacent-mismatches",
                                               "--off-target-seed-length",
                                               "--off-target-chunk-size",
                                               "--off-target-block-size",
                                               "--dimer-landscape"};
    std::istringstream lines(usage.str());
    std::string line;
    bool hidden_option = false;
    while (std::getline(lines, line)) {
        if (line == "Fixed internal settings (reported in the run log; no CLI switches):") {
            while (std::getline(lines, line) && !line.empty()) {
            }
            continue;
        }
        // Indented continuation lines belong to the option above them.
        const bool continuation = line.rfind("                    ", 0) == 0;
        bool hidden = continuation && hidden_option;
        for (const auto& flag : advanced) {
            if (line.find(flag) != std::string::npos) {
                hidden = true;
            }
        }
        if (!continuation) {
            hidden_option = hidden;
        }
        if (!hidden) {
            std::cerr << line << '\n';
        }
    }
    std::cerr << "\nExperimental settings (fixed layout, single off-target mode, comparison "
                 "objectives,\n"
              << "cutoff landscapes) require --experimental; they and compatibility aliases are "
                 "documented\n"
              << "in --help-all.\n";
}

static bool is_flag(const char* s, const char* shortf, const char* longf = nullptr) {
    if (!s) {
        return false;
    }
    if (shortf && std::strcmp(s, shortf) == 0) {
        return true;
    }
    if (longf && std::strcmp(s, longf) == 0) {
        return true;
    }
    return false;
}

// Deprecation notices are collected while the command line is echoed and printed
// after it, so they do not interleave with the echoed arguments.
static std::vector<std::string> deprecation_warnings;

// Matches the preferred long name, silent short aliases, or deprecated spellings
// (which warn and point to the preferred name).
static bool match_option(const char* cur, const char* preferred,
                         std::initializer_list<const char*> aliases = {},
                         std::initializer_list<const char*> deprecated = {}) {
    if (!cur) {
        return false;
    }
    if (std::strcmp(cur, preferred) == 0) {
        return true;
    }
    for (const char* alias : aliases) {
        if (std::strcmp(cur, alias) == 0) {
            return true;
        }
    }
    for (const char* old : deprecated) {
        if (std::strcmp(cur, old) == 0) {
            deprecation_warnings.push_back(std::string(old) + " is deprecated; use " + preferred);
            return true;
        }
    }
    return false;
}

static const char* require_value(int& i, int argc, char** argv, const char* opt) {
    if (i + 1 >= argc) {
        throw std::runtime_error(std::string("Missing value for option: ") + opt);
    }
    return argv[++i];
}

static std::size_t require_integer(int& i, int argc, char** argv, const char* opt) {
    const char* v = require_value(i, argc, argv, opt);
    try {
        if (v[0] == '-') {
            throw std::runtime_error("must be nonnegative");
        }
        std::size_t pos = 0;
        std::size_t tmp = std::stoull(v, &pos);
        if (pos != std::strlen(v)) {
            throw std::runtime_error("contains non-numeric characters");
        }
        return tmp;
    } catch (const std::exception& e) {
        throw std::runtime_error(std::string("Invalid number for ") + opt + ": " + v + " (" +
                                 e.what() + ")");
    }
}

static double require_numeric(int& i, int argc, char** argv, const char* opt) {
    const char* v = require_value(i, argc, argv, opt);
    try {
        std::size_t pos = 0;
        double tmp = std::stod(v, &pos);
        if (pos != std::strlen(v)) {
            throw std::runtime_error("contains non-numeric characters");
        }
        return tmp;
    } catch (const std::exception& e) {
        throw std::runtime_error(std::string("Invalid number for ") + opt + ": " + v + " (" +
                                 e.what() + ")");
    }
}

struct ParseState {
    bool expansion_explicit = false;
    bool objective_explicit = false;
};

static Args parse_args_file(const std::string& path, Args a, ParseState& state) {
    std::ifstream f(path);
    if (!f) {
        throw std::runtime_error("Cannot open args file: " + path);
    }

    std::string line;
    while (std::getline(f, line)) {
        // strip comments and blank lines
        auto pos = line.find('#');
        if (pos != std::string::npos) {
            line = line.substr(0, pos);
        }
        if (line.find_first_not_of(" \t\r\n") == std::string::npos) {
            continue;
        }

        std::istringstream ss(line);
        std::string key, eq, val;
        if (!(ss >> key >> eq) || eq != "=") {
            throw std::runtime_error("Malformed args file line: " + line);
        }
        std::getline(ss, val);
        const auto first_value = val.find_first_not_of(" \t\r\n");
        if (first_value == std::string::npos) {
            throw std::runtime_error("Missing args file value: " + key);
        }
        val = val.substr(first_value, val.find_last_not_of(" \t\r\n") - first_value + 1);

        // Keys written before the option-name revision load under their new names.
        // The legacy iter key (main budget / 5) and threshold/threshold_mode are
        // handled separately below because their values are encoded differently.
        static const std::map<std::string, std::string> legacy_keys = {
            {"len_amp", "amplicon_max_length"},
            {"len_amp_min", "amplicon_min_length"},
            {"len_PDR", "pdr_length"},
            {"u_max", "pdr_max_score"},
            {"u_min", "pdr_min_score"},
            {"off_target_amp_min", "off_target_min_product"},
            {"off_target_amp_max", "off_target_max_product"},
            {"kmer_len", "off_target_seed_length"},
            {"nthreads", "threads"},
            {"chunk_size", "off_target_chunk_size"},
            {"block_size", "off_target_block_size"},
            {"dg_thres", "off_target_dg_cutoff"},
            {"temp", "off_target_temp"},
            {"dna_conc", "dna"},
            {"pair_bound_relative_min", "pair_min_relative_bound"},
            {"dimer_methods", "dimer_objectives"},
            {"dimer_select", "dimer_final_objective"},
            {"expand_affected_pdrs", "pdr_expansion"},
            {"landscape_only", "dimer_landscape_only"},
            {"dimer_landscape_min", "dimer_landscape_min_cutoff"},
            {"dimer_landscape_max", "dimer_landscape_max_cutoff"},
            {"dimer_temp_min", "dimer_min_temp"},
            {"dimer_temp_max", "dimer_max_temp"},
            {"num_return", "candidate_min_return"},
        };
        if (const auto legacy = legacy_keys.find(key); legacy != legacy_keys.end()) {
            key = legacy->second;
        }

        if (key == "experimental") {
            if (val != "0" && val != "1") {
                throw std::runtime_error("Invalid experimental");
            }
            a.experimental = val == "1";
        } else if (key == "input_file") {
            a.input_file = val;
        } else if (key == "output_file") {
            a.output_file = val;
        } else if (key == "log_file") {
            a.log_file = val;
        } else if (key == "console_mode") {
            a.console_mode = val;
        } else if (key == "separate_svgs") {
            if (val != "0" && val != "1") {
                throw std::runtime_error("Invalid separate_svgs");
            }
            a.separate_svgs = val == "1";
        } else if (key == "rate_file") {
            a.rate_file = val;
        } else if (key == "ref_file") {
            a.ref_file = val;
        } else if (key == "seed") {
            a.seed = std::stoull(val);
        } else if (key == "amplicon_max_length") {
            a.len_amp = std::stoull(val);
        } else if (key == "amplicon_min_length") {
            a.len_amp_min = std::stoull(val);
        } else if (key == "pdr_length") {
            a.len_PDR = std::stoull(val);
        } else if (key == "pdr_search") {
            a.pdr_search = val;
        } else if (key == "baseline") {
            a.baseline = val;
        } else if (key == "pdr_objective") {
            a.pdr_objective = val;
            state.objective_explicit = true;
        } else if (key == "pdr_top_primers") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid --pdr-top-primers in args file");
            }
            a.pdr_top_primers = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid --pdr-top-primers in args file");
            }
        } else if (key == "pdr_top_pairs") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid --pdr-top-pairs in args file");
            }
            a.pdr_top_pairs = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid --pdr-top-pairs in args file");
            }
        } else if (key == "pdr_min_candidates") {
            a.pdr_min_candidates = std::stoull(val);
        } else if (key == "pdr_coverage_deficit") {
            std::cerr << "Warning: removed config key pdr_coverage_deficit is ignored; PDR "
                         "variation precheck is disabled\n";
        } else if (key == "pdr_max_score") {
            a.u_max = std::stod(val);
        } else if (key == "pdr_min_score") {
            a.u_min = std::stod(val);
        } else if (key == "dimer_iterations") {
            a.iter = std::stoull(val);
        } else if (key == "iter") {
            // Legacy key: main selection used 5 * iter proposals per restart.
            a.iter = std::stoull(val) * 5;
        } else if (key == "off_target_mode") {
            a.off_target_mode = val;
        } else if (key == "off_target_min_product") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid off_target_min_product in args file");
            }
            a.off_target_amp_min = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid off_target_min_product in args file");
            }
        } else if (key == "off_target_max_product") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid off_target_max_product in args file");
            }
            a.off_target_amp_max = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid off_target_max_product in args file");
            }
        } else if (key == "off_target_seed_length") {
            a.kmer_len = std::stoull(val);
        } else if (key == "off_target_max_mismatches") {
            a.threshold = std::stoull(val) * 2;
        } else if (key == "off_target_max_adjacent_mismatches") {
            a.threshold = std::stoull(val) * 2 + 1;
        } else if (key == "threshold") {
            a.threshold = std::stoull(val) * 2 + a.threshold % 2;
        } else if (key == "threshold_mode") {
            if (val != "standard" && val != "adjacent") {
                throw std::runtime_error("threshold_mode must be standard or adjacent");
            }
            a.threshold = (a.threshold / 2) * 2 + (val == "adjacent" ? 1 : 0);
        } else if (key == "threads") {
            a.nthreads = std::stoull(val);
        } else if (key == "off_target_block_size") {
            a.block_size = std::stoull(val);
        } else if (key == "off_target_chunk_size") {
            a.chunk_size = std::stoull(val);
        } else if (key == "off_target_dg_cutoff") {
            a.dg_thres = std::stod(val);
        } else if (key == "mv") {
            a.mv = std::stod(val);
        } else if (key == "dv") {
            a.dv = std::stod(val);
        } else if (key == "dntp") {
            a.dntp = std::stod(val);
        } else if (key == "dna") {
            a.dna_conc = std::stod(val);
        } else if (key == "off_target_temp") {
            a.temp = std::stod(val);
        } else if (key == "binding_temp") {
            a.binding_temp = std::stod(val);
        } else if (key == "pdr_expansion_binding_resolution") {
            std::size_t consumed = 0;
            a.pdr_expansion_binding_resolution = std::stod(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid pdr_expansion_binding_resolution in args file");
            }
        } else if (key == "pair_min_relative_bound") {
            std::size_t consumed = 0;
            a.pair_bound_relative_min = std::stod(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid pair_min_relative_bound in args file");
            }
        } else if (key == "pair_keep_percent" || key == "pair_min_return") {
            std::cerr << "Warning: deprecated config key " << key
                      << " is ignored (pairs passing --pair-min-relative-bound are kept; "
                         "--pair-max-return caps them)\n";
        } else if (key == "pair_max_return") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid --pair-max-return in args file");
            }
            a.pair_max_return = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid --pair-max-return in args file");
            }
        } else if (key == "pair_max_mismatches") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid --pair-max-mismatches in args file");
            }
            a.pair_max_mismatches = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid --pair-max-mismatches in args file");
            }
        } else if (key == "pair_max_3prime_mismatches") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid --pair-max-3prime-mismatches in args file");
            }
            a.pair_max_3prime_mismatches = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid --pair-max-3prime-mismatches in args file");
            }
        } else if (key == "pair_3prime_window") {
            std::size_t consumed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid --pair-3prime-window in args file");
            }
            a.pair_3prime_window = std::stoull(val, &consumed);
            if (consumed != val.size()) {
                throw std::runtime_error("Invalid --pair-3prime-window in args file");
            }
        } else if (key == "dimer_objectives") {
            a.dimer_methods = val;
        } else if (key == "pdr_expansion") {
            if (val != "0" && val != "1") {
                throw std::runtime_error("Invalid pdr_expansion");
            }
            a.expand_affected_pdrs = val == "1";
            state.expansion_explicit = true;
        } else if (key == "pdr_expansion_bases" || key == "pdr_expansion_rounds" ||
                   key == "pdr_expansion_binding_rounds") {
            std::size_t parsed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid " + key);
            }
            const auto value = std::stoull(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid " + key);
            }
            if (key == "pdr_expansion_bases") {
                a.pdr_expansion_bases = value;
            } else if (key == "pdr_expansion_rounds") {
                a.pdr_expansion_rounds = value;
            } else {
                a.pdr_expansion_binding_rounds = value;
            }
        } else if (key == "dimer_landscape_only") {
            if (val != "0" && val != "1") {
                throw std::runtime_error("Invalid dimer_landscape_only");
            }
            a.landscape_only = val == "1";
        } else if (key == "dimer_landscape_adaptive") {
            if (val != "0" && val != "1") {
                throw std::runtime_error("Invalid dimer_landscape_adaptive");
            }
            a.dimer_landscape_adaptive = val == "1";
        } else if (key == "dimer_start_prefix") {
            a.dimer_start_prefix = val;
        } else if (key == "dimer_cache") {
            a.dimer_cache = val;
        } else if (key == "dimer_restarts" || key == "dimer_landscape_restarts" ||
                   key == "dimer_landscape_iterations") {
            std::size_t parsed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid " + key);
            }
            const auto value = std::stoull(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid " + key);
            }
            if (key == "dimer_restarts") {
                a.dimer_restarts = value;
            } else if (key == "dimer_landscape_restarts") {
                a.dimer_landscape_restarts = value;
            } else {
                a.dimer_landscape_iterations = value;
            }
        } else if (key == "dimer_rounds") {
            std::cerr << "Warning: deprecated config key dimer_rounds is ignored (dimer "
                         "refinement rounds were removed)\n";
        } else if (key == "dimer_landscape_points") {
            std::size_t parsed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid " + key);
            }
            const auto value = std::stoull(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid " + key);
            }
            a.dimer_landscape_points = value;
        } else if (key == "dimer_landscape_min_cutoff" || key == "dimer_landscape_max_cutoff") {
            std::size_t parsed = 0;
            const double value = std::stod(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid " + key);
            }
            if (key == "dimer_landscape_min_cutoff") {
                a.dimer_landscape_min = value;
            } else {
                a.dimer_landscape_max = value;
            }
        } else if (key == "dimer_final_objective") {
            a.dimer_select = val;
        } else if (key == "dimer_bad_percent") {
            std::size_t parsed = 0;
            a.dimer_bad_percent = std::stod(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid --dimer-bad-percent in args file");
            }
        } else if (key == "dimer_dg_cutoff") {
            std::size_t parsed = 0;
            a.dimer_dg_cutoff = std::stod(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid --dimer-dg-cutoff in args file");
            }
            a.dimer_bound_cutoff.reset();
        } else if (key == "dimer_bound_cutoff") {
            std::size_t parsed = 0;
            a.dimer_bound_cutoff = std::stod(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid --dimer-bound-cutoff in args file");
            }
            a.dimer_dg_cutoff.reset();
        } else if (key == "dimer_weight") {
            a.dimer_weight = val;
        } else if (key == "dimer_lambda_linear") {
            std::size_t parsed = 0;
            a.dimer_lambda_linear = std::stod(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid --dimer-lambda-linear in args file");
            }
        } else if (key == "dimer_lambda_amplifiable" || key == "dimer_min_overlap" ||
                   key == "dimer_overhang_tolerance") {
            std::cerr << "Warning: deprecated config key " << key
                      << " is ignored (3'-3' overlaps are handled by "
                         "dimer_forbid_3prime_match/dimer_forbid_3prime_mismatch)\n";
        } else if (key == "dimer_self_filter") {
            std::cerr << "Warning: deprecated config key dimer_self_filter is ignored "
                         "(self-dimers are scored in the dimer objectives)\n";
        } else if (key == "dimer_forbid_3prime_match" || key == "dimer_forbid_3prime_mismatch") {
            std::size_t parsed = 0;
            if (val.empty() || val[0] == '-') {
                throw std::runtime_error("Invalid " + key + " in args file");
            }
            const auto value = std::stoull(val, &parsed);
            if (parsed != val.size()) {
                throw std::runtime_error("Invalid " + key + " in args file");
            }
            (key == "dimer_forbid_3prime_match" ? a.dimer_forbid_3prime_match
                                                : a.dimer_forbid_3prime_mismatch) = value;
        } else if (key == "dimer_min_temp") {
            a.dimer_temp_min = std::stod(val);
        } else if (key == "dimer_max_temp") {
            a.dimer_temp_max = std::stod(val);
        } else if (key == "p3_opt_size") {
            a.p3_opt_size = std::stoull(val);
        } else if (key == "p3_min_size") {
            a.p3_min_size = std::stoull(val);
        } else if (key == "p3_max_size") {
            a.p3_max_size = std::stoull(val);
        } else if (key == "p3_opt_tm") {
            a.p3_opt_tm = std::stod(val);
        } else if (key == "p3_min_tm") {
            a.p3_min_tm = std::stod(val);
        } else if (key == "p3_max_tm") {
            a.p3_max_tm = std::stod(val);
        } else if (key == "p3_min_gc") {
            a.p3_min_gc = std::stod(val);
        } else if (key == "p3_max_gc") {
            a.p3_max_gc = std::stod(val);
        } else if (key == "candidate_min_return") {
            a.num_return = std::stoull(val);
        } else if (key == "p3_weighted_keep_percent") {
            std::cerr << "Warning: deprecated config key p3_weighted_keep_percent is ignored\n";
        } else {
            throw std::runtime_error("Unknown key in args file: " + key);
        }
    }
    return a;
}

static void save_args(const Args& a, const std::string& path) {
    std::ofstream f(path);
    if (!f) {
        throw std::runtime_error("Cannot open args save file: " + path);
    }

    auto now = std::chrono::system_clock::now();
    auto t = std::chrono::system_clock::to_time_t(now);
    f << "# Saved args -- " << std::ctime(&t);
    f << std::setprecision(std::numeric_limits<double>::max_digits10);

    f << "experimental = " << a.experimental << "\n";
    f << "\n# I/O\n";
    f << "input_file  = " << a.input_file << "\n";
    f << "output_file = " << a.output_file << "\n";
    if (!a.log_file.empty()) {
        f << "log_file = " << a.log_file << "\n";
    }
    f << "console_mode = " << a.console_mode << "\n";
    f << "separate_svgs = " << a.separate_svgs << "\n";
    if (!a.ref_file.empty()) {
        f << "ref_file    = " << a.ref_file << "\n";
    }

    if (!a.rate_file.empty()) {
        f << "rate_file = " << a.rate_file << "\n";
    }

    f << "\n# PDR\n";
    f << "amplicon_min_length = " << a.len_amp_min << "\n";
    f << "amplicon_max_length = " << a.len_amp << "\n";
    f << "pdr_length  = " << a.len_PDR << "\n";
    f << "pdr_search  = " << a.pdr_search << "\n";
    f << "baseline = " << a.baseline << "\n";
    f << "pdr_objective = " << a.pdr_objective << "\n";
    f << "pdr_top_primers = " << a.pdr_top_primers << "\n";
    f << "pdr_top_pairs = " << a.pdr_top_pairs << "\n";
    f << "pdr_min_candidates = " << a.pdr_min_candidates << "\n";
    f << "pdr_max_score = " << a.u_max << "\n";
    f << "pdr_min_score = " << a.u_min << "\n";
    f << "seed        = " << a.seed << "\n";

    f << "\n# MSA pair filtering\n";
    f << "pair_min_relative_bound = " << a.pair_bound_relative_min << "\n";
    f << "pair_max_return = " << a.pair_max_return << "\n";
    f << "pair_max_mismatches = " << a.pair_max_mismatches << "\n";
    f << "pair_max_3prime_mismatches = " << a.pair_max_3prime_mismatches << "\n";
    f << "pair_3prime_window = " << a.pair_3prime_window << "\n";

    f << "\n# Dimer\n";
    f << "dimer_iterations = " << a.iter << "\n";
    f << "dimer_restarts = " << a.dimer_restarts << "\n";
    f << "dimer_objectives = " << a.dimer_methods << "\n";
    f << "pdr_expansion = " << a.expand_affected_pdrs << "\n";
    f << "pdr_expansion_bases = " << a.pdr_expansion_bases << "\n";
    f << "pdr_expansion_rounds = " << a.pdr_expansion_rounds << "\n";
    f << "pdr_expansion_binding_rounds = " << a.pdr_expansion_binding_rounds << "\n";
    f << "pdr_expansion_binding_resolution = " << a.pdr_expansion_binding_resolution << "\n";
    f << "dimer_landscape_points = " << a.dimer_landscape_points << "\n";
    f << "dimer_landscape_adaptive = " << a.dimer_landscape_adaptive << "\n";
    f << "dimer_landscape_only = " << a.landscape_only << "\n";
    f << "dimer_landscape_restarts = " << a.dimer_landscape_restarts << "\n";
    f << "dimer_landscape_iterations = " << a.dimer_landscape_iterations << "\n";
    f << std::setprecision(std::numeric_limits<double>::max_digits10);
    f << "dimer_landscape_min_cutoff = " << a.dimer_landscape_min << "\n";
    f << "dimer_landscape_max_cutoff = " << a.dimer_landscape_max << "\n";
    if (!a.dimer_start_prefix.empty()) {
        f << "dimer_start_prefix = " << a.dimer_start_prefix << "\n";
    }
    f << "dimer_cache = " << a.dimer_cache << "\n";
    if (!a.dimer_select.empty()) {
        f << "dimer_final_objective = " << a.dimer_select << "\n";
    }
    f << "dimer_bad_percent = " << std::setprecision(std::numeric_limits<double>::max_digits10)
      << a.dimer_bad_percent << "\n";
    if (a.dimer_bound_cutoff) {
        // The dG cutoff is derived from this at run time; saving only the source
        // keeps a reloaded run independent of key order.
        f << "dimer_bound_cutoff = " << *a.dimer_bound_cutoff << "\n";
    } else if (a.dimer_dg_cutoff) {
        f << "dimer_dg_cutoff = " << *a.dimer_dg_cutoff << "\n";
    }
    f << "dimer_weight = " << a.dimer_weight << "\n";
    if (a.dimer_weight == "topology") {
        f << "dimer_lambda_linear = " << a.dimer_lambda_linear << "\n";
    }
    f << "dimer_forbid_3prime_match = " << a.dimer_forbid_3prime_match << "\n";
    f << "dimer_forbid_3prime_mismatch = " << a.dimer_forbid_3prime_mismatch << "\n";
    if (a.dimer_temp_min) {
        f << "dimer_min_temp = " << *a.dimer_temp_min << "\n";
    }
    if (a.dimer_temp_max) {
        f << "dimer_max_temp = " << *a.dimer_temp_max << "\n";
    }

    f << "\n# Off-target search\n";
    f << "off_target_mode = " << a.off_target_mode << "\n";
    f << "off_target_min_product = " << a.off_target_amp_min << "\n";
    f << "off_target_max_product = " << a.off_target_amp_max << "\n";
    f << "off_target_dg_cutoff = " << a.dg_thres << "\n";
    f << "off_target_temp = " << a.temp << "\n";
    f << "off_target_seed_length = " << a.kmer_len << "\n";
    f << (a.threshold % 2 ? "off_target_max_adjacent_mismatches = "
                          : "off_target_max_mismatches = ")
      << a.threshold / 2 << "\n";
    f << "off_target_chunk_size = " << a.chunk_size << "\n";
    f << "off_target_block_size = " << a.block_size << "\n";
    f << "threads     = " << a.nthreads << "\n";

    f << "\n# Thermodynamics\n";
    f << "mv          = " << a.mv << "\n";
    f << "dv          = " << a.dv << "\n";
    f << "dntp        = " << a.dntp << "\n";
    f << "dna         = " << a.dna_conc << "\n";
    f << "binding_temp = " << a.binding_temp << "\n";

    f << "\n# Primer3\n";
    f << "p3_opt_size = " << a.p3_opt_size << "\n";
    f << "p3_min_size = " << a.p3_min_size << "\n";
    f << "p3_max_size = " << a.p3_max_size << "\n";
    f << "p3_opt_tm   = " << a.p3_opt_tm << "\n";
    f << "p3_min_tm   = " << a.p3_min_tm << "\n";
    f << "p3_max_tm   = " << a.p3_max_tm << "\n";
    f << "p3_min_gc   = " << a.p3_min_gc << "\n";
    f << "p3_max_gc   = " << a.p3_max_gc << "\n";
    f << "candidate_min_return = " << a.num_return << "\n";
}

// Settings outside the standard method: comparison/ablation objectives, legacy
// layouts and modes, cutoff-landscape analysis and internal tuning knobs. A
// setting counts as used when its final value differs from the default, so
// saved .args files (which list every key) are judged by content, not presence.
static std::vector<std::string> experimental_settings(const Args& a) {
    const Args d;
    std::vector<std::string> used;
    auto check = [&](bool changed, const std::string& setting) {
        if (changed) {
            used.push_back(setting);
        }
    };
    check(!a.rate_file.empty(), "-a (precomputed site-risk, PDR-only mode)");
    check(a.pdr_search != d.pdr_search, "--pdr-search " + a.pdr_search);
    check(a.pdr_objective == "site-variation" || a.pdr_objective == "primer-coverage" ||
              a.pdr_objective == "primer-binding",
          "--pdr-objective " + a.pdr_objective);
    check(a.pdr_top_primers != d.pdr_top_primers, "--pdr-top-primers");
    check(a.pdr_min_candidates != d.pdr_min_candidates, "--pdr-min-candidates");
    check(a.u_max != d.u_max || a.u_min != d.u_min, "--pdr-max-score/--pdr-min-score");
    check(a.off_target_mode != d.off_target_mode, "--off-target-mode " + a.off_target_mode);
    check(a.kmer_len != d.kmer_len, "--off-target-seed-length");
    check(a.threshold % 2 == 1, "--off-target-max-adjacent-mismatches");
    check(a.chunk_size != d.chunk_size || a.block_size != d.block_size, "--off-target-chunk-size/--off-target-block-size");
    check(a.dimer_methods != d.dimer_methods, "--dimer-objectives " + a.dimer_methods);
    check(!a.dimer_select.empty() && a.dimer_select != a.dimer_methods,
          "--dimer-final-objective " + a.dimer_select);
    check(a.dimer_bad_percent != d.dimer_bad_percent, "--dimer-bad-percent");
    check(a.dimer_weight == "best-structure", "--dimer-weight best-structure");
    check(!a.dimer_start_prefix.empty(), "--dimer-start-prefix");
    check(a.dimer_landscape_points != d.dimer_landscape_points || a.dimer_landscape_adaptive ||
              a.landscape_only || a.dimer_landscape_restarts != d.dimer_landscape_restarts ||
              a.dimer_landscape_iterations != d.dimer_landscape_iterations ||
              a.dimer_landscape_min != d.dimer_landscape_min ||
              a.dimer_landscape_max != d.dimer_landscape_max,
          "--dimer-landscape-*");
    return used;
}

static std::string join_settings(const std::vector<std::string>& settings) {
    std::string out;
    for (std::size_t i = 0; i < settings.size(); ++i) {
        out += (i ? ", " : "") + settings[i];
    }
    return out;
}

static Args parse_args(int argc, char** argv) {
    Args a;
    std::vector<std::string> loaded_args_files;
    ParseState state;

    // Print command line start
    std::cout << "\nCommand executed:" << std::endl;
    std::cout << argv[0];

    for (int i = 1; i < argc; ++i) {
        const char* cur = argv[i];

        // Print current argument with formatting
        std::cout << " \\" << std::endl << "  " << cur;

        if (is_flag(cur, "-h", "--help") || is_flag(cur, "--help-all")) {
            a.help_all = is_flag(cur, "--help-all");
            a.help = true;
            std::cout << std::endl << std::endl;
            return a;
        } else if (is_flag(cur, "--args")) {
            const char* path = require_value(i, argc, argv, "--args");
            a = parse_args_file(path, a, state);
            loaded_args_files.push_back(path);
            std::cout << " " << path << "  # Args file";
        } else if (is_flag(cur, "--experimental")) {
            a.experimental = true;
            std::cout << "  # Experimental settings allowed";
        } else if (is_flag(cur, "--log-file")) {
            a.log_file = require_value(i, argc, argv, "--log-file");
        } else if (is_flag(cur, "--console-mode")) {
            a.console_mode = require_value(i, argc, argv, "--console-mode");
        } else if (is_flag(cur, "--separate-svgs")) {
            a.separate_svgs = true;
        } else if (is_flag(cur, "-i")) {
            a.input_file = require_value(i, argc, argv, "-i");
            std::cout << " " << a.input_file << "  # Input file";
        } else if (is_flag(cur, "-o")) {
            a.output_file = require_value(i, argc, argv, "-o");
            std::cout << " " << a.output_file << "  # Output file";
        } else if (is_flag(cur, "-r")) {
            a.ref_file = require_value(i, argc, argv, "-r");
            std::cout << " " << a.ref_file << "  # Reference file";
        } else if (is_flag(cur, "-a")) {
            a.rate_file = require_value(i, argc, argv, "-a");
            std::cout << " " << a.rate_file << "  # Rate file";
        } else if (is_flag(cur, "--off-target-mode")) {
            a.off_target_mode = require_value(i, argc, argv, "--off-target-mode");
            std::cout << " " << a.off_target_mode;
        } else if (match_option(cur, "--off-target-min-product", {}, {"--off-target-amp-min"})) {
            a.off_target_amp_min = require_integer(i, argc, argv, "--off-target-min-product");
            std::cout << " " << a.off_target_amp_min;
        } else if (match_option(cur, "--off-target-max-product", {}, {"--off-target-amp-max"})) {
            a.off_target_amp_max = require_integer(i, argc, argv, "--off-target-max-product");
            std::cout << " " << a.off_target_amp_max;
        } else if (match_option(cur, "--off-target-seed-length", {"-k"})) {
            a.kmer_len = require_integer(i, argc, argv, "--off-target-seed-length");
            std::cout << " " << a.kmer_len << "  # Kmer length";
        } else if (match_option(cur, "--off-target-max-mismatches", {"-H"})) {
            a.threshold = require_integer(i, argc, argv, "--off-target-max-mismatches") * 2;
            std::cout << " " << (a.threshold / 2) << "  # Hamming threshold";
        } else if (match_option(cur, "--off-target-max-adjacent-mismatches", {}, {"-H2"})) {
            a.threshold = require_integer(i, argc, argv, "--off-target-max-adjacent-mismatches") * 2 + 1;
            std::cout << " " << ((a.threshold - 1) / 2) << "  # Hamming threshold (odd)";
        } else if (match_option(cur, "--threads", {"-t"})) {
            a.nthreads = require_integer(i, argc, argv, "--threads");
            std::cout << " " << a.nthreads << "  # Threads";
        } else if (match_option(cur, "--off-target-chunk-size", {"-C"})) {
            a.chunk_size = require_integer(i, argc, argv, "--off-target-chunk-size");
            std::cout << " " << a.chunk_size << "  # Chunk size";
        } else if (match_option(cur, "--off-target-block-size", {"-B"})) {
            a.block_size = require_integer(i, argc, argv, "--off-target-block-size");
            std::cout << " " << a.block_size << "  # Block size";
        } else if (match_option(cur, "--off-target-dg-cutoff", {"-G"})) {
            a.dg_thres = require_numeric(i, argc, argv, "--off-target-dg-cutoff");
            std::cout << " " << a.dg_thres << "  # dG threshold";
        } else if (is_flag(cur, "--mv")) {
            a.mv = require_numeric(i, argc, argv, "--mv");
            std::cout << " " << a.mv << "  # Monovalent conc, mMentration";
        } else if (is_flag(cur, "--dv")) {
            a.dv = require_numeric(i, argc, argv, "--dv");
            std::cout << " " << a.dv << "  # Divalent conc, mMentration";
        } else if (is_flag(cur, "--dntp")) {
            a.dntp = require_numeric(i, argc, argv, "--dntp");
            std::cout << " " << a.dntp << "  # dNTP conc, mMentration";
        } else if (is_flag(cur, "--dna")) {
            a.dna_conc = require_numeric(i, argc, argv, "--dna");
            std::cout << " " << a.dna_conc << "  # DNA concentration";
        } else if (match_option(cur, "--pair-min-relative-bound", {}, {"--pair-bound-relative-min"})) {
            a.pair_bound_relative_min = require_numeric(i, argc, argv, "--pair-min-relative-bound");
            std::cout << " " << a.pair_bound_relative_min << "  # Relative joint-binding floor";
        } else if (is_flag(cur, "--pair-keep-percent") || is_flag(cur, "--pair-min-return")) {
            const std::string flag = cur;
            std::cout << " " << require_value(i, argc, argv, flag.c_str()) << "  # ignored";
            std::cerr << "Warning: " << flag
                      << " is retired and ignored (pairs passing --pair-min-relative-bound are "
                         "kept; --pair-max-return caps them)\n";
        } else if (is_flag(cur, "--pair-max-return")) {
            a.pair_max_return = require_integer(i, argc, argv, "--pair-max-return");
            std::cout << " " << a.pair_max_return;
        } else if (is_flag(cur, "--pair-max-mismatches")) {
            a.pair_max_mismatches = require_integer(i, argc, argv, "--pair-max-mismatches");
            std::cout << " " << a.pair_max_mismatches;
        } else if (is_flag(cur, "--pair-max-3prime-mismatches")) {
            a.pair_max_3prime_mismatches =
                require_integer(i, argc, argv, "--pair-max-3prime-mismatches");
            std::cout << " " << a.pair_max_3prime_mismatches;
        } else if (is_flag(cur, "--pair-3prime-window")) {
            a.pair_3prime_window = require_integer(i, argc, argv, "--pair-3prime-window");
            std::cout << " " << a.pair_3prime_window;
        } else if (match_option(cur, "--dimer-objectives", {}, {"--dimer-methods"})) {
            a.dimer_methods = require_value(i, argc, argv, "--dimer-objectives");
            std::cout << " " << a.dimer_methods;
        } else if (match_option(cur, "--pdr-expansion", {}, {"--expand-affected-pdrs"})) {
            a.expand_affected_pdrs = true;
            state.expansion_explicit = true;
        } else if (match_option(cur, "--no-pdr-expansion", {}, {"--no-expand-affected-pdrs"})) {
            a.expand_affected_pdrs = false;
            state.expansion_explicit = true;
        } else if (is_flag(cur, "--pdr-expansion-bases")) {
            a.pdr_expansion_bases = require_integer(i, argc, argv, "--pdr-expansion-bases");
        } else if (is_flag(cur, "--pdr-expansion-rounds")) {
            a.pdr_expansion_rounds = require_integer(i, argc, argv, "--pdr-expansion-rounds");
            std::cout << " " << a.pdr_expansion_rounds << "  # Maximum expansion passes";
        } else if (is_flag(cur, "--pdr-expansion-binding-rounds")) {
            a.pdr_expansion_binding_rounds =
                require_integer(i, argc, argv, "--pdr-expansion-binding-rounds");
            std::cout << " " << a.pdr_expansion_binding_rounds << "  # Binding search widenings";
        } else if (is_flag(cur, "--pdr-expansion-binding-resolution")) {
            a.pdr_expansion_binding_resolution =
                require_numeric(i, argc, argv, "--pdr-expansion-binding-resolution");
            std::cout << " " << a.pdr_expansion_binding_resolution << "  # Binding search resolution";
        } else if (is_flag(cur, "--dimer-rounds")) {
            std::cout << " " << require_value(i, argc, argv, "--dimer-rounds") << "  # ignored";
            std::cerr << "Warning: --dimer-rounds is retired and ignored (dimer refinement "
                         "rounds were removed)\n";
        } else if (is_flag(cur, "--dimer-restarts")) {
            a.dimer_restarts = require_integer(i, argc, argv, "--dimer-restarts");
        } else if (is_flag(cur, "--dimer-landscape-points")) {
            a.dimer_landscape_points = require_integer(i, argc, argv, "--dimer-landscape-points");
        } else if (is_flag(cur, "--dimer-landscape-adaptive")) {
            a.dimer_landscape_adaptive = true;
        } else if (match_option(cur, "--dimer-landscape-only", {}, {"--landscape-only"})) {
            a.landscape_only = true;
        } else if (is_flag(cur, "--dimer-landscape-restarts")) {
            a.dimer_landscape_restarts =
                require_integer(i, argc, argv, "--dimer-landscape-restarts");
        } else if (is_flag(cur, "--dimer-landscape-iterations")) {
            a.dimer_landscape_iterations =
                require_integer(i, argc, argv, "--dimer-landscape-iterations");
        } else if (match_option(cur, "--dimer-landscape-min-cutoff", {}, {"--dimer-landscape-min"})) {
            a.dimer_landscape_min = require_numeric(i, argc, argv, "--dimer-landscape-min-cutoff");
        } else if (match_option(cur, "--dimer-landscape-max-cutoff", {}, {"--dimer-landscape-max"})) {
            a.dimer_landscape_max = require_numeric(i, argc, argv, "--dimer-landscape-max-cutoff");
        } else if (is_flag(cur, "--dimer-start-prefix")) {
            a.dimer_start_prefix = require_value(i, argc, argv, "--dimer-start-prefix");
        } else if (is_flag(cur, "--dimer-cache")) {
            a.dimer_cache = require_value(i, argc, argv, "--dimer-cache");
        } else if (match_option(cur, "--dimer-final-objective", {}, {"--dimer-select"})) {
            a.dimer_select = require_value(i, argc, argv, "--dimer-final-objective");
            std::cout << " " << a.dimer_select;
        } else if (is_flag(cur, "--dimer-bad-percent")) {
            a.dimer_bad_percent = require_numeric(i, argc, argv, "--dimer-bad-percent");
            std::cout << " " << a.dimer_bad_percent;
        } else if (is_flag(cur, "--dimer-dg-cutoff")) {
            a.dimer_dg_cutoff = require_numeric(i, argc, argv, "--dimer-dg-cutoff");
            a.dimer_bound_cutoff.reset();
            std::cout << " " << *a.dimer_dg_cutoff;
        } else if (is_flag(cur, "--dimer-bound-cutoff")) {
            a.dimer_bound_cutoff = require_numeric(i, argc, argv, "--dimer-bound-cutoff");
            a.dimer_dg_cutoff.reset();
            std::cout << " " << *a.dimer_bound_cutoff;
        } else if (is_flag(cur, "--dimer-weight")) {
            a.dimer_weight = require_value(i, argc, argv, "--dimer-weight");
            std::cout << " " << a.dimer_weight;
        } else if (is_flag(cur, "--dimer-self-filter")) {
            std::cout << " " << require_value(i, argc, argv, "--dimer-self-filter")
                      << "  # ignored";
            std::cerr << "Warning: --dimer-self-filter is retired and ignored (self-dimers are "
                         "scored in the dimer objectives)\n";
        } else if (is_flag(cur, "--dimer-lambda-linear")) {
            a.dimer_lambda_linear = require_numeric(i, argc, argv, "--dimer-lambda-linear");
            std::cout << " " << a.dimer_lambda_linear;
        } else if (is_flag(cur, "--dimer-lambda-amplifiable") ||
                   is_flag(cur, "--dimer-min-overlap") ||
                   is_flag(cur, "--dimer-overhang-tolerance")) {
            const std::string flag = cur;
            std::cout << " " << require_value(i, argc, argv, flag.c_str()) << "  # ignored";
            std::cerr << "Warning: " << flag
                      << " is retired and ignored (3'-3' overlaps are handled by "
                         "--dimer-forbid-3prime-match/--dimer-forbid-3prime-mismatch)\n";
        } else if (is_flag(cur, "--dimer-forbid-3prime-match")) {
            a.dimer_forbid_3prime_match =
                require_integer(i, argc, argv, "--dimer-forbid-3prime-match");
            std::cout << " " << a.dimer_forbid_3prime_match;
        } else if (is_flag(cur, "--dimer-forbid-3prime-mismatch")) {
            a.dimer_forbid_3prime_mismatch =
                require_integer(i, argc, argv, "--dimer-forbid-3prime-mismatch");
            std::cout << " " << a.dimer_forbid_3prime_mismatch;
        } else if (match_option(cur, "--dimer-min-temp", {}, {"--dimer-temp-min"})) {
            a.dimer_temp_min = require_numeric(i, argc, argv, "--dimer-min-temp");
            std::cout << " " << *a.dimer_temp_min;
        } else if (match_option(cur, "--dimer-max-temp", {}, {"--dimer-temp-max"})) {
            a.dimer_temp_max = require_numeric(i, argc, argv, "--dimer-max-temp");
            std::cout << " " << *a.dimer_temp_max;
        } else if (match_option(cur, "--off-target-temp", {}, {"--temp"})) {
            a.temp = require_numeric(i, argc, argv, "--off-target-temp");
            std::cout << " " << a.temp << "  # Temperature";
        } else if (is_flag(cur, "--binding-temp")) {
            a.binding_temp = require_numeric(i, argc, argv, "--binding-temp");
            std::cout << " " << a.binding_temp << "  # Binding (annealing) temperature";
        } else if (match_option(cur, "--seed", {"-S"})) {
            a.seed = require_integer(i, argc, argv, "--seed");
            std::cout << " " << a.seed << "  # Random seed";
        } else if (match_option(cur, "--amplicon-max-length", {}, {"--amplicon-max", "-Ln"})) {
            a.len_amp = require_integer(i, argc, argv, "--amplicon-max-length");
            std::cout << " " << a.len_amp << "  # Amplicon length max";
        } else if (match_option(cur, "--amplicon-min-length", {}, {"--amplicon-min", "-Lx"})) {
            a.len_amp_min = require_integer(i, argc, argv, "--amplicon-min-length");
            std::cout << " " << a.len_amp_min << "  # Amplicon length min";
        } else if (match_option(cur, "--pdr-length", {}, {"-Lp"})) {
            a.len_PDR = require_integer(i, argc, argv, "--pdr-length");
            std::cout << " " << a.len_PDR << "  # PDR length";
        } else if (is_flag(cur, "--pdr-search")) {
            a.pdr_search = require_value(i, argc, argv, "--pdr-search");
            std::cout << " " << a.pdr_search << "  # PDR search algorithm";
        } else if (is_flag(cur, "--baseline")) {
            a.baseline = require_value(i, argc, argv, "--baseline");
            std::cout << " " << a.baseline << "  # Non-optimized benchmark panel";
        } else if (is_flag(cur, "--pdr-objective")) {
            a.pdr_objective = require_value(i, argc, argv, "--pdr-objective");
            state.objective_explicit = true;
            std::cout << " " << a.pdr_objective << "  # PDR objective";
        } else if (is_flag(cur, "--pdr-top-primers")) {
            a.pdr_top_primers = require_integer(i, argc, argv, "--pdr-top-primers");
            std::cout << " " << a.pdr_top_primers
                      << "  # Top individual primers for experimental PDR objective";
        } else if (is_flag(cur, "--pdr-top-pairs")) {
            a.pdr_top_pairs = require_integer(i, argc, argv, "--pdr-top-pairs");
            std::cout << " " << a.pdr_top_pairs
                      << "  # Top primer pairs for experimental PDR objective";
        } else if (is_flag(cur, "--pdr-min-candidates")) {
            a.pdr_min_candidates = require_integer(i, argc, argv, "--pdr-min-candidates");
            std::cout << " " << a.pdr_min_candidates << "  # PDR candidate minimum (0=adaptive)";
        } else if (match_option(cur, "--pdr-max-score", {}, {"-Ux"})) {
            a.u_max = require_numeric(i, argc, argv, "--pdr-max-score");
            std::cout << " " << a.u_max << "  # Max PDR score";
        } else if (match_option(cur, "--pdr-min-score", {}, {"-Un"})) {
            a.u_min = require_numeric(i, argc, argv, "--pdr-min-score");
            std::cout << " " << a.u_min << "  # Min PDR score";
        } else if (is_flag(cur, "--dimer-iterations")) {
            a.iter = require_integer(i, argc, argv, "--dimer-iterations");
            std::cout << " " << a.iter << "  # Main SA proposals per restart";
        } else if (is_flag(cur, "-I")) {
            const auto legacy = require_integer(i, argc, argv, "-I");
            if (legacy > std::numeric_limits<std::size_t>::max() / 5) {
                throw std::runtime_error("-I is too large");
            }
            a.iter = legacy * 5;
            deprecation_warnings.push_back("-I is deprecated; -I " + std::to_string(legacy) +
                                           " equals --dimer-iterations " +
                                           std::to_string(a.iter));
            std::cout << " " << legacy << "  # Legacy budget (" << a.iter
                      << " proposals per restart)";
        } else if (is_flag(cur, "--p3-opt-size")) {
            a.p3_opt_size = require_integer(i, argc, argv, "--p3-opt-size");
            std::cout << " " << a.p3_opt_size << "  # Primer optimal size";
        } else if (is_flag(cur, "--p3-min-size")) {
            a.p3_min_size = require_integer(i, argc, argv, "--p3-min-size");
            std::cout << " " << a.p3_min_size << "  # Primer min size";
        } else if (is_flag(cur, "--p3-max-size")) {
            a.p3_max_size = require_integer(i, argc, argv, "--p3-max-size");
            std::cout << " " << a.p3_max_size << "  # Primer max size";
        } else if (is_flag(cur, "--p3-opt-tm")) {
            a.p3_opt_tm = require_numeric(i, argc, argv, "--p3-opt-tm");
            std::cout << " " << a.p3_opt_tm << "  # Primer optimal Tm";
        } else if (is_flag(cur, "--p3-min-tm")) {
            a.p3_min_tm = require_numeric(i, argc, argv, "--p3-min-tm");
            std::cout << " " << a.p3_min_tm << "  # Primer min Tm";
        } else if (is_flag(cur, "--p3-max-tm")) {
            a.p3_max_tm = require_numeric(i, argc, argv, "--p3-max-tm");
            std::cout << " " << a.p3_max_tm << "  # Primer max Tm";
        } else if (is_flag(cur, "--p3-min-gc")) {
            a.p3_min_gc = require_numeric(i, argc, argv, "--p3-min-gc");
            std::cout << " " << a.p3_min_gc << "  # Primer min GC%";
        } else if (is_flag(cur, "--p3-max-gc")) {
            a.p3_max_gc = require_numeric(i, argc, argv, "--p3-max-gc");
            std::cout << " " << a.p3_max_gc << "  # Primer max GC%";
        } else if (is_flag(cur, "--candidate-min-return", "--p3-num-return")) {
            if (is_flag(cur, "--p3-num-return")) {
                deprecation_warnings.push_back(
                    "--p3-num-return is deprecated; use --candidate-min-return");
            }
            a.num_return = require_integer(i, argc, argv, "--candidate-min-return");
            std::cout << " " << a.num_return << "  # Minimum after filtering";
        } else {
            throw std::runtime_error(std::string("Unknown option: ") + cur);
        }
    }

    // End command line display
    std::cout << std::endl << std::endl;
    for (const auto& warning : deprecation_warnings) {
        std::cerr << "Warning: " << warning << "\n";
    }

    if (a.off_target_mode != "single" && a.off_target_mode != "paired") {
        throw std::runtime_error("--off-target-mode must be single or paired");
    }
    if (a.off_target_amp_min == 0 || a.off_target_amp_min > a.off_target_amp_max) {
        throw std::runtime_error("--off-target-min-product/--off-target-max-product require 1 <= min <= max");
    }
    if (a.chunk_size == 0 || a.block_size == 0 || a.nthreads == 0 || a.kmer_len == 0) {
        throw std::runtime_error("--off-target-chunk-size, --off-target-block-size, --threads and "
                                 "--off-target-seed-length must be positive");
    }
    if (a.off_target_amp_max - 1 > std::numeric_limits<std::size_t>::max() - a.chunk_size) {
        throw std::runtime_error("--off-target-max-product is too large for chunk overlap");
    }
    if (!std::isfinite(a.dg_thres)) {
        throw std::runtime_error("--off-target-dg-cutoff must be finite");
    }
    if (!std::isfinite(a.dna_conc) || a.dna_conc <= 0) {
        throw std::runtime_error("--dna must be positive and finite");
    }
    if (!std::isfinite(a.binding_temp) || a.binding_temp <= KELVIN_ZERO) {
        throw std::runtime_error("--binding-temp must be finite and above absolute zero");
    }
    if (!std::isfinite(a.temp) || a.temp <= KELVIN_ZERO) {
        throw std::runtime_error("--off-target-temp must be finite and above absolute zero");
    }
    if (!std::isfinite(a.pair_bound_relative_min) || a.pair_bound_relative_min < 0 ||
        a.pair_bound_relative_min > 1) {
        throw std::runtime_error("--pair-min-relative-bound must be finite and in [0,1]");
    }
    if (a.pair_3prime_window == 0) {
        throw std::runtime_error("--pair-3prime-window must be positive");
    }
    if (a.pair_max_3prime_mismatches > a.pair_3prime_window) {
        throw std::runtime_error("--pair-max-3prime-mismatches cannot exceed --pair-3prime-window");
    }
    const auto is_cutoff_method = [](const std::string& method) {
        return method == "min-below-cutoff" || method == "min-affected-amplicons" ||
               method == "min-affected-primers";
    };
    if (a.dimer_weight == "any") {
        // Renamed; saved .args files and old command lines still load.
        std::cerr << "Note: --dimer-weight any is now --dimer-weight best-structure "
                     "(experimental)\n";
        a.dimer_weight = "best-structure";
    }
    if (a.dimer_weight != "best-structure" && a.dimer_weight != "topology") {
        throw std::runtime_error("--dimer-weight must be topology or best-structure");
    }
    if (!(std::isfinite(a.dimer_lambda_linear) && a.dimer_lambda_linear >= 1)) {
        throw std::runtime_error("--dimer-lambda-linear must be finite and >= 1");
    }
    if (a.dimer_dg_cutoff && !std::isfinite(*a.dimer_dg_cutoff)) {
        throw std::runtime_error("--dimer-dg-cutoff must be finite");
    }
    if (a.dimer_bound_cutoff && !(std::isfinite(*a.dimer_bound_cutoff) &&
                                  *a.dimer_bound_cutoff > 0 && *a.dimer_bound_cutoff < 1)) {
        throw std::runtime_error("--dimer-bound-cutoff must be in (0,1)");
    }
    std::set<std::string> seen_methods;
    std::istringstream method_stream(a.dimer_methods);
    std::string method;
    if (a.dimer_methods.empty() || a.dimer_methods.back() == ',') {
        throw std::runtime_error("--dimer-objectives must be a nonempty comma-separated list");
    }
    while (std::getline(method_stream, method, ',')) {
        if (method != "sum" && method != "min-max" && method != "top-k-bound" &&
            !is_cutoff_method(method)) {
            throw std::runtime_error("Unknown --dimer-objectives entry: " + method);
        }
        if (!seen_methods.insert(method).second) {
            throw std::runtime_error("Duplicate --dimer-objectives entry: " + method);
        }
    }
    const bool cutoff_objective = is_cutoff_method(a.dimer_methods);
    for (const auto& entry : seen_methods) {
        if (is_cutoff_method(entry) && seen_methods.size() != 1) {
            throw std::runtime_error("--dimer-objectives cutoff objectives must be requested alone");
        }
    }
    if (a.dimer_dg_cutoff && !cutoff_objective) {
        throw std::runtime_error("--dimer-dg-cutoff is incompatible with --dimer-objectives " +
                                 a.dimer_methods);
    }
    if (a.dimer_bound_cutoff && !cutoff_objective) {
        throw std::runtime_error("--dimer-bound-cutoff is incompatible with --dimer-objectives " +
                                 a.dimer_methods);
    }
    if (cutoff_objective && !a.dimer_dg_cutoff && !a.dimer_bound_cutoff) {
        a.dimer_bound_cutoff = Args::default_dimer_bound_cutoff;
    }
    if (a.dimer_select.empty()) {
        a.dimer_select = a.dimer_methods.substr(0, a.dimer_methods.find(','));
    }
    if (!seen_methods.count(a.dimer_select)) {
        throw std::runtime_error("--dimer-final-objective must be included in --dimer-objectives");
    }
    if (a.iter == 0) {
        throw std::runtime_error("--dimer-iterations must be positive");
    }
    if (!a.dimer_restarts) {
        throw std::runtime_error("--dimer-restarts must be positive");
    }
    if (!a.pdr_expansion_bases ||
        a.pdr_expansion_bases > std::size_t(std::numeric_limits<int>::max())) {
        throw std::runtime_error(
            "--pdr-expansion-bases must be positive and fit Primer3 coordinates");
    }
    if (a.pdr_expansion_rounds < 1 || a.pdr_expansion_rounds > 5) {
        throw std::runtime_error("--pdr-expansion-rounds must be in 1..5");
    }
    if (a.baseline != "off" && a.baseline != "greedy") {
        throw std::runtime_error("--baseline must be off or greedy");
    }
    if (a.baseline == "greedy" && (a.landscape_only || !a.rate_file.empty())) {
        throw std::runtime_error("--baseline greedy cannot be combined with landscape-only or "
                                 "rate-file runs");
    }
    if (a.pdr_expansion_binding_rounds > 10) {
        throw std::runtime_error("--pdr-expansion-binding-rounds must be in 0..10");
    }
    if (!std::isfinite(a.pdr_expansion_binding_resolution) ||
        a.pdr_expansion_binding_resolution <= 0 || a.pdr_expansion_binding_resolution >= 1) {
        throw std::runtime_error("--pdr-expansion-binding-resolution must be in (0,1)");
    }
    const bool expansion_supported =
        a.pdr_search == "midpoint" && a.rate_file.empty() && !a.landscape_only;
    if (!state.expansion_explicit) {
        a.expand_affected_pdrs = expansion_supported;
    }
    if (a.expand_affected_pdrs && !expansion_supported) {
        throw std::runtime_error(
            "--pdr-expansion requires midpoint full-pipeline mode without "
            "--dimer-landscape-only");
    }
    if (a.dimer_landscape_points == 1 || a.dimer_landscape_points > 100) {
        throw std::runtime_error("--dimer-landscape-points must be 0 or 2..100");
    }
    if (a.dimer_landscape_adaptive && !a.dimer_landscape_points) {
        throw std::runtime_error("--dimer-landscape-adaptive requires --dimer-landscape-points");
    }
    if (a.landscape_only && (!a.dimer_landscape_points || a.expand_affected_pdrs ||
                             !a.rate_file.empty() || !a.dimer_start_prefix.empty())) {
        throw std::runtime_error("--dimer-landscape-only requires landscape points, full-pipeline input, "
                                 "expansion disabled and no main-panel seed prefix");
    }
    if (!a.dimer_landscape_restarts || !a.dimer_landscape_iterations) {
        throw std::runtime_error(
            "--dimer-landscape-restarts and --dimer-landscape-iterations must be positive");
    }
    if (!std::isfinite(a.dimer_landscape_min) || !std::isfinite(a.dimer_landscape_max) ||
        a.dimer_landscape_min >= a.dimer_landscape_max ||
        !std::isfinite(a.dimer_landscape_max - a.dimer_landscape_min)) {
        throw std::runtime_error(
            "--dimer-landscape-min-cutoff must be finite and below --dimer-landscape-max-cutoff");
    }
    if (!std::isfinite(a.dimer_bad_percent) || a.dimer_bad_percent < 0 ||
        a.dimer_bad_percent >= 100) {
        throw std::runtime_error("--dimer-bad-percent must be finite and in [0,100)");
    }
    if (a.dimer_temp_min.has_value() != a.dimer_temp_max.has_value()) {
        throw std::runtime_error("Specify both --dimer-min-temp and --dimer-max-temp");
    }
    Thal::validate_dimer_range(a.dimer_temp_min.value_or(a.temp),
                               a.dimer_temp_max.value_or(a.temp));
    if (a.dimer_bound_cutoff) {
        // Selection stays in dG. Each edge holds its worst dG over the window,
        // which for a duplex (dS < 0) is at the window minimum; there fraction
        // bound strictly decreases with dG, so this conversion is an exact relabeling.
        a.dimer_dg_cutoff = dg_for_fraction_bound(
            *a.dimer_bound_cutoff, a.dimer_temp_min.value_or(a.temp), a.dna_conc, a.dna_conc);
    }
    if (a.input_file.empty() || a.output_file.empty()) {
        throw std::runtime_error("Missing required -i / -o");
    }
    if (a.console_mode != "auto" && a.console_mode != "live" && a.console_mode != "plain") {
        throw std::runtime_error("--console-mode must be auto, live or plain");
    }
    if (a.num_return == 0) {
        throw std::runtime_error("--candidate-min-return must be at least 1");
    }
    if (a.pdr_search != "fixed" && a.pdr_search != "midpoint") {
        throw std::runtime_error("--pdr-search must be either fixed or midpoint");
    }
    // A precomputed site-risk file only drives the site-variation objective, so it
    // selects that objective unless the run names one. Both stay experimental.
    if (!a.rate_file.empty() && !state.objective_explicit) {
        a.pdr_objective = "site-variation";
    }
    // Short objective names map to the canonical names saved in .args files.
    if (a.pdr_objective == "site") {
        a.pdr_objective = "site-variation";
    } else if (a.pdr_objective == "binding") {
        a.pdr_objective = "pair-binding";
    }
    if (a.pdr_objective == "pair-coverage") {
        throw std::runtime_error("--pdr-objective pair-coverage is retired; use coverage "
                                 "(mismatch tiers) or pair-binding (bound fraction)");
    }
    if (a.pdr_objective != "site-variation" && a.pdr_objective != "pair-binding" &&
        a.pdr_objective != "coverage" && a.pdr_objective != "primer-coverage" &&
        a.pdr_objective != "primer-binding") {
        throw std::runtime_error("--pdr-objective must be binding (pair-binding), coverage or "
                                 "site (site-variation); site-variation, primer-coverage and "
                                 "primer-binding need --experimental");
    }
    if (!a.pdr_top_pairs) {
        throw std::runtime_error("--pdr-top-pairs must be positive");
    }
    if (!a.pdr_top_primers) {
        throw std::runtime_error("--pdr-top-primers must be positive");
    }
    if (a.pdr_objective != "site-variation" && !a.rate_file.empty()) {
        throw std::runtime_error("A precomputed site-risk file (-a) requires --pdr-objective "
                                 "site (site-variation); candidate-based objectives score "
                                 "primers, not sites");
    }
    if (a.len_amp_min > a.len_amp) {
        throw std::runtime_error("amplicon minimum length cannot exceed its maximum length");
    }
    if (a.len_amp_min < a.len_PDR || a.len_amp < a.len_PDR) {
        throw std::runtime_error("amplicon lengths must be at least the PDR length");
    }
    const auto experimental_used = experimental_settings(a);
    if (!experimental_used.empty() && !a.experimental) {
        throw std::runtime_error(
            "Experimental settings require --experimental (comparison/ablation "
            "options, not the standard method): " +
            join_settings(experimental_used));
    }
    // Create the output (and log) directories before anything is written there.
    for (const auto& path : {a.output_file, a.log_file}) {
        const auto dir = fs::path(path).parent_path();
        if (!path.empty() && !dir.empty()) {
            std::error_code ec;
            fs::create_directories(dir, ec);
            if (ec) {
                throw std::runtime_error("Cannot create output directory " + dir.string() + ": " +
                                         ec.message());
            }
        }
    }
    configure_run_log(a.log_file.empty() ? a.output_file + ".log" : a.log_file, a.console_mode);
    std::cout << "\nProgram Parameters\n";
    std::cout << "  Full log        : "
              << (a.log_file.empty() ? a.output_file + ".log" : a.log_file) << "\n";
    std::cout << "  Console mode    : " << a.console_mode << "\n";
    std::cout << "  Input file      : " << a.input_file << "\n";
    std::cout << "  Output file     : " << a.output_file << "\n";
    if (a.baseline == "greedy") {
        std::cout << "  Panel           : greedy baseline (Primer3 top pair per step; no "
                     "variation, binding filter, dimer step or expansion)\n";
    }

    std::cout << "  Reference file  : "
              << (a.ref_file.empty() ? "(not set; off-target search skipped)" : a.ref_file) << "\n";
    std::cout << "  Rate file (-a)  : " << (a.rate_file.empty() ? "(not set)" : a.rate_file)
              << "\n";
    std::cout << "  Pipeline mode   : "
              << (a.landscape_only      ? "landscape only"
                  : a.rate_file.empty() ? "full pipeline"
                                        : "PDR only")
              << "\n";
    std::cout << "  Experimental    : "
              << (!a.experimental             ? "off"
                  : experimental_used.empty() ? "allowed (none used)"
                                              : "ON -- " + join_settings(experimental_used))
              << "\n";
    std::cout << "  Args files      : ";
    if (loaded_args_files.empty()) {
        std::cout << "(none)";
    }
    for (std::size_t i = 0; i < loaded_args_files.size(); ++i) {
        std::cout << (i ? ", " : "") << loaded_args_files[i];
    }
    std::cout << "\n";

    std::cout << "\nPDR Parameters\n";
    std::cout << "  Amp length max  : " << a.len_amp << "\n";
    std::cout << "  Amp length min  : " << a.len_amp_min << "\n";
    std::cout << "  PDR length      : " << a.len_PDR << "\n";
    std::cout << "  PDR search      : " << a.pdr_search << "\n";
    std::cout << "  PDR objective   : " << a.pdr_objective << "\n";
    std::cout << "  PDR top pairs   : " << a.pdr_top_pairs << " (experimental pair objectives)\n";
    std::cout << "  PDR top primers : " << a.pdr_top_primers << " (experimental objectives)\n";
    std::cout << "  PDR candidate min: ";
    if (a.pdr_min_candidates == 0) {
        std::cout << "adaptive\n";
    } else {
        std::cout << a.pdr_min_candidates << "\n";
    }
    std::cout << "  Forward limit   : " << a.len_fu << " bp (fixed internal setting)\n";
    std::cout << "  Reverse limit   : " << a.len_ru << " bp (fixed internal setting)\n";
    std::cout << "  Max PDR score   : " << a.u_max << "\n";
    std::cout << "  Min PDR score   : " << a.u_min << "\n";
    std::cout << "  Random seed     : " << a.seed << "\n";

    std::cout << "\nPrimer3 Parameters\n";
    std::cout << "  Pairing         : retained left x right; geometry + MSA filtering (no repeated "
                 "Primer3 pair checks)\n";
    std::cout << "  Pair geometry   : "
              << (a.pdr_search == "midpoint"
                      ? "filter actual product length using amplicon min/max length"
                      : "prefilter disabled; amplicon min/max length control PDR layout only")
              << "\n";
    std::cout
        << "  Pair selection  : Primer3-valid, MSA-retained combinations; whole-pair SA moves\n";
    std::cout << "  Opt size        : " << a.p3_opt_size << "\n";
    std::cout << "  Min size        : " << a.p3_min_size << "\n";
    std::cout << "  Max size        : " << a.p3_max_size << "\n";
    std::cout << "  Opt Tm          : " << a.p3_opt_tm << "\n";
    std::cout << "  Min Tm          : " << a.p3_min_tm << "\n";
    std::cout << "  Max Tm          : " << a.p3_max_tm << "\n";
    std::cout << "  Min GC%         : " << a.p3_min_gc << "\n";
    std::cout << "  Max GC%         : " << a.p3_max_gc << "\n";
    std::cout << "  Candidate min   : " << a.num_return << "\n";
    std::cout << "  Single filtering: disabled; all Primer3 candidates reach pair checks\n";

    std::cout << "\nMSA Pair Filter Parameters\n";
    std::cout << "  Relative bound  : " << a.pair_bound_relative_min
              << " times best pair (minimum count never overrides)\n";
    if (a.pair_max_return) {
        std::cout << "  Pair cap        : " << a.pair_max_return
                  << " per PDR (boundary ties retained)\n";
    } else {
        std::cout << "  Pair cap        : none (all pairs passing the relative bound)\n";
    }
    std::cout << "  Max mismatches  : " << a.pair_max_mismatches << " per primer\n";
    std::cout << "  Max 3-prime mm  : " << a.pair_max_3prime_mismatches << " per primer\n";
    std::cout << "  3-prime window  : " << a.pair_3prime_window << " bases\n";
    std::cout << "  Pair MSA ranking: joint coverage desc, joint 3-prime match desc, joint bound "
                 "fraction desc\n";
    std::cout << "  Unknown sites   : gaps/ambiguities; denominator includes all MSA sequences\n";
    std::cout << "\nOff-target Search Parameters\n";
    std::cout << "  Filter mode     : " << a.off_target_mode << "\n";
    std::cout << "  Off-target bp   : " << a.off_target_amp_min << " to " << a.off_target_amp_max
              << "\n";
    std::cout << "  Paired overlap  : " << a.off_target_amp_max - 1 << " bases\n";
    std::cout << "  Pair criteria   : both dG < cutoff, same contig, inward-facing non-overlapping "
                 "sites\n";
    std::cout << "  Reference scope : all products; intended loci are not automatically excluded\n";
    std::cout << "  Kmer length     : " << a.kmer_len << "\n";
    std::cout << "  Hamming thres   : " << a.threshold / 2 << "\n";
    std::cout << "  Mismatch mode   : " << (a.threshold % 2 ? "adjacent" : "standard")
              << "\n";
    std::cout << "  Encoded threshold: " << a.threshold << "\n";
    std::cout << "  Threads         : " << a.nthreads << "\n";
    std::cout << "  Chunk size      : " << a.chunk_size << "\n";
    std::cout << "  Block size      : " << a.block_size << "\n";

    std::cout << "\nDimer Parameters\n";
    std::cout << "  Dimer objectives: " << a.dimer_methods << "\n";
    std::cout << "  Expand PDRs     : " << a.expand_affected_pdrs << " (+/-"
              << a.pdr_expansion_bases << " bp)\n";
    std::cout << "  Expansion rounds: up to " << a.pdr_expansion_rounds << " dimer, "
              << a.pdr_expansion_binding_rounds << " binding (tau resolution "
              << a.pdr_expansion_binding_resolution << ")\n";
    std::cout << "  Adaptive landscape: " << a.dimer_landscape_adaptive << "\n";
    std::cout << "  Landscape budget: " << a.dimer_landscape_restarts << " restarts x "
              << a.dimer_landscape_iterations << " proposals per cutoff\n";
    std::cout << "  Dimer landscape : " << a.dimer_landscape_points << " points ["
              << a.dimer_landscape_min << ", " << a.dimer_landscape_max << "] cal/mol\n";
    std::cout << "  Dimer start     : " << a.dimer_start_prefix << "\n";
    std::cout << "  Final objective : "
              << (a.dimer_select.empty() ? a.dimer_methods.substr(0, a.dimer_methods.find(','))
                                         : a.dimer_select)
              << "\n";
    std::cout << "  Dimer bad %     : " << a.dimer_bad_percent << "\n";
    if (a.dimer_bound_cutoff) {
        std::cout << "  Dimer cutoff    : fraction bound > " << *a.dimer_bound_cutoff
                  << " (= dG < " << *a.dimer_dg_cutoff << " cal/mol at "
                  << a.dimer_temp_min.value_or(a.temp) << " C, " << a.dna_conc
                  << " nM each primer)\n";
    } else if (a.dimer_dg_cutoff) {
        std::cout << "  Dimer cutoff    : " << *a.dimer_dg_cutoff << " cal/mol\n";
    }
    if (a.dimer_weight == "topology") {
        std::cout << "  Dimer weight    : topology (lambda linear " << a.dimer_lambda_linear
                  << (a.dimer_lambda_linear == 1 ? ": equals best-structure dG" : "") << ")\n";
    } else {
        std::cout << "  Dimer weight    : best-structure (libthal best-structure dG; "
                     "experimental)\n";
    }
    if (a.dimer_forbid_3prime_match || a.dimer_forbid_3prime_mismatch) {
        std::cout << "  Forbidden 3'    :";
        if (a.dimer_forbid_3prime_match) {
            std::cout << " perfect 3'-3' match >= " << a.dimer_forbid_3prime_match << " nt;";
        }
        if (a.dimer_forbid_3prime_mismatch) {
            std::cout << " 3'-3' overlap >= " << a.dimer_forbid_3prime_mismatch
                      << " nt with <= 1 mismatch;";
        }
        std::cout << " forbidden pairs minimized before any other objective, self-matches "
                     "dropped\n";
    } else {
        std::cout << "  Forbidden 3'    : off\n";
    }
    std::cout << "  dG window (C)   : " << a.dimer_temp_min.value_or(a.temp) << " to "
              << a.dimer_temp_max.value_or(a.temp) << " (minimum dG, cal/mol)\n";
    std::cout << "  SA restarts     : " << a.dimer_restarts << " per method/pool\n";
    std::cout << "  SA proposals    : " << a.iter << " per restart\n";
    std::cout << "  SA initial temp : 1000 (score units; fixed)\n";
    std::cout << "  SA final target : 1e-6 (fixed)\n";
    std::cout << "  SA cooling      : " << std::exp(std::log(1e-6 / 1000.0) / double(a.iter))
              << " per proposal\n";
    std::cout << "  Dimer rank      : floor(edges * bad_percent / 100) + 1, per pool\n";
    std::cout << "  Self-dimers     : scored in every dimer objective as a primer's loop edge\n";
    std::cout << "  Random seed     : " << a.seed << "\n";

    std::cout << "\nThermo parameters\n";
    std::cout << "  Off-target dG cutoff (cal/mol): " << a.dg_thres << "\n";
    std::cout << "  Monovalent (mM) : " << a.mv << "\n";
    std::cout << "  Divalent (mM)   : " << a.dv << "\n";
    std::cout << "  dNTP (mM)       : " << a.dntp << "\n";
    std::cout << "  DNA conc (nM)   : " << a.dna_conc << "\n";
    std::cout << "  Off-target temp (C): " << a.temp << "\n";
    std::cout << "  Binding temp (C): " << a.binding_temp
              << " (pair MSA binding, binding PDR objectives)\n";

    std::cout << std::endl;

    std::string save_path = a.output_file + ".args";
    save_args(a, save_path);
    std::cout << "Args saved to: " << save_path << "\n\n";
    return a;
}

int main(int argc, char** argv) {
    const auto run_start = fs::file_time_type::clock::now();
    bool help_requested = false;
    for (int i = 1; i < argc; ++i) {
        help_requested |= std::string(argv[i]) == "--help-all" ||
                          std::string(argv[i]) == "--help" || std::string(argv[i]) == "-h";
    }
    RunLog run_log(!help_requested);
    try {
        PipelineContext ctx;
        {
            RunLogBlock configuration("Configuration");
            ctx.args = parse_args(argc, argv);
            configuration.complete(ctx.args.help ? "help" : "settings saved");
        }

        if (ctx.args.help) {
            print_usage(argv[0], ctx.args.help_all);
            return 0;
        }

        {
            RunLogBlock inputs("Load alignments");
            std::vector<std::string> fasta_files;

            if (fs::is_directory(ctx.args.input_file)) {
                for (auto& entry : fs::directory_iterator(ctx.args.input_file)) {
                    auto ext = entry.path().extension().string();
                    if (ext == ".fasta" || ext == ".fa") {
                        fasta_files.push_back(entry.path().string());
                    }
                }
                std::sort(fasta_files.begin(), fasta_files.end());
            } else {
                // backward-compatible: single FASTA file
                fasta_files.push_back(ctx.args.input_file);
            }

            ctx.segments.resize(fasta_files.size());

            for (std::size_t i = 0; i < fasta_files.size(); ++i) {
                auto& seg = ctx.segments[i];
                seg.name = fs::path(fasta_files[i]).stem().string();

                std::size_t n = read_fasta(fasta_files[i], seg.labels, seg.sequences);
                if (n == 0) {
                    throw std::runtime_error("No sequences loaded from: " + fasta_files[i]);
                }

                seg.tmpl = msa_consensus(seg.sequences);
                write_fasta(ctx.args.output_file + "." + seg.name + ".tmpl.fasta", {"template"},
                            {seg.tmpl}, 80);

                std::cout << "  [" << (i + 1) << "/" << fasta_files.size() << "] " << seg.name
                          << " — " << n << (n == 1 ? " sequence, " : " sequences, ")
                          << seg.tmpl.size() << " bp\n";
            }
            inputs.complete(std::to_string(ctx.segments.size()) + " target(s)");
        }

        Pipeline p;

        if (ctx.args.baseline == "greedy") {
            // Non-optimized benchmark panel; the final reports below still run.
            p.add(std::make_unique<GreedyBaselineStage>());
        } else if (!ctx.args.rate_file.empty()) {
            p.add(std::make_unique<PDRStage>());
            p.run(ctx);
            bundle_svgs(ctx.args.output_file, run_start, ctx.args.separate_svgs);
            return 0;
        }

        if (ctx.args.baseline != "greedy") {
            p.add(std::make_unique<PDRStage>());
            p.add(std::make_unique<PrimerSelStage>());
            p.add(std::make_unique<OffTargetStage>());
            p.add(std::make_unique<DimerStage>());
            if (ctx.args.expand_affected_pdrs) {
                p.add(std::make_unique<PDRExpansionStage>());
            }
        }
        p.run(ctx);

        if (ctx.args.landscape_only) {
            std::cout << "Landscape-only run complete; no selected primer panel was produced.\n";
            bundle_svgs(ctx.args.output_file, run_start, ctx.args.separate_svgs);
            return 0;
        }
        {
            RunLogBlock final_reports("Final panel reports");
            print_solution(ctx.solution_primers);

            annotate_solution_dimers(
                ctx.segments, ctx.solution_primers,
                ctx.args.dimer_dg_cutoff.value_or(Args::default_dimer_dg_cutoff),
                ctx.args.dimer_temp_min.value_or(ctx.args.temp),
                ctx.args.dimer_temp_max.value_or(ctx.args.temp), ctx.args.output_file);
            save_solution(ctx.segments, ctx.solution_primers, ctx.args.output_file + ".bed");
            save_coverage_report(ctx.segments, ctx.solution_primers, ctx.args.output_file);
            write_panel_summary_svg(ctx.args.output_file, ctx.args, ctx.segments,
                                    ctx.solution_primers);
            std::size_t affected = 0;
            for (const auto& pair : ctx.solution_primers) {
                affected += !pair.left.dimer_risk.partners.empty() +
                            !pair.right.dimer_risk.partners.empty();
            }
            final_reports.complete(std::to_string(ctx.solution_primers.size()) + " amplicons; " +
                                   std::to_string(affected) + " affected primers; " +
                                   ctx.args.output_file + ".bed");
        }
        bundle_svgs(ctx.args.output_file, run_start, ctx.args.separate_svgs);

        return 0;
    } catch (const std::exception& e) {
        run_log.archive_error_if_needed();
        std::cerr << "Error: " << e.what() << "\n\n";
        print_usage(argv[0]);
        run_log.finish(false, e.what());
        return 2;
    }
}
