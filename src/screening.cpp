#include "screening.hpp"
#include "automaton.hpp"
#include "thermo.hpp"

std::vector<PrimerOutput> screen_off_target(const std::vector<PrimerOutput>& all_candidates,
                                            const Args& args, const std::string& output_prefix) {
    if (args.ref_file.empty()) {
        std::cout << "No ref file provided, skip off target search\n";
        return all_candidates;
    }

    init_thermo(args);

    std::cout << "Off-target search: " << all_candidates.size() << " PDRs\n";

    // single automaton + single genome scan
    std::vector<std::string> labels, sequences;
    convert(all_candidates, labels, sequences);

    Automaton ac(labels, sequences, args.kmer_len);
    std::vector<PrimerOutput> all_filtered;
    if (args.off_target_mode == "single") {
        auto results = ac.search(args.ref_file, 0, args.threshold, args.dg_thres, args.chunk_size,
                                 args.block_size, args.nthreads);
        write_results(output_prefix + ".offt", results, labels);
        all_filtered = filterByDG_relax(results, args.dg_thres, all_candidates, args.num_return);
    } else {
        std::vector<AmpliconPrimerPair> definitions;
        for (std::size_t oi = 0; oi < all_candidates.size(); ++oi) {
            const auto& candidates = all_candidates[oi];
            if (candidates.pairs.empty()) {
                throw std::runtime_error(
                    "Paired off-target screening requires retained candidate pairs");
            }
            for (std::size_t pi = 0; pi < candidates.pairs.size(); ++pi) {
                const auto& pair = candidates.pairs[pi];
                const auto left =
                    std::find_if(candidates.left_oligos.begin(), candidates.left_oligos.end(),
                                 [&](const Oligo& o) { return same_oligo(o, pair.left); });
                const auto right =
                    std::find_if(candidates.right_oligos.begin(), candidates.right_oligos.end(),
                                 [&](const Oligo& o) { return same_oligo(o, pair.right); });
                if (left == candidates.left_oligos.end() ||
                    right == candidates.right_oligos.end()) {
                    throw std::runtime_error("Off-target candidate pair refers to missing primer");
                }
                definitions.push_back({"OUT" + std::to_string(oi) + "_L" +
                                           std::to_string(left - candidates.left_oligos.begin()),
                                       "OUT" + std::to_string(oi) + "_R" +
                                           std::to_string(right - candidates.right_oligos.begin()),
                                       false, true, oi, pi});
            }
        }
        const auto products =
            ac.search_amplicons(args.ref_file, definitions, args.threshold, args.dg_thres,
                                args.off_target_amp_min, args.off_target_amp_max, args.chunk_size,
                                args.block_size, args.nthreads);
        std::vector<std::set<std::size_t>> rejected(all_candidates.size());
        const auto path = output_prefix + ".offtarget-amplicons.tsv";
        std::ofstream report(path);
        if (!report) {
            throw std::runtime_error("Cannot write " + path);
        }
        report << "contig\tproduct_start_0based\tproduct_end_exclusive\tproduct_bp\toutput_"
                  "index\tpair_index"
               << "\tforward_hit_label\tforward_hit_start\tforward_hit_dg_cal_per_mol"
               << "\treverse_hit_label\treverse_hit_start\treverse_hit_dg_cal_per_mol\n"
               << std::setprecision(std::numeric_limits<double>::max_digits10);
        for (const auto& product : products) {
            const auto& definition = definitions[product.pair_index];
            rejected[definition.output_index].insert(definition.candidate_pair_index);
            report << product.contig << '\t' << product.start << '\t' << product.end << '\t'
                   << product.end - product.start << '\t' << definition.output_index << '\t'
                   << definition.candidate_pair_index << '\t' << product.forward_hit.label << '\t'
                   << product.forward_hit.ref_index << '\t' << product.forward_hit.dg << '\t'
                   << product.reverse_hit.label << '\t' << product.reverse_hit.ref_index << '\t'
                   << product.reverse_hit.dg << '\n';
        }
        report.close();
        if (!report) {
            throw std::runtime_error("Failed writing " + path);
        }
        all_filtered = all_candidates;
        for (std::size_t oi = 0; oi < all_filtered.size(); ++oi) {
            auto& filtered = all_filtered[oi];
            filtered.pairs.clear();
            for (std::size_t pi = 0; pi < all_candidates[oi].pairs.size(); ++pi) {
                if (!rejected[oi].count(pi)) {
                    filtered.pairs.push_back(all_candidates[oi].pairs[pi]);
                }
            }
            std::cout << "Off-target output " << oi << ": " << all_candidates[oi].pairs.size()
                      << " -> " << filtered.pairs.size() << " pairs (" << rejected[oi].size()
                      << " rejected by paired products)\n";
            if (filtered.pairs.empty()) {
                throw std::runtime_error(
                    "Paired off-target screening left no valid pairs for output " +
                    std::to_string(oi) + "; details: " + path);
            }
            // Keep all surviving pair scores/metadata; remove only orphan primers.
            auto prune = [&](std::vector<Oligo>& oligos, bool right) {
                oligos.erase(std::remove_if(oligos.begin(), oligos.end(),
                                            [&](const Oligo& o) {
                                                return std::none_of(
                                                    filtered.pairs.begin(), filtered.pairs.end(),
                                                    [&](const PrimerResult& pair) {
                                                        return same_oligo(o, right ? pair.right
                                                                                   : pair.left);
                                                    });
                                            }),
                             oligos.end());
            };
            prune(filtered.left_oligos, false);
            prune(filtered.right_oligos, true);
        }
    }

    if (all_filtered.size() != all_candidates.size()) {
        throw std::logic_error("Off-target screening changed the number of windows");
    }
    // Preserve window metadata (single mode rebuilds outputs from scan results).
    for (std::size_t j = 0; j < all_filtered.size(); ++j) {
        all_filtered[j].pdr_left = all_candidates[j].pdr_left;
        all_filtered[j].pdr_right = all_candidates[j].pdr_right;
        all_filtered[j].segment_id = all_candidates[j].segment_id;
    }
    return all_filtered;
}
