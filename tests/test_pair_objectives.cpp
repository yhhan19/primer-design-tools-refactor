// Pair objectives: mismatch-tier scores, per-sequence joint averaging over MSA rows,
// 3-prime-gated binding, best-N summaries and objective-specific pair ranking.
#include "primer_quality.hpp"
#include "thal.hpp"

static bool near(double a, double b) { return std::abs(a - b) < 1e-12; }

static PrimerVariantMatch match(std::size_t mismatches, std::size_t terminal, bool known = true) {
    PrimerVariantMatch m;
    m.known = known;
    m.mismatches = mismatches;
    m.terminal_mismatches = terminal;
    return m;
}

int main(int argc, char** argv) {
    assert(argc == 2);
    Args args; // Defaults: <= 2 mismatches, 0 in the 3-prime window.

    // Tier score: 1 - w(m), w(0)=0, w(m)=0.05*4^(m-1); failures and unknowns score 0.
    assert(mismatch_tier_score(match(0, 0), args) == 1);
    assert(near(mismatch_tier_score(match(1, 0), args), 0.95));
    assert(near(mismatch_tier_score(match(2, 0), args), 0.8));
    assert(mismatch_tier_score(match(3, 0), args) == 0);
    assert(mismatch_tier_score(match(1, 1), args) == 0);
    assert(mismatch_tier_score(match(0, 0, false), args) == 0);
    Args loose = args;
    loose.pair_max_mismatches = 4;
    assert(near(mismatch_tier_score(match(3, 0), loose), 0.2));
    assert(mismatch_tier_score(match(4, 0), loose) == 0); // w capped at 1.

    // Joint score averages min(left, right) per sequence over all MSA rows; a pair is
    // not the product or minimum of its primers' marginal means.
    PDRPrimerProfile left, right;
    left.sites = {{true, true, true, 0, 1.0}, {true, true, true, 0, 0.8}, {false}};
    right.sites = {{true, true, true, 0, 0.8}, {true, true, true, 0, 1.0}, {true, true, true, 0, 1}};
    const auto joint = joint_primer_quality(left, right);
    assert(near(joint.coverage_score, (0.8 + 0.8 + 0) / 3)); // Unknown row counts as zero.

    // Profiles: per-sequence tier scores and 3-prime-gated binding.
    const std::string primer = "ACGTTGCAAGTCGATGCTAC";
    Oligo oligo{};
    oligo.seq = primer;
    oligo.start = 0;
    oligo.length = primer.size();
    auto internal = primer, terminal = primer, two = primer;
    internal[5] = 'A';
    terminal.back() = 'A';
    two[3] = 'A';
    two[6] = 'G';
    const std::vector<std::string> rows = {primer, internal, terminal, two};
    PrimerQualityEvaluator tiers(rows, args, false);
    const auto profile = tiers.profile(oligo, false);
    assert(profile.sites[0].coverage_score == 1 && near(profile.sites[1].coverage_score, 0.95));
    assert(profile.sites[2].coverage_score == 0 && near(profile.sites[3].coverage_score, 0.8));
    assert(near(profile.mean_coverage_score, (1 + 0.95 + 0 + 0.8) / 4));

    Thal::init(argv[1], args.mv, args.dv, args.dntp, args.dna_conc, args.binding_temp);
    PrimerQualityEvaluator binding(rows, args, true);
    const auto bound = binding.profile(oligo, false);
    assert(bound.sites[0].bound_fraction > 0 && bound.sites[1].bound_fraction > 0);
    assert(bound.sites[2].bound_fraction == 0); // 3-prime-window mismatch blocks extension.

    // Best-N summary under the coverage objective ranks by the tier score only.
    std::vector<PrimerQuality> candidates(3);
    candidates[0].coverage_score = 0.9;
    candidates[1].coverage_score = 0.5;
    candidates[2].coverage_score = 0.7;
    for (auto& c : candidates) {
        c.known_fraction = 1;
    }
    const auto top = summarize_pdr_candidates(candidates, 2, "coverage");
    assert(near(top.quality, 0.8) && near(top.coverage_score, 0.8) && top.used == 2);
    assert(near(summarize_pdr_candidates(candidates, 4, "coverage").quality, 2.1 / 4));

    // Retention ranking follows the objective.
    PrimerResult a, b;
    a.msa.joint_bound_fraction = 0.9;
    a.msa.joint_coverage_score = 0.6;
    a.msa.joint_coverage = 1;
    b.msa.joint_bound_fraction = 0.7;
    b.msa.joint_coverage_score = 0.8;
    b.msa.joint_coverage = 1;
    b.msa.joint_3prime_match = 1;
    assert(pair_msa_ranks_before(a, b, "pair-binding") && !pair_msa_ranks_before(b, a, "pair-binding"));
    assert(pair_msa_ranks_before(b, a, "coverage") && !pair_msa_ranks_before(a, b, "coverage"));
    // site-variation: equal joint coverage, so bound fraction decides (3-prime match is not ranked).
    assert(pair_msa_ranks_before(a, b, "site-variation") && !pair_msa_ranks_before(b, a, "site-variation"));
    PrimerResult zero = b;
    zero.msa.joint_bound_fraction = 0; // Zero-binding pairs stay last under every objective.
    assert(pair_msa_ranks_before(a, zero, "coverage"));

    const std::vector<PrimerResult> ranked = {b, a};
    assert(pair_msa_retention_reason(ranked, 1, 1, 0, "coverage") == "lower_joint_coverage_score");
    assert(pair_msa_retention_reason({a, b}, 1, 1, 0, "pair-binding") == "lower_joint_bound_fraction");

    std::cout << "PASS: mismatch tiers, per-sequence joint averaging, 3-prime-gated binding, "
                 "coverage summaries and objective-specific ranking\n";
}
