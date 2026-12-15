#include "thal.hpp"

std::string read_file(const std::string& path) {
    std::ifstream input(path);
    assert(input);
    return {std::istreambuf_iterator<char>(input), {}};
}

int main(int argc, char** argv) {
    assert(argc == 3);
    Thal::init(argv[1], 50, 1.5, 0.6, 200, 37);
    const std::string prefix = argv[2];
    const std::string sequence = "GGGCGACCTGACGGTCCGCA";
    std::vector<SegmentContext> segments(1);
    segments[0].name = "test";
    segments[0].tmpl = std::string(300, 'A');
    segments[0].sequences = {segments[0].tmpl};
    std::vector<PrimerResult> panel;
    for (const auto start : {100, 0, 200}) {
        PrimerResult pair;
        pair.left = {sequence, start, 20, 60, 60};
        pair.right = {sequence, start + 40, 20, 60, 60};
        pair.pool = start == 200 ? 2 : 1;
        pair.msa.joint_coverage=0.75;
        pair.msa.joint_3prime_match=0.8;
        pair.msa.joint_bound_fraction=0.7;
        pair.msa.binding_temperature_c=60;
        pair.msa.binding_concentration_nM=75;
        pair.msa.sequence_count=20;
        panel.push_back(pair);
    }
    annotate_solution_dimers(segments, panel, -5000, 58, 62, prefix);
    // Cross-pool interactions are excluded. Each pool-1 primer has the
    // complementary physical right/left oligo in both pool-1 amplicons.
    for (std::size_t i = 0; i < 2; ++i) {
        assert(panel[i].left.dimer_risk.partners.size() == 2);
        assert(panel[i].right.dimer_risk.partners.size() == 2);
    }
    assert(panel[2].left.dimer_risk.partners.size() == 1);
    assert(panel[2].right.dimer_risk.partners.size() == 1);
    assert(panel[0].left.dimer_risk.partners.front().primer_name.find("_RIGHT_1") != std::string::npos);
    assert(panel[1].right.dimer_risk.partners.front().primer_name.find("_LEFT_1") != std::string::npos);
    const auto report = read_file(prefix + ".bad-dimers.tsv");
    assert(std::count(report.begin(), report.end(), '\n') == 6); // Five edges, once each.
    assert(report.find("test_2_LEFT_1") != std::string::npos);
    assert(report.find("test_1_RIGHT_1") != std::string::npos);
    const auto summary = read_file(prefix + ".dimer-summary.tsv");
    assert(summary.find("1\t2\t2\t100\t") != std::string::npos);
    assert(summary.find("2\t1\t1\t100\t") != std::string::npos);

    save_solution(segments, panel, prefix + ".bed");
    save_coverage_report(segments, panel, prefix);
    const auto bed = read_file(prefix + ".bed");
    assert(bed.find("BELOW_CUTOFF\t2\t") != std::string::npos);
    const auto svg = read_file(prefix + ".coverage.svg");
    assert(svg.find("class=\"primer\"") != std::string::npos);
    assert(svg.find("data-worst-dg=\"") != std::string::npos);
    assert(svg.find(">L1</text>") != std::string::npos);
    assert(svg.find(">L1*</text>") == std::string::npos);
    assert(svg.find("Dimer worst bound fraction:") != std::string::npos);
    assert(svg.find("redness") == std::string::npos);
    assert(svg.find("Dimer worst partner:") != std::string::npos);
    assert(svg.find("Pair MSA joint coverage: 75.0%") != std::string::npos);
    assert(svg.find("Pair MSA exact 3-prime match: 80.0%") != std::string::npos);
    assert(svg.find("Pair MSA bound fraction: left ") != std::string::npos);
    assert(svg.find("per-genome min: 70.0%") != std::string::npos);
    assert(svg.find("Pair MSA binding reference: 60 C; 75 nM each") != std::string::npos);
    assert(svg.find("Pair MSA variants: 20") != std::string::npos);
    assert(svg.find("line.startsWith('Pair MSA ')") != std::string::npos);
    assert(svg.find("affected primers") == std::string::npos);
    const auto connection_count = [](const std::string& document) {
        std::size_t count = 0, position = 0;
        while ((position = document.find("class=\"dimer-connection\"", position)) != std::string::npos) {
            ++count;
            ++position;
        }
        return count;
    };
    assert(connection_count(svg) == 0);
    assert(svg.find("data-primer-a=") == std::string::npos);
    assert(svg.find("data-primer-a=\"test_1_LEFT_1\" data-primer-b=\"test_1_LEFT_1\"") == std::string::npos);

    segments.push_back(segments.front());
    segments.back().name = "other";
    panel[0].segment_id = 1;
    annotate_solution_dimers(segments, panel, -5000, 58, 62, prefix + ".cross");
    save_coverage_report(segments, panel, prefix + ".cross");
    const auto cross_segment_svg = read_file(prefix + ".cross.coverage.svg");
    assert(connection_count(cross_segment_svg) == 0);
    assert(cross_segment_svg.find("data-primer-a=") == std::string::npos);

    panel.resize(1);
    const double exact_cutoff = Thal::compute_dimer_worst_dg(
        panel[0].left.seq, revcomp(panel[0].right.seq), 58, 62);
    annotate_solution_dimers(segments, panel, exact_cutoff, 58, 62, prefix + ".equal");
    assert(panel[0].left.dimer_risk.partners.empty());
    assert(panel[0].right.dimer_risk.partners.empty());
    // Worst-energy annotations remain populated at/above the cutoff.
    assert(panel[0].left.dimer_risk.worst_dg == exact_cutoff);
    assert(panel[0].right.dimer_risk.worst_dg == exact_cutoff);
    save_solution(segments, panel, prefix + ".equal.bed");
    save_coverage_report(segments, panel, prefix + ".equal");
    assert(read_file(prefix + ".equal.bed").find("NONE_BELOW_CUTOFF\t0\t.\t") != std::string::npos);
    assert(read_file(prefix + ".equal.coverage.svg").find("class=\"primer bad-dimer\"") == std::string::npos);
    assert(connection_count(read_file(prefix + ".equal.coverage.svg")) == 0);
    panel[0].msa=PairMsaMetrics{};
    save_coverage_report(segments,panel,prefix+".unscored");
    assert(read_file(prefix+".unscored.coverage.svg").find("Pair MSA status: NOT_EVALUATED")!=std::string::npos);
    std::cout << "PASS: same-pool labels, partner IDs, scores, strict cutoff, repeat annotation, BED and SVG\n";
}
