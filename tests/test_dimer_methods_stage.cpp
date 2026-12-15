#include "pipeline.hpp"
#include <filesystem>
std::string read(const std::string& p) { std::ifstream f(p); assert(f); return {std::istreambuf_iterator<char>(f), {}}; }
int main(int argc, char** argv) {
    assert(argc==2);
    PipelineContext ctx;
    ctx.args.iter=5;
    ctx.args.output_file=argv[1];
    ctx.args.dimer_methods="sum,min-max,top-k-bound";
    ctx.args.dimer_select="min-max";
    ctx.args.dimer_bad_percent=20;
    for (int i=0;i<4;++i) {
        PrimerOutput p;
        p.left_oligos={{"ATGCGTACGATCGTACGATC",i*100,20,60,50}, {"GCTAGCATCGATGCTACGTA",i*100+1,20,60,50}};
        p.right_oligos={{"TCGATCGTACGATCGCATGC",i*100+80,20,60,50}};
        p.right_oligos.push_back({"ATCGTACGCTAGCATGCTAG",i*100+81,20,60,50});
        p.pairs_required=true;
        for (std::size_t n=0;n<2;++n) {
            PrimerResult pair;
            pair.left=p.left_oligos[n]; pair.right=p.right_oligos[n];
            pair.product_size=pair.right.start+pair.right.length-pair.left.start;
            pair.msa.sequence_count=3;
            pair.msa.joint_coverage=double(n)/2;
            p.pairs.push_back(pair);
        }
        ctx.filtered_primers.push_back(p);
    }
    DimerStage stage;
    stage.run(ctx);
    assert(ctx.solution_primers.size()==4);
    for (std::size_t i=0;i<4;++i) {
        const auto& selected=ctx.solution_primers[i];
        assert(selected.msa.sequence_count==3);
        const auto& candidates=ctx.filtered_primers[i];
        assert(std::any_of(candidates.pairs.begin(),candidates.pairs.end(),
            [&](const PrimerResult& pair){return same_oligo(pair.left,selected.left) && same_oligo(pair.right,selected.right);}));
    }
    std::vector<std::string> saved;
    for (int pool=1;pool<=2;++pool) {
        auto prefix=ctx.args.output_file+".pool"+std::to_string(pool);
        std::vector<std::string> physical_primers;
        for (int i=pool-1;i<4;i+=2) {
            const auto& candidates = ctx.filtered_primers[i];
            for (const auto& oligo : candidates.left_oligos)
                physical_primers.push_back(oligo.seq);
            for (const auto& oligo : candidates.right_oligos)
                physical_primers.push_back(revcomp(oligo.seq));
        }
        std::istringstream edges(read(prefix+".kpartite.edges.tsv"));
        std::string header;
        std::getline(edges, header);
        std::size_t source, target, checked_edges = 0;
        double weight;
        while (edges >> source >> target >> weight) {
            const double expected = Thal::compute_dimer_worst_dg(
                physical_primers.at(source), physical_primers.at(target), 58, 62);
            assert(std::abs(weight - expected) < 1e-8);
            ++checked_edges;
        }
        assert(checked_edges == 24);
        auto report=read(prefix+".dimer-methods.tsv");
        assert(report.find("sum\t")!=std::string::npos);
        assert(report.find("min-max\t")!=std::string::npos);
        assert(report.find("top-k-bound\t")!=std::string::npos);
        for (const auto& method : {"sum","min-max","top-k-bound"})
            saved.push_back(read(prefix+"."+method+".primers.tsv"));
        // The final panel must match the explicitly selected method.
        const auto chosen=read(prefix+".min-max.primers.tsv");
        for (int i=pool-1;i<4;i+=2) {
            assert(chosen.find(ctx.solution_primers[i].left.seq)!=std::string::npos);
            assert(chosen.find(ctx.solution_primers[i].right.seq)!=std::string::npos);
        }
    }
    ctx.solution_primers.clear();
    ctx.args.dimer_methods="top-k-bound,min-max,sum";
    stage.run(ctx);
    std::size_t n=0;
    for(int pool=1;pool<=2;++pool) for(const auto& method : {"sum","min-max","top-k-bound"})
        assert(saved[n++]==read(ctx.args.output_file+".pool"+std::to_string(pool)+"."+method+".primers.tsv"));
    ctx.solution_primers.clear();
    ctx.args.dimer_methods = "min-affected-amplicons";
    ctx.args.dimer_select = "min-affected-amplicons";
    ctx.args.dimer_dg_cutoff = -3000;
    stage.run(ctx);
    assert(ctx.solution_primers.size() == 4);
    for (int pool = 1; pool <= 2; ++pool) {
        const auto report = read(ctx.args.output_file + ".pool" + std::to_string(pool) + ".dimer-methods.tsv");
        assert(report.find("affected_amplicons\tamplicons\taffected_amplicon_percent\tseverity_cal_per_mol") != std::string::npos);
        assert(report.find("min-affected-amplicons\t") != std::string::npos);
    }
    ctx.solution_primers.clear();
    ctx.args.dimer_methods = "min-affected-primers";
    ctx.args.dimer_select = "min-affected-primers";
    stage.run(ctx);
    assert(ctx.solution_primers.size() == 4);
    for (int pool = 1; pool <= 2; ++pool) {
        const auto report = read(ctx.args.output_file + ".pool" + std::to_string(pool) + ".dimer-methods.tsv");
        assert(report.find("affected_primers\tprimers\taffected_primer_percent") != std::string::npos);
        assert(report.find("min-affected-primers\t") != std::string::npos);
    }
    const auto previous_prefix = ctx.args.output_file;
    ctx.args.output_file += "-landscape";
    ctx.args.dimer_landscape_points = 10;
    ctx.args.dimer_landscape_restarts = 3;
    ctx.args.dimer_landscape_iterations = 5;
    ctx.args.dimer_landscape_adaptive = true;
    ctx.solution_primers.clear();
    stage.run(ctx);
    for (int pool = 1; pool <= 2; ++pool) {
        const auto suffix = ".pool" + std::to_string(pool) + ".min-affected-primers.primers.tsv";
        assert(read(previous_prefix + suffix) == read(ctx.args.output_file + suffix));
    }
    ctx.args.dimer_start_prefix = previous_prefix;
    ctx.args.output_file += "-refined";
    ctx.args.dimer_landscape_points = 10;
    ctx.solution_primers.clear();
    stage.run(ctx);
    for (int pool = 1; pool <= 2; ++pool) {
        const auto prefix = ctx.args.output_file + ".pool" + std::to_string(pool);
        const auto landscape = read(prefix + ".landscape.tsv");
        assert(std::count(landscape.begin(), landscape.end(), '\n') >= 11);
        assert(read(prefix + ".landscape.svg").find("independently optimized") != std::string::npos);
        assert(!std::ifstream(prefix + ".refinement.tsv"));
    }
    // Candidate indices alone are insufficient: reject a changed sequence.
    ctx.filtered_primers[0].left_oligos[0].seq = "AAAAAAAAAAAAAAAAAAAA";
    ctx.filtered_primers[0].left_oligos[1].seq = "AAAAAAAAAAAAAAAAAAAA";
    for (auto& pair : ctx.filtered_primers[0].pairs) pair.left.seq = "AAAAAAAAAAAAAAAAAAAA";
    bool rejected = false;
    try { stage.run(ctx); } catch (const std::runtime_error&) { rejected = true; }
    assert(rejected);
    std::cout << "PASS: dimer stage alternatives, landscape and validated resume\n";
}
