#include "pipeline.hpp"
#include <random>
int main(int argc,char** argv){
    assert(argc==2);
    std::mt19937 rng(91);std::string target;
    for(int i=0;i<500;++i)target+="ACGT"[rng()%4];
    PipelineContext ctx;
    ctx.args.output_file=argv[1];ctx.args.len_PDR=20;
    ctx.args.p3_min_size=20;ctx.args.p3_max_size=20;ctx.args.p3_opt_size=20;
    ctx.args.p3_min_tm=40;ctx.args.p3_max_tm=80;
    ctx.args.p3_min_gc=10;ctx.args.p3_max_gc=90;
    Thal::init("primer3/src/primer3_config",50,1.5,0.6,200,37);
    auto* settings=p3_create_global_settings();
    settings->primer_task=pick_primer_list;settings->pick_internal_oligo=0;
    settings->p_args.min_size=20;settings->p_args.max_size=20;settings->p_args.opt_size=20;
    settings->p_args.min_tm=40;settings->p_args.max_tm=80;
    settings->p_args.min_gc=10;settings->p_args.max_gc=90;
    settings->pr_min[0]=20;settings->pr_max[0]=500;
    auto* sequence=create_seq_arg();sequence->sequence=strdup(target.c_str());
    sequence->ok_regions.any_left=0;sequence->ok_regions.any_right=0;
    sequence->ok_regions.any_pair=0;sequence->ok_regions.count=1;
    sequence->ok_regions.left_pairs[0][0]=10;sequence->ok_regions.left_pairs[0][1]=60;
    sequence->ok_regions.right_pairs[0][0]=300;sequence->ok_regions.right_pairs[0][1]=60;
    auto* raw=choose_primers(settings,sequence);assert(raw);
    auto candidates=extract_all(raw,sequence);
    destroy_p3retval(raw);destroy_seq_args(sequence);p3_destroy_global_settings(settings);
    candidates.left_oligos.resize(std::min<std::size_t>(5,candidates.left_oligos.size()));
    candidates.right_oligos.resize(std::min<std::size_t>(5,candidates.right_oligos.size()));
    build_candidate_pairs(candidates,target,ctx.args);assert(!candidates.pairs.empty());
    const auto selected=candidates.pairs.front();
    ctx.tmpl=target;ctx.sequences={target,target,target};ctx.labels={"one","two","three"};
    const auto left_terminal=selected.left.start+selected.left.length-1;
    ctx.sequences[1][left_terminal]=ctx.sequences[1][left_terminal]=='A'?'C':'A';
    ctx.sequences[2][selected.right.start]='N';
    ctx.pdr_regions={static_cast<index_t>(selected.left.start),static_cast<index_t>(selected.right.start)};
    std::ostringstream captured;
    auto* original_output=std::cout.rdbuf(captured.rdbuf());
    PrimerSelStage stage;stage.run(ctx);
    std::cout.rdbuf(original_output);
    std::cout << captured.str();
    for(const auto* token : {"Pair MSA ranking: segment 0, PDR 0", "Coverage (%)",
            "3-prime match (%)", "Bound (%)", "Retention reason", "Full ranking"})
        assert(captured.str().find(token)!=std::string::npos);
    assert(ctx.candidate_primers.size()==1);
    const auto& out=ctx.candidate_primers.front();
    assert(out.pairs_required && out.pairs.size()==1);
    const auto& metrics=out.pairs.front().msa;
    assert(std::abs(metrics.joint_coverage-1.0/3)<1e-12);
    assert(std::abs(metrics.unknown_fraction-1.0/3)<1e-12);
    assert(metrics.sequence_count==3);
    assert(metrics.joint_bound_fraction>0 && metrics.joint_bound_fraction<=1.0/3);
    assert(metrics.binding_concentration_nM==ctx.args.dna_conc);
    assert(metrics.binding_temperature_c==ctx.args.binding_temp);
    std::ifstream report(ctx.args.output_file+".segment0.pdr0.pair-msa.tsv");
    assert(report);
    std::string header;std::getline(report,header);
    assert(header.find("joint_coverage")!=std::string::npos && header.find("kept")!=std::string::npos);
    assert(header.find("joint_bound_fraction")!=std::string::npos);
    assert(header.find("binding_concentration_nM")!=std::string::npos);
    assert(header.find("weighted_mismatch")==std::string::npos);
    assert(header.find("retention_reason")!=std::string::npos);
    std::string first_row; std::getline(report,first_row);
    assert(first_row.find("\t1\tkept")!=std::string::npos);
    // Unknown binding sites must stop the run before dimer selection, with
    // a complete diagnostic ranking written before the error is reported.
    ctx.args.output_file+="-unknown";
    ctx.sequences.assign(3,std::string(target.size(),'N'));
    ctx.candidate_primers.clear();
    bool failed=false;
    original_output=std::cout.rdbuf(captured.rdbuf());
    try {stage.run(ctx);}
    catch(const std::runtime_error& e) {
        failed=std::string(e.what()).find("No positive joint-binding candidate pairs")!=std::string::npos;
    }
    std::cout.rdbuf(original_output);
    assert(failed && ctx.candidate_primers.empty());
    std::ifstream rejected(ctx.args.output_file+".segment0.pdr0.pair-msa.tsv");
    assert(rejected);std::string line;std::getline(rejected,line);std::size_t rejected_count=0;
    while(std::getline(rejected,line)) {
        assert(line.find("\t0\tzero_joint_bound_fraction")!=std::string::npos);++rejected_count;
    }
    assert(rejected_count>0);
    std::cout << "PASS: candidate-generation stage scores and retains MSA pairs and writes the audit report\n";
}
