#include "pipeline.hpp"
#include "run_log.hpp"
#include <random>
int main(int argc,char** argv){
    assert(argc==2);
    std::mt19937 rng(91);std::string target;
    for(int i=0;i<500;++i)target+="ACGT"[rng()%4];
    Args args;
    SegmentContext seg;
    std::vector<PrimerOutput> windows;
    args.output_file=argv[1];args.len_PDR=20;
    args.p3_min_size=20;args.p3_max_size=20;args.p3_opt_size=20;
    args.p3_min_tm=40;args.p3_max_tm=80;
    args.p3_min_gc=10;args.p3_max_gc=90;
    Thal::init("primer3/src/primer3_config",50,1.5,0.6,200,37);
    set_log_detail_full(true); // The per-PDR ranking is printed with --log-detail full.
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
    build_candidate_pairs(candidates,target,args);assert(!candidates.pairs.empty());
    const auto selected=candidates.pairs.front();
    seg.tmpl=target;seg.sequences={target,target,target};seg.labels={"one","two","three"};
    const auto left_terminal=selected.left.start+selected.left.length-1;
    seg.sequences[1][left_terminal]=seg.sequences[1][left_terminal]=='A'?'C':'A';
    seg.sequences[2][selected.right.start]='N';
    WindowSpec window;
    window.left_start=static_cast<index_t>(selected.left.start);window.left_length=args.len_PDR;
    window.right_start=static_cast<index_t>(selected.right.start);window.right_length=args.len_PDR;
    auto run=[&]{CandidateGenerator generator(args,seg.tmpl,seg.sequences,0);
        windows.push_back(generator.generate(window,0,args.output_file).output);};
    std::ostringstream captured;
    auto* original_output=std::cout.rdbuf(captured.rdbuf());
    run();
    std::cout.rdbuf(original_output);
    std::cout << captured.str();
    for(const auto* token : {"Pair MSA ranking: segment 0, PDR 0", "Coverage (%)",
            "3-prime match (%)", "Bound (%)", "Retention reason", "Full ranking"})
        assert(captured.str().find(token)!=std::string::npos);
    assert(windows.size()==1);
    const auto& out=windows.front();
    assert(out.pairs_required && out.pairs.size()==1);
    const auto& metrics=out.pairs.front().msa;
    assert(std::abs(metrics.joint_coverage-1.0/3)<1e-12);
    assert(std::abs(metrics.unknown_fraction-1.0/3)<1e-12);
    assert(metrics.sequence_count==3);
    assert(metrics.joint_bound_fraction>0 && metrics.joint_bound_fraction<=1.0/3);
    assert(metrics.binding_concentration_nM==args.dna_conc);
    assert(metrics.binding_temperature_c==args.binding_temp);
    std::ifstream report(args.output_file+".segment0.pdr0.pair-msa.tsv");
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
    args.output_file+="-unknown";
    seg.sequences.assign(3,std::string(target.size(),'N'));
    windows.clear();
    bool failed=false;
    original_output=std::cout.rdbuf(captured.rdbuf());
    try {run();}
    catch(const std::runtime_error& e) {
        failed=std::string(e.what()).find("No positive joint-binding candidate pairs")!=std::string::npos;
    }
    std::cout.rdbuf(original_output);
    assert(failed && windows.empty());
    std::ifstream rejected(args.output_file+".segment0.pdr0.pair-msa.tsv");
    assert(rejected);std::string line;std::getline(rejected,line);std::size_t rejected_count=0;
    while(std::getline(rejected,line)) {
        assert(line.find("\t0\tzero_joint_bound_fraction")!=std::string::npos);++rejected_count;
    }
    assert(rejected_count>0);
    std::cout << "PASS: CandidateGenerator scores and retains MSA pairs and writes the audit report\n";
}
