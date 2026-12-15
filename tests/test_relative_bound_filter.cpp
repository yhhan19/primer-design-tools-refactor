#include "pipeline.hpp"

PrimerResult candidate(int id,double bound) {
    PrimerResult p{};
    p.left.start=id*4;p.left.length=4;p.left.seq="AAAA";
    p.right.start=400;p.right.length=4;p.right.seq="CCCC";
    p.msa.sequence_count=10;p.msa.joint_bound_fraction=bound;
    return p;
}

PrimerOutput output(const std::vector<PrimerResult>& pairs) {
    PrimerOutput out;out.pairs=pairs;
    for(const auto& p:pairs)out.left_oligos.push_back(p.left);
    if(!pairs.empty())out.right_oligos={pairs.front().right};
    return out;
}

int main(int argc,char**) {
    assert(argc==2);
    Args args;assert(args.pair_bound_relative_min==.5);
    assert(args.pair_max_return==0);
    const std::vector<PrimerResult> ranked={candidate(0,.2),candidate(1,.15),
        candidate(2,.1),candidate(3,.0999),candidate(4,.01),candidate(5,0)};
    const double cutoff=pair_msa_bound_cutoff(ranked,args);
    assert(cutoff==.1);
    auto out=output(ranked);
    assert(retain_candidate_pairs_msa(out,args)==3 && out.left_oligos.size()==3);
    assert(pair_msa_retention_reason(ranked,3,3,cutoff)=="below_relative_bound_fraction");
    assert(pair_msa_retention_reason(ranked,3,5,cutoff)=="zero_joint_bound_fraction");
    std::ostringstream log;print_pair_msa_ranking(log,ranked,3,args,"scores.tsv");
    assert(log.str().find("10% (best 20%)")!=std::string::npos);
    args.pair_bound_relative_min=1;
    out=output(ranked);assert(retain_candidate_pairs_msa(out,args)==1);
    args.pair_bound_relative_min=0;
    out=output(ranked);assert(retain_candidate_pairs_msa(out,args)==5);
    // The best binding pair need not be the first coverage-ranked candidate.
    args.pair_bound_relative_min=.8;
    assert(std::abs(pair_msa_bound_cutoff({candidate(0,.1),candidate(1,.2)},args)-.16)<1e-12);

    // A stronger expansion changes the floor for additions, never the old set.
    args.pair_bound_relative_min=.5;
    out=output({candidate(0,.1),candidate(1,.2)});
    const auto old_left=out.left_oligos;
    const std::vector<PrimerResult> additions={candidate(2,.8),candidate(3,.4),
        candidate(4,.3999),candidate(5,0)};
    assert(append_expansion_pairs(out,additions,args)==2 && out.pairs.size()==4);
    assert(out.pairs[0].msa.joint_bound_fraction==.1 && out.pairs[1].msa.joint_bound_fraction==.2);
    assert(same_oligo(out.left_oligos[0],old_left[0]) && same_oligo(out.left_oligos[1],old_left[1]));
    assert(append_expansion_pairs(out,additions,args)==0 && out.pairs.size()==4);
    assert(append_expansion_pairs(out,{candidate(6,1),candidate(7,.49)},args)==1);
    assert(out.pairs.size()==5 && out.pairs[3].msa.joint_bound_fraction==.4);
    assert(append_expansion_pairs(out,{candidate(8,0)},args)==0 && out.pairs.size()==5);
    for(const double invalid:{-.1,1.1,std::numeric_limits<double>::quiet_NaN()}) {
        args.pair_bound_relative_min=invalid;bool rejected=false;
        try {pair_msa_bound_cutoff(ranked,args);}catch(const std::invalid_argument&){rejected=true;}
        assert(rejected);
    }
    std::cout<<"PASS: relative floors, inclusive boundaries, no minimum-count fallback, max over all scores, monotonic multi-round expansion and stable old indices\n";
}
