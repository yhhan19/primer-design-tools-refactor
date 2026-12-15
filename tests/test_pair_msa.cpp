#include "utility.hpp"
#include "thal.hpp"
#include <cmath>
Oligo oligo(int start) { Oligo o{}; o.seq="AAAA";o.start=start;o.length=4;return o; }
PrimerResult pair(int left) {PrimerResult p;p.left=oligo(left);p.right=oligo(8);return p;}
bool eq(double a,double b){return std::abs(a-b)<1e-12;}
int main(int argc, char** argv){
    assert(argc==2);
    Thal::init(argv[1],50,1.5,0.6,200,37);
    Args args;args.pair_max_mismatches=0;args.pair_3prime_window=1;
    PrimerOutput out;out.pairs={pair(0)};
    std::vector<std::string> msa(2,std::string(12,'A'));
    msa[0][0]='C';msa[1][11]='C';
    score_candidate_pairs_msa(out,msa,args);
    // Each primer independently matches half the rows; neither row matches both.
    assert(eq(out.pairs[0].msa.joint_coverage,0));
    assert(eq(out.pairs[0].msa.joint_3prime_match,1));
    args.pair_max_mismatches=1;
    score_candidate_pairs_msa(out,msa,args);
    assert(eq(out.pairs[0].msa.joint_coverage,1));
    msa[0][0]='A';msa[0][3]='C';
    score_candidate_pairs_msa(out,msa,args);
    assert(eq(out.pairs[0].msa.joint_coverage,0.5));
    msa[1][11]='A';msa[1][8]='C';
    score_candidate_pairs_msa(out,msa,args);
    assert(eq(out.pairs[0].msa.joint_coverage,0));
    assert(eq(out.pairs[0].msa.joint_3prime_match,0));
    args.pair_max_3prime_mismatches=1;
    score_candidate_pairs_msa(out,msa,args);
    assert(eq(out.pairs[0].msa.joint_coverage,1));
    msa={std::string(12,'A'),std::string(12,'A'),std::string(12,'A'),"AAA"};
    msa[1][0]='-';msa[2][8]='N';
    score_candidate_pairs_msa(out,msa,args);
    assert(eq(out.pairs[0].msa.joint_coverage,0.25));
    assert(eq(out.pairs[0].msa.unknown_fraction,0.75));
    msa={std::string(12,'N')};
    score_candidate_pairs_msa(out,msa,args);
    assert(eq(out.pairs[0].msa.joint_coverage,0));
    assert(eq(out.pairs[0].msa.unknown_fraction,1));
    assert(eq(out.pairs[0].msa.joint_bound_fraction,0));
    // Ranking, retention and removal of primers that lost all partners.
    out.pairs={pair(0),pair(4)};out.left_oligos={oligo(0),oligo(4)};out.right_oligos={oligo(8)};
    args.pair_max_mismatches=0;args.pair_max_3prime_mismatches=0;
    args.pair_max_return=1;
    msa={std::string(12,'A'),std::string(12,'A')};msa[1][0]='C';
    score_candidate_pairs_msa(out,msa,args);
    assert(out.pairs.front().left.start==4);
    assert(retain_candidate_pairs_msa(out,args)==1);
    assert(out.left_oligos.size()==1 && out.left_oligos.front().start==4);
    // Complete ties may keep more than the cap.
    out.pairs={pair(0),pair(4)};out.left_oligos={oligo(0),oligo(4)};
    msa={std::string(12,'A')};
    score_candidate_pairs_msa(out,msa,args);
    assert(retain_candidate_pairs_msa(out,args)==2);
    args.pair_max_return=0; // no cap: all eligible pairs
    assert(retain_candidate_pairs_msa(out,args)==2);
    // A zero-score boundary tie must not resurrect unusable candidates.
    PrimerOutput many;
    for(int i=0;i<659;++i) {
        auto p=pair(i*4);p.msa.sequence_count=2;
        p.msa.joint_bound_fraction=i<55?.25:0;
        many.pairs.push_back(p);many.left_oligos.push_back(p.left);
    }
    many.right_oligos={oligo(8)};
    const auto ranked=many.pairs;
    assert(retain_candidate_pairs_msa(many,args)==55);
    assert(many.left_oligos.size()==55);
    assert(pair_msa_retention_reason(ranked,55,55)=="zero_joint_bound_fraction");
    auto scarce=many;scarce.pairs.resize(3);
    assert(retain_candidate_pairs_msa(scarce,args)==3);
    // The cap limits eligible pairs.
    {auto capped=many;args.pair_max_return=10;
     assert(retain_candidate_pairs_msa(capped,args)==55); // all 55 tie at .25
     args.pair_max_return=0;}
    auto empty=many;
    for(auto& p:empty.pairs)p.msa.joint_bound_fraction=0;
    assert(retain_candidate_pairs_msa(empty,args)==0);
    assert(empty.pairs.empty() && empty.left_oligos.empty() && empty.right_oligos.empty());
    bool rejected=false;
    try{score_candidate_pairs_msa(out,{},args);}catch(const std::invalid_argument&){rejected=true;}
    assert(rejected);
    std::cout << "PASS: joint MSA coverage, strand-aware terminal mismatches, unknowns, ranking, minimums and ties\n";
}
