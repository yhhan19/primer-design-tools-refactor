#include "thal.hpp"
#include <cassert>

namespace {
Oligo site(int start, const std::string& sequence) {
    Oligo o{}; o.start=start; o.seq=sequence; o.length=sequence.size(); return o;
}
bool close(double a, double b) { return std::abs(a-b)<1e-12; }
}

int main(int argc, char** argv) {
    assert(argc==2);
    Args args; args.temp=60; args.dna_conc=200;
    Thal::init(argv[1],args.mv,args.dv,args.dntp,args.dna_conc,args.temp);
    const std::string weak="AATTAATTAATTAATTAATT";
    const std::string strong="ACGCGGCGCCGCGGCCGAGC";
    const std::string right="GCGTCCGCGGCTGCGGCCGA";
    PrimerResult low,high;
    low.left=site(0,weak); high.left=site(20,strong);
    low.right=high.right=site(40,right);
    PrimerOutput out; out.pairs={low,high};
    const std::string reference=weak+strong+right;
    std::vector<std::string> rows={reference,reference};
    rows[1][25]='A'; // Internal mismatch only in the strong primer's site.
    auto expected = [&](const PrimerResult& p, const std::vector<std::string>& msa) {
        double sum=0;
        for(const auto& row:msa) {
            auto left=Thal::compute_target_fraction_bound(p.left.seq,
                revcomp(row.substr(p.left.start,p.left.length)),args.temp,args.dna_conc);
            auto r=Thal::compute_target_fraction_bound(revcomp(p.right.seq),
                row.substr(p.right.start,p.right.length),args.temp,args.dna_conc);
            sum+=std::min(left.fraction1,r.fraction1);
        }
        return sum/msa.size();
    };
    // Each primer's own mean bound fraction (reported alongside the per-row minimum).
    auto side = [&](const PrimerResult& p, bool right) {
        double sum=0;
        for(const auto& row:rows) {
            sum+= right
                ? Thal::compute_target_fraction_bound(revcomp(p.right.seq),
                      row.substr(p.right.start,p.right.length),args.temp,args.dna_conc).fraction1
                : Thal::compute_target_fraction_bound(p.left.seq,
                      revcomp(row.substr(p.left.start,p.left.length)),args.temp,args.dna_conc).fraction1;
        }
        return sum/rows.size();
    };
    score_candidate_pairs_msa(out,rows,args);
    // Both cover all variants and have exact 3' matches. The stronger duplex
    // now wins despite its extra internal mismatch (old weighted score lost).
    assert(out.pairs[0].left.start==20);
    for(const auto& p:out.pairs) {
        assert(p.msa.joint_coverage==1 && p.msa.joint_3prime_match==1);
        assert(close(p.msa.joint_bound_fraction,expected(p,rows)));
        assert(close(p.msa.left_bound_fraction,side(p,false)));
        assert(close(p.msa.right_bound_fraction,side(p,true)));
        assert(p.msa.joint_bound_fraction<=std::min(p.msa.left_bound_fraction,
                                                    p.msa.right_bound_fraction)+1e-12);
        assert(p.msa.binding_temperature_c==60 && p.msa.binding_concentration_nM==200);
    }
    const double original=out.pairs[0].msa.joint_bound_fraction;
    args.dna_conc=75;
    score_candidate_pairs_msa(out,rows,args);
    assert(out.pairs[0].msa.joint_bound_fraction<original);
    assert(close(out.pairs[0].msa.joint_bound_fraction,expected(out.pairs[0],rows)));
    assert(out.pairs[0].msa.binding_concentration_nM==75);
    // Both strands' intended 3' ends are checked, regardless of a favorable
    // shifted duplex found by the thermodynamic search.
    auto failures=std::vector<std::string>{reference,reference,reference,reference};
    failures[1][39]='A'; // left primer 3' terminus
    failures[2][40]='A'; // right primer 3' terminus in reference orientation
    failures[3][25]='N';
    out.pairs={high};
    score_candidate_pairs_msa(out,failures,args);
    const auto only=expected(high,{reference});
    assert(close(out.pairs[0].msa.joint_coverage,0.25));
    assert(close(out.pairs[0].msa.joint_bound_fraction,only/4));
    assert(close(out.pairs[0].msa.unknown_fraction,0.25));
    args.pair_max_3prime_mismatches=1;
    score_candidate_pairs_msa(out,failures,args);
    assert(close(out.pairs[0].msa.joint_coverage,0.75));
    assert(close(out.pairs[0].msa.joint_bound_fraction,
        expected(high,{failures[0],failures[1],failures[2]})*0.75));
    failures[3][25]='-';
    score_candidate_pairs_msa(out,failures,args);
    assert(close(out.pairs[0].msa.unknown_fraction,0.25));
    // Swapping variants between left and right cannot be hidden by averaging
    // the two primers independently. The score joins each row first.
    args.pair_max_3prime_mismatches=0;
    std::vector<std::string> disjoint={reference,reference};
    disjoint[0][39]='A'; disjoint[1][40]='A';
    score_candidate_pairs_msa(out,disjoint,args);
    assert(out.pairs[0].msa.joint_bound_fraction==0);
    assert(out.pairs[0].msa.joint_coverage==0);
    // Invalid concentration is rejected even for unknown sites/empty pairs.
    args.dna_conc=0; bool rejected=false;
    try { score_candidate_pairs_msa(out,disjoint,args); }
    catch(const std::invalid_argument&) { rejected=true; }
    assert(rejected);
    std::cout << "PASS: fraction ranking, per-variant joint binding, strand orientation, concentration override, 3-prime filtering, unknowns\n";
}
