#include "primer_quality.hpp"
#include <cassert>

int main(int argc,char**) {
    assert(argc==2);
    // Identical marginal quality can hide disjoint variant coverage.
    PDRPrimerProfile a,b,c;
    a.sites={{true,true,true,.8},{true,false,false,.1}};
    b.sites=a.sites;
    c.sites={{true,false,false,.1},{true,true,true,.8}};
    a.binding_evaluated=b.binding_evaluated=c.binding_evaluated=true;
    const auto same=joint_primer_quality(a,b),different=joint_primer_quality(a,c);
    assert(same.coverage==.5 && different.coverage==0);
    assert(same.exact_3prime_match==.5 && different.exact_3prime_match==0);
    assert(std::abs(same.mean_bound_fraction-.45)<1e-12);
    assert(std::abs(different.mean_bound_fraction-.1)<1e-12);
    // Binding remains nonzero for mismatch failures. Unknowns contribute zero
    // with the original number of rows retained as the denominator.
    c.sites[0].known=false;
    const auto unknown=joint_primer_quality(a,c);
    assert(unknown.known_fraction==.5 && unknown.coverage==0);
    assert(std::abs(unknown.mean_bound_fraction-.05)<1e-12);
    auto best=summarize_pdr_candidates({same,different},3,"primer-coverage");
    assert(std::abs(best.quality-1.0/6)<1e-12 && best.used==2);
    assert(summarize_pdr_candidates({},5,"primer-coverage").quality==0);
    // Final scoring must exactly match the threshold surrogate at its minimum,
    // including noninteger alpha * number of region pairs and tied losses.
    const std::vector<risk_t> losses={.2,.8,.4,.8};
    for(const double alpha:{0.,.1,.25,.4,.5,1.}) {
        double minimum=std::numeric_limits<double>::infinity();
        for(const double u:{0.,.2,.4,.8,1.}) {
            double value=0;
            for(const double r:losses)value+=std::max(r-u,0.)+alpha*u;
            minimum=std::min(minimum,value);
        }
        assert(std::abs(joint_pdr_tail_score(losses,alpha)-minimum)<1e-12);
    }
    assert(joint_pdr_tail_score({},.1)==0);
    assert(joint_pdr_tail_score({0,0},.1)==0);
    assert(std::abs(joint_pdr_tail_score({1,1},.1)-.2)<1e-12);
    bool rejected=false;
    try {joint_primer_quality(a,PDRPrimerProfile{});}catch(const std::invalid_argument&){rejected=true;}
    assert(rejected);
    std::cout << "PASS: joint variant correlation, ungated weaker-side binding, unknowns, scarcity and exact fractional tail\n";
}
