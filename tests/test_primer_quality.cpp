#include "primer_quality.hpp"
#include "thal.hpp"
#include <limits>

bool near(double a,double b){return std::abs(a-b)<1e-12;}
int main(int argc,char** argv) {
    assert(argc==2);
    Args args;args.temp=60;
    const std::string sequence="ACGTTGCAAGTCGATGCTAC";
    Oligo oligo{};oligo.seq=sequence;oligo.start=0;oligo.length=sequence.size();
    auto terminal=sequence,internal=sequence,unknown=sequence,gap=sequence;
    terminal.back()='A';internal[5]='A';unknown[7]='N';gap[8]='-';
    std::vector<std::string> rows={sequence,terminal,internal,unknown,gap,"AAA"};
    PrimerQualityEvaluator coverage(rows,args,false);
    const auto c=coverage.evaluate(oligo,false);
    assert(near(c.coverage,2.0/6) && near(c.exact_3prime_match,2.0/6));
    assert(near(c.known_fraction,.5) && !c.binding_evaluated);
    Thal::init(argv[1],args.mv,args.dv,args.dntp,args.dna_conc,args.temp);
    PrimerQualityEvaluator binding(rows,args,true);
    const auto b=binding.evaluate(oligo,false);
    double expected=0;
    // A 3-prime-window mismatch (terminal) binds zero; the internal mismatch still binds.
    for(const auto& site:{sequence,internal})
        expected+=Thal::compute_target_fraction_bound(sequence,revcomp(site),60,200).fraction1/6;
    assert(b.binding_evaluated && near(b.mean_bound_fraction,expected));
    assert(near(binding.evaluate(oligo,false).mean_bound_fraction,expected)); // Cached repeat.
    std::vector<std::string> failed={terminal};
    PrimerQualityEvaluator gated(failed,args,true);
    const auto zero_coverage=gated.evaluate(oligo,false);
    assert(zero_coverage.coverage==0 && zero_coverage.mean_bound_fraction==0);
    Oligo right=oligo;right.seq=revcomp(sequence);
    auto right_terminal=right.seq;right_terminal[0]='A';
    std::vector<std::string> right_rows={right.seq,right_terminal};
    PrimerQualityEvaluator reverse(right_rows,args,true);
    const auto r=reverse.evaluate(right,true);
    assert(r.coverage==.5 && r.exact_3prime_match==.5);
    assert(near(r.mean_bound_fraction,
        Thal::compute_target_fraction_bound(sequence,right.seq,60,200).fraction1/2));
    std::vector<PrimerQuality> candidates={{.8,.8,.1,1,true},{.6,.6,.9,1,true},{.1,.1,.2,1,true}};
    const auto top=summarize_pdr_candidates(candidates,2,"primer-coverage");
    assert(near(top.quality,.7) && near(top.coverage,.7) && top.used==2);
    for(int i=0;i<100;++i)candidates.push_back({.05,.05,.05,1,true});
    assert(near(summarize_pdr_candidates(candidates,2,"primer-coverage").quality,.7));
    assert(near(summarize_pdr_candidates(candidates,2,"primer-binding").quality,.55));
    const auto scarce=summarize_pdr_candidates({{.8,.8,0,1,false},{.6,.6,0,1,false}},5,"primer-coverage");
    assert(near(scarce.quality,.28) && scarce.used==2 && scarce.candidates==2);
    assert(summarize_pdr_candidates({},5,"primer-coverage").quality==0);
    bool rejected=false;
    try {summarize_pdr_candidates({c},2,"primer-binding");}
    catch(const std::invalid_argument&){rejected=true;}
    assert(rejected);
    std::cout << "PASS: individual variant coverage, strand orientation, 3-prime-gated binding, repeated sites, best-N averages and scarcity\n";
}
