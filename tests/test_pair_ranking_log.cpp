#include "utility.hpp"

int main() {
    Args args;
    std::vector<PrimerResult> ranked(6);
    for (std::size_t i=0; i<ranked.size(); ++i) {
        ranked[i].left.start=i;
        ranked[i].right.start=100+i;
        ranked[i].msa.joint_coverage=1;
        ranked[i].msa.joint_3prime_match=1;
        ranked[i].msa.joint_bound_fraction=0.9-0.1*i;
    }
    ranked[3].msa.joint_3prime_match=0.9;
    ranked[4].msa.joint_coverage=0.9;
    ranked[5].msa.joint_coverage=0.8;
    assert(pair_msa_retention_reason(ranked,2,0)=="kept");
    assert(pair_msa_retention_reason(ranked,2,2)=="lower_joint_bound_fraction");
    // 3-prime match is reported only, not ranked: the next comparison is bound fraction.
    assert(pair_msa_retention_reason(ranked,2,3)=="lower_joint_bound_fraction");
    assert(pair_msa_retention_reason(ranked,2,4)=="lower_joint_coverage");
    std::ostringstream log;
    log << std::scientific << std::setprecision(2);
    const auto flags=log.flags(); const auto precision=log.precision();
    print_pair_msa_ranking(log,ranked,2,args,"scores.tsv");
    assert(log.flags()==flags && log.precision()==precision);
    const auto text=log.str();
    for (const auto* token : {"Coverage (%)", "3-prime match (%)", "Bound (%)",
            "Retained 2/6", "lower_joint_bound_fraction", "kept", "scores.tsv",
            "Showing top 3, last kept and first dropped", "60 C, 200 nM each",
            "not absolute rejection thresholds"})
        assert(text.find(token)!=std::string::npos);
    // Percentages, not raw fractional values, appear in the comparison rows.
    assert(text.find("100")!=std::string::npos && text.find("90")!=std::string::npos);
    assert(text.find("0.9")==std::string::npos);
    std::ostringstream all,empty;
    print_pair_msa_ranking(all,ranked,ranked.size(),args,"scores.tsv");
    assert(all.str().find("Retained 6/6")!=std::string::npos);
    print_pair_msa_ranking(empty,{},0,args,"empty.tsv");
    assert(empty.str().find("Retained 0/0")!=std::string::npos);
    bool rejected=false;
    try { pair_msa_retention_reason(ranked,7,0); }
    catch (const std::invalid_argument&) { rejected=true; }
    assert(rejected);
    std::cout << "PASS: all three metrics, percent formatting, retention reasons, bounded diagnostics, stream state and empty rankings\n";
}
