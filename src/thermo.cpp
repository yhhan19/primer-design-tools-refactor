#include "thermo.hpp"
#include "thal.hpp"

void configure_dimer_weight(const Args& args) {
    Thal::DimerTopologyWeight weight;
    weight.enabled = args.dimer_weight == "topology";
    weight.lambda_linear = args.dimer_lambda_linear;
    weight.forbid_perfect_3prime = args.dimer_forbid_3prime_match;
    weight.forbid_mismatch_window = args.dimer_forbid_3prime_mismatch;
    Thal::configure_dimer_topology(weight);
}

void init_thermo(const Args& args) {
    Thal::init(std::string(PRIMER3_PATH) + "/src/primer3_config", args.mv, args.dv, args.dntp,
               args.dna_conc, args.temp);
    configure_dimer_weight(args);
}

bool self_dimer_forbidden(const std::string& oligo) {
    return !Thal::dimer_forbidden_reason(oligo, oligo).empty();
}
