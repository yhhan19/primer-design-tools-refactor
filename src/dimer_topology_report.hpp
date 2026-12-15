#pragma once
#include <cstddef>
#include <map>
#include <string>
#include <vector>

// One selected primer for the dimer topology report; sequence is physical 5'->3'.
struct DimerReportPrimer {
    std::string name;
    std::string sequence;
    std::size_t pool;
};

// Writes <output_prefix>.dimer-topology.svg for a final panel. Per pool:
//  - a pair matrix (primers in genome order, self-dimers on the diagonal) coloured by
//    the bound fraction of the weight the selection optimized (--dimer-weight), with a
//    symbol for the interaction term that sets the topology weight (one 3' end paired,
//    or an amplifiable 3'-3' overlap) and an outline for pairs past the cutoff;
//  - strips of bound fractions: optimized weight, 3'-3' overlaps between primers and
//    3'-3' overlaps of a primer with itself.
// The header states the optimized weight and what the objective leaves out.
// Bound fractions use --dna and --dimer-min-temp, like --dimer-bound-cutoff.

// Shared dimer shading (dimer-topology matrix and coverage primers): log10 bound
// fraction from kDimerColourLogMin (pale grey) through violet to kDimerColourLogMax (ink),
// clamped outside. Zero or unavailable fractions map to a neutral grey.
constexpr double kDimerColourLogMin = -7.0;
constexpr double kDimerColourLogMax = -2.0;
std::string dimer_fraction_colour(double fraction);
// Equilibrium bound fraction of a dimer with energy dg (cal/mol) at temperature_c and
// conc_nM per primer; 0 for non-finite dg.
double dimer_bound_fraction(double dg, double temperature_c, double conc_nM, bool homodimer);

// pool_tooltips: optional hover text per pool (the selection's tie-break terms).
void write_dimer_topology_svg(const std::string& output_prefix,
                              const std::vector<DimerReportPrimer>& primers, double cutoff_dg,
                              double min_c, double max_c,
                              const std::map<std::size_t, std::string>& pool_tooltips = {});
