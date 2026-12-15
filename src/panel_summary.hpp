#pragma once
#include "utility.hpp"

// Writes <output_prefix>.summary.svg for the final panel, read after
// save_coverage_report (it takes coverage from <output_prefix>.coverage.tsv):
//  1. run summary: key settings and headline results;
//  2. per-amplicon robustness: joint coverage and joint bound fraction over the MSA;
//  3. per-primer mismatch profile: share of MSA rows by mismatch class, using the same
//     counting as the coverage limits (assess_primer_variant, --pair-3prime-window).
void write_panel_summary_svg(const std::string& output_prefix, const Args& args,
                             const std::vector<SegmentContext>& segments,
                             const std::vector<PrimerResult>& solution);

// Writes <output_prefix>.expansion-changes.svg when PDR expansion changed the panel:
// per pool, the selection terms before -> after (forbidden 3' matches, primers past the
// dimer cutoff, dimer load and band, min/mean pair binding); then one row per primer whose
// oligo or PDR window changed (coordinates, window, own mean bound fraction, worst dimer
// bound fraction). `before`/`after` are the panels and segments around the stage; panel
// index i is the same target in both. Returns false (and writes nothing) if unchanged.
bool write_expansion_changes_svg(const std::string& output_prefix, const Args& args,
                                 const std::vector<SegmentContext>& segments_before,
                                 const std::vector<SegmentContext>& segments_after,
                                 const std::vector<PrimerResult>& before,
                                 const std::vector<PrimerResult>& after);
