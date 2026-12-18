#pragma once
#include "utility.hpp"

// Off-target screening of candidate pairs against args.ref_file.
//
// Takes one PrimerOutput per window (any mix of segments) and returns the
// screened outputs in the same order, with each window's pdr_left, pdr_right and
// segment_id preserved. Without a reference file the candidates are returned
// unchanged. Paired mode writes <prefix>.offtarget-amplicons.tsv; single mode
// writes <prefix>.offt. Labels in those reports are OUT<i>, where i is the
// window's position in `candidates`, so callers must keep a stable order.
std::vector<PrimerOutput> screen_off_target(const std::vector<PrimerOutput>& candidates,
                                            const Args& args, const std::string& output_prefix);
