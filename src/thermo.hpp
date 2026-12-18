#pragma once
#include "utility.hpp"

// Apply --dimer-weight before any dimer energy is computed or cached.
void configure_dimer_weight(const Args& args);

// Thal::init from args (Primer3 thermodynamic tables, salts, temperature) plus
// configure_dimer_weight. Called before any component computes energies.
void init_thermo(const Args& args);

// True if the oligo (5'->3', as ordered) forms a self-dimer that breaks the hard 3' rules
// (a perfect 3'-3' match of >= --dimer-forbid-3prime-match nt, or a 3'-3' overlap of
// >= --dimer-forbid-3prime-mismatch nt with at most one mismatch). Such a primer can never
// be in a clean panel, so it is dropped before layout and candidate generation.
// Needs configure_dimer_weight(args) (it reads the rule settings); false when both are off.
bool self_dimer_forbidden(const std::string& oligo);
