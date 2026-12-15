#pragma once
#include "utility.hpp"
#include "automaton.hpp"
#include "risk_optimizer.hpp"
#include "graph.hpp"

class Stage {
public:
    virtual ~Stage() = default;
    virtual void run(PipelineContext& ctx) = 0;
    virtual std::string name() const = 0;
    virtual std::string short_name() const = 0;
};

class PDRStage : public Stage {
public:
    std::string name() const { return "PDR"; }

    std::string short_name() const { return "pdr"; }

    void run(PipelineContext& ctx);

    ~PDRStage() {}
};

class PrimerSelStage : public Stage {
public:
    std::string name() const { return "PrimerSelection"; }

    std::string short_name() const { return "p3"; }

    void run(PipelineContext& ctx);

    ~PrimerSelStage() {}
};

class DimerStage : public Stage {
public:
    std::string name() const { return "DimerMinimization"; }

    std::string short_name() const { return "dim"; }

    void run(PipelineContext& ctx);

    ~DimerStage() {}
};

class OffTargetStage : public Stage {
public:
    std::string name() const { return "OffTargetSearch"; }

    std::string short_name() const { return "offt"; }

    void run(PipelineContext& ctx);

    ~OffTargetStage() {}
};

class Pipeline {
    std::vector<std::unique_ptr<Stage>> stages_;

public:
    void add(std::unique_ptr<Stage> s) { stages_.push_back(std::move(s)); }

    void run(PipelineContext& ctx);
};

// Non-optimized benchmark panel (--baseline greedy): a port of benchmark/naive_panel.py's
// greedy walk. Walks the consensus template taking Primer3's top pair at each step
// (same Primer3, salt and size settings as the design stages); uses no variation,
// binding filter, dimer step or expansion. Pair-MSA binding is computed for the
// reports only. Writes <prefix>.failed.tsv for uncovered spans.
class GreedyBaselineStage : public Stage {
public:
    std::string name() const { return "GreedyBaseline"; }

    std::string short_name() const { return "baseline"; }

    void run(PipelineContext& ctx);
};

class PDRExpansionStage : public Stage {
public:
    std::string name() const { return "AffectedRegionExpansion"; }

    std::string short_name() const { return "expand"; }

    void run(PipelineContext& ctx);
};

bool expansion_layout_compatible(const std::vector<PrimerResult>& original,
                                 const std::vector<PrimerResult>& trial,
                                 std::size_t terminal_slack = 0);

// Append eligible expanded alternatives without re-filtering accepted candidates
// or changing their order/oligo indices when the best available score increases.
std::size_t append_expansion_pairs(PrimerOutput& output,
                                   const std::vector<PrimerResult>& alternatives, const Args& args);

// Endpoints of every tied worst selected interaction in each pool (left/right).
std::vector<std::array<bool, 2>> minmax_expansion_targets(const std::vector<PrimerResult>& panel,
                                                          const Args& args);
