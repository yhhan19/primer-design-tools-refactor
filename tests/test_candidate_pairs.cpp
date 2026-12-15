#include "pipeline.hpp"
#include <random>
#include <cstdio>
int main(int argc, char** argv) {
    assert(argc==2);
    Thal::init(argv[1],50,1.5,0.6,200,37);
    std::mt19937 rng(91);
    std::string target;
    for(int i=0;i<500;++i) target += "ACGT"[rng()%4];
    Args args;
    args.p3_min_tm=40; args.p3_max_tm=80;
    args.p3_min_gc=10; args.p3_max_gc=90;
    auto* settings=p3_create_global_settings();
    settings->primer_task=pick_primer_list;
    settings->pick_internal_oligo=0;
    settings->num_return=5;
    settings->p_args.min_tm=40; settings->p_args.max_tm=80;
    settings->p_args.min_gc=10; settings->p_args.max_gc=90;
    settings->p_args.salt_conc=args.mv; settings->p_args.divalent_conc=args.dv;
    settings->p_args.dntp_conc=args.dntp; settings->p_args.dna_conc=args.dna_conc;
    settings->pr_min[0]=settings->p_args.max_size; settings->pr_max[0]=500;
    auto* sequence=create_seq_arg();
    sequence->sequence=strdup(target.c_str());
    sequence->ok_regions.any_left=0; sequence->ok_regions.any_right=0;
    sequence->ok_regions.any_pair=0; sequence->ok_regions.count=1;
    sequence->ok_regions.left_pairs[0][0]=10; sequence->ok_regions.left_pairs[0][1]=60;
    sequence->ok_regions.right_pairs[0][0]=300; sequence->ok_regions.right_pairs[0][1]=60;
    auto* raw=choose_primers(settings,sequence);
    if(raw && raw->glob_err.data) std::cerr << raw->glob_err.data << "\n";
    if(raw && raw->per_sequence_err.data) std::cerr << raw->per_sequence_err.data << "\n";
    assert(raw && raw->fwd.num_elem>0 && raw->rev.num_elem>0);
    auto output=extract_all(raw,sequence);
    destroy_p3retval(raw); destroy_seq_args(sequence); p3_destroy_global_settings(settings);
    output.left_oligos.resize(std::min<std::size_t>(5,output.left_oligos.size()));
    output.right_oligos.resize(std::min<std::size_t>(5,output.right_oligos.size()));
    const auto pairing_stats=build_candidate_pairs(output,target,args);
    assert(pairing_stats.combinations==output.left_oligos.size()*output.right_oligos.size());
    assert(pairing_stats.accepted==output.pairs.size());
    assert(pairing_stats.accepted<=pairing_stats.combinations);
    assert(output.pairs_required && output.pairs.size()>1);
    for(const auto& pair:output.pairs) {
        assert(pair.product_size>=args.len_amp_min && pair.product_size<=args.len_amp);
        assert(pair.product_size==std::size_t(pair.right.start+pair.right.length-pair.left.start));
        assert(pair.left.seq==target.substr(pair.left.start,pair.left.length));
        assert(pair.right.seq==target.substr(pair.right.start,pair.right.length));
    }
    std::vector<std::string> labels,seqs;
    convert({output},labels,seqs);
    assert(labels.size()==output.left_oligos.size()+output.right_oligos.size());
    for(const auto& label:labels) assert(label.find("_P")==std::string::npos);
    auto survivors=output;
    const auto removed=survivors.left_oligos.front();
    survivors.left_oligos.erase(survivors.left_oligos.begin());
    retain_surviving_pairs(survivors);
    for(const auto& pair:survivors.pairs) assert(!same_oligo(pair.left,removed));
    auto impossible=output;
    args.len_amp_min=450; args.len_amp=480;
    const auto impossible_stats=build_candidate_pairs(impossible,target,args);
    assert(impossible_stats.accepted==0);
    assert(impossible.pairs.empty());
    args.pdr_search="fixed";
    const auto fixed_stats=build_candidate_pairs(impossible,target,args);
    assert(fixed_stats.accepted==pairing_stats.accepted);
    // Pair construction does not repeat individual thermodynamic screening.
    // Changing the pairing-stage Tm settings must not discard existing oligos.
    auto direct=output;
    auto direct_args=Args{};
    direct_args.p3_min_tm=100; direct_args.p3_max_tm=110; direct_args.p3_opt_tm=105;
    assert(build_candidate_pairs(direct,target,direct_args).accepted==pairing_stats.accepted);
    direct.left_oligos.front().seq[0]=direct.left_oligos.front().seq[0]=='A'?'C':'A';
    bool mismatch_rejected=false;
    try { build_candidate_pairs(direct,target,direct_args); }
    catch (const std::runtime_error&) { mismatch_rejected=true; }
    assert(mismatch_rejected); // Coordinate/sequence sanity checks still apply.
    // Restrict a target to one permitted pair. All objectives must
    // select it even though other individual candidates are still available.
    output.pairs.resize(1);
    KPartiteGraph graph({output},58,62);
    auto valid=[&](const std::vector<index_t>& sol) {
        return same_oligo(output.left_oligos[sol[0]],output.pairs[0].left) &&
               same_oligo(output.right_oligos[sol[1]],output.pairs[0].right);
    };
    double score;
    assert(valid(graph.solve_sum_sa(5,20,1000,0.9,score)));
    assert(valid(graph.solve_rank_bottleneck_sa(5,20,1000,0.9,0,score)));
    // Losing the only permitted combination must trigger filter relaxation,
    // even when other individual primers remain on both sides.
    RemovalSets removals; removals.num_return=1;
    for(std::size_t i=0;i<output.left_oligos.size();++i)
        if(same_oligo(output.left_oligos[i],output.pairs[0].left)) removals.remove_left.insert(i);
    assert(removals.all_removed(output));
    impossible.pairs.clear();
    bool rejected=false;
    try { KPartiteGraph bad({impossible},58,62); } catch(const std::invalid_argument&) {rejected=true;}
    assert(rejected);
    std::cout << "PASS: direct candidate pairing without Primer3 rechecks, geometry, filtering, pair constraints and SA objectives\n";
}
