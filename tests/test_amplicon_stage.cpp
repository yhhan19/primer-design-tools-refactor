#include "pipeline.hpp"
int main(int argc,char** argv){
    assert(argc==2);const std::string prefix=argv[1];
    Args args;args.output_file=prefix;
    std::vector<PrimerOutput> candidates, screened;
    args.ref_file=prefix+".fa";args.dg_thres=0;
    args.threshold=0;args.kmer_len=4;args.chunk_size=20;
    args.block_size=7;args.nthreads=2;args.off_target_amp_max=60;
    Oligo left{},right{},alternative{};
    left.seq="ACGTTGCACTGA";left.start=0;left.length=12;
    right.seq="TCCGATAGGTCA";right.start=32;right.length=12;
    alternative.seq="GATCTAGCCTAG";alternative.start=33;alternative.length=12;
    PrimerOutput out;out.pairs_required=true;out.left_oligos={left};out.right_oligos={right,alternative};
    for(const auto& r:out.right_oligos){PrimerResult p;p.left=left;p.right=r;p.product_size=44;p.msa.sequence_count=3;out.pairs.push_back(p);}
    candidates={out};
    {std::ofstream f(args.ref_file);f<<">background\n"<<std::string(15,'N')<<left.seq<<std::string(20,'N')<<right.seq<<'\n';}
    auto run = [&] { screened = screen_off_target(candidates, args, args.output_file); };
    std::cout << "\nCase: inward-facing sites on one contig\n"
              << "Ground truth: background [15,59), 44 bp; reject 1 of 2 pairs\n";
    run();
    const auto& filtered=screened.front();
    assert(filtered.pairs.size()==1 && filtered.pairs.front().right.seq==alternative.seq);
    assert(filtered.left_oligos.size()==1 && filtered.right_oligos.size()==1);
    assert(filtered.pairs.front().msa.sequence_count==3);
    {std::ifstream f(prefix+".offtarget-amplicons.tsv");std::string header,line;std::getline(f,header);std::getline(f,line);assert(line.find("background\t15\t59\t44\t0\t0")!=std::string::npos);}
    // A single high-affinity site must preserve both combinations.
    {std::ofstream f(args.ref_file);f<<">background\n"<<left.seq<<std::string(70,'N')<<'\n';}
    std::cout << "\nCase: isolated forward site\n"
              << "Ground truth: 0 products; reject 0 of 2 pairs\n";
    run();assert(screened.front().pairs.size()==2);

    auto check_no_product = [&](const char* label, const std::string& reference) {
        std::cout << "\nCase: " << label
                  << "\nGround truth: 0 products; reject 0 of 2 pairs\n";
        {std::ofstream f(args.ref_file);f<<reference;}
        run();
        assert(screened.front().pairs.size()==2);
        std::ifstream report(prefix+".offtarget-amplicons.tsv");
        std::string line;
        assert(std::getline(report,line) && !std::getline(report,line));
    };
    check_no_product("sites on separate contigs",
                     ">forward\n"+left.seq+"\n>reverse\n"+right.seq+"\n");
    check_no_product("outward-facing sites",
                     ">background\n"+right.seq+std::string(20,'N')+left.seq+"\n");
    check_no_product("61 bp product exceeds the 60 bp maximum",
                     ">background\n"+left.seq+std::string(37,'N')+right.seq+"\n");

    std::cout << "\nCase: 60 bp product at the inclusive maximum\n"
              << "Ground truth: background [0,60), 60 bp; reject 1 of 2 pairs\n";
    {std::ofstream f(args.ref_file);f<<">background\n"<<left.seq<<std::string(36,'N')<<right.seq<<'\n';}
    run();
    const auto& boundary=screened.front();
    assert(boundary.pairs.size()==1 && boundary.pairs.front().right.seq==alternative.seq);
    {std::ifstream f(prefix+".offtarget-amplicons.tsv");std::string line;
     assert(std::getline(f,line) && std::getline(f,line));
     assert(line.find("background\t0\t60\t60\t0\t0")!=std::string::npos);
     assert(!std::getline(f,line));}
    // No silent cutoff relaxation if every pair makes an unwanted product.
    candidates.front().pairs.resize(1);
    {std::ofstream f(args.ref_file);f<<">background\n"<<left.seq<<std::string(20,'N')<<right.seq<<'\n';}
    bool failed=false;
    std::cout << "\nCase: the only candidate pair forms a product\n"
              << "Ground truth: background [0,44), 44 bp; reject 1 of 1 pair and stop\n";
    try{run();}catch(const std::runtime_error& e){failed=std::string(e.what()).find("left no valid pairs")!=std::string::npos;}
    assert(failed);

    args.off_target_mode = "single";
    args.output_file = prefix + ".single";
    screened.clear();
    for (const auto& path : {prefix + ".missing.fa", fs::current_path().string()}) {
        args.ref_file = path;
        bool reference_error = false;
        try {
            run();
        } catch (const std::runtime_error& error) {
            const std::string message = error.what();
            reference_error = message.find("off-target reference") != std::string::npos &&
                              message.find(path) != std::string::npos;
        }
        assert(reference_error);
        assert(screened.empty());
        assert(!fs::exists(args.output_file + ".offt"));
    }
    std::cout<<"PASS: screen_off_target rejects only offending pairs, preserves isolated hits/metrics and fails explicitly when no pair survives\n";
}
