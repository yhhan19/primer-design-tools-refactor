#include "automaton.hpp"
#include <random>
#include <tuple>
void write_fasta(const std::string& p,const std::vector<std::pair<std::string,std::string>>& records){
    std::ofstream f(p);for(const auto& r:records)f<<'>'<<r.first<<" description\n"<<r.second<<'\n';assert(f);
}
auto keys(const std::vector<AmpliconHit>& hits){
    std::vector<std::tuple<std::string,std::size_t,std::size_t,std::size_t>> result;
    for(const auto& h:hits)result.emplace_back(h.contig,h.start,h.end,h.pair_index);
    return result;
}

void check_random_products(const std::string& file, const std::string& left,
                           const std::string& right, Automaton& search,
                           const std::vector<AmpliconPrimerPair>& pairs) {
    const std::string reverse_left = revcomp(left), reverse_right = revcomp(right);
    for (unsigned seed : {17, 42, 91, 123, 2026}) {
        std::mt19937 rng(seed);
        std::vector<std::pair<std::string, std::string>> contigs;
        for (int i = 0; i < 4; ++i) {
            std::string sequence(600, 'A');
            for (char& base : sequence) base = "ACGT"[rng() % 4];
            for (std::size_t slot = 0; slot < sequence.size(); slot += 30) {
                const std::string* sites[] = {&left, &right, &reverse_left, &reverse_right};
                const auto choice = rng() % 6;
                if (choice < 4) sequence.replace(slot + rng() % 15, 12, *sites[choice]);
            }
            contigs.emplace_back("contig_" + std::to_string(i), std::move(sequence));
        }
        write_fasta(file, contigs);

        constexpr std::size_t min_product = 25, max_product = 95;
        std::vector<std::tuple<std::string, std::size_t, std::size_t, std::size_t>> expected;
        for (const auto& [name, sequence] : contigs) {
            for (std::size_t start = 0; start + min_product <= sequence.size(); ++start) {
                for (std::size_t length = min_product;
                     length <= max_product && start + length <= sequence.size(); ++length) {
                    const auto end = start + length;
                    const auto right_start = end - right.size();
                    if ((sequence.compare(start, left.size(), left) == 0 &&
                         sequence.compare(right_start, right.size(), right) == 0) ||
                        (sequence.compare(start, reverse_right.size(), reverse_right) == 0 &&
                         sequence.compare(right_start, reverse_left.size(), reverse_left) == 0))
                        expected.emplace_back(name, start, end, 0);
                }
            }
        }
        std::cout << "\nRandom exact-match case, seed " << seed
                  << "\nBrute-force ground truth: " << expected.size()
                  << " products; reject " << !expected.empty() << " of 1 pair\n";
        for (const auto& [contig, start, end, pair] : expected)
            std::cout << "  " << contig << " [" << start << ',' << end
                      << "), pair " << pair << '\n';
        auto actual = keys(search.search_amplicons(
            file, pairs, 0, 0, min_product, max_product, 19, 11, 3));
        std::sort(actual.begin(), actual.end());
        std::sort(expected.begin(), expected.end());
        if (actual != expected) {
            std::cerr << "Seed " << seed << ": expected " << expected.size()
                      << " products, found " << actual.size() << '\n';
            for (const auto& hit : expected)
                if (!std::binary_search(actual.begin(), actual.end(), hit))
                    std::cerr << "Missing " << std::get<0>(hit) << ' ' << std::get<1>(hit)
                              << ' ' << std::get<2>(hit) << '\n';
            for (const auto& hit : actual)
                if (!std::binary_search(expected.begin(), expected.end(), hit))
                    std::cerr << "Unexpected " << std::get<0>(hit) << ' ' << std::get<1>(hit)
                              << ' ' << std::get<2>(hit) << '\n';
        }
        assert(actual == expected);
        std::cout << "PASS: all product coordinates and pair IDs match brute force\n";
    }
}
int main(int argc,char** argv){
    assert(argc==3);Thal::init(argv[1],50,1.5,0.6,200,37);
    const std::string prefix=argv[2],file=prefix+".fa";
    const std::string left="ACGTTGCACTGA",right="TCCGATAGGTCA";
    const std::vector<AmpliconPrimerPair> pairs={{"OUT0_L0","OUT0_R0",false,true,0,0}};
    const std::string seedless_primer = "ACGTACGTACGTACGTACGT";
    const std::string seedless_site = "ACGTACATACGTAAGTACGT";
    const std::string exact_right = "TCCGATAGGTCATCCGATAG";
    Automaton mismatch_search({"OUT0_L0","OUT0_R0"}, {seedless_primer, exact_right}, 8);
    write_fasta(prefix+".mismatches.fa", {{"mismatches", seedless_site + std::string(20,'N') + exact_right}});
    for (const std::size_t threshold : {4, 9}) { // Two substitutions, four adjacent penalties.
        const auto single = mismatch_search.search(prefix+".mismatches.fa", 0, threshold, 0, 1000, 11, 1);
        assert(std::any_of(single.begin(), single.end(), [&](const Result& hit) {
            return hit.label == "OUT0_L0" && hit.flag == 0 && hit.ref_index == 0;
        }));
        const auto paired = mismatch_search.search_amplicons(
            prefix+".mismatches.fa", pairs, threshold, 0, 60, 60, 17, 11, 2);
        assert(paired.size() == 1 && paired[0].start == 0 && paired[0].end == 60);
    }
    for (const std::size_t threshold : {2, 7}) {
        assert(mismatch_search.search_amplicons(
            prefix+".mismatches.fa", pairs, threshold, 0, 60, 60, 17, 11, 2).empty());
    }
    Automaton no_exact_base({"short"}, {"AAAA"}, 8);
    write_fasta(prefix+".no-seed.fa", {{"no-seed", "CCCC"}});
    const auto unseeded = no_exact_base.search(prefix+".no-seed.fa", 0, 8, 1, 1000, 11, 1);
    assert(std::any_of(unseeded.begin(), unseeded.end(), [](const Result& hit) {
        return hit.label == "short" && hit.flag == 0 && hit.ref_index == 0;
    }));
    const std::string long_primer = "GGGCGACCTGACGGTCCGCA";
    Automaton boundary_search({"long", "short"}, {long_primer, right}, 8);
    std::string boundary_reference(131, 'N');
    boundary_reference.replace(31, long_primer.size(), long_primer);
    boundary_reference.replace(69, right.size(), right);
    boundary_reference.replace(111, long_primer.size(), revcomp(long_primer));
    write_fasta(prefix+".single-boundary.fa", {{"boundary", boundary_reference}});
    const std::vector<std::tuple<std::string, std::size_t, std::size_t>> expected_hits = {
        {"long", 31, 0}, {"long", 111, 1}, {"short", 69, 0}
    };
    for (const std::size_t chunk_size : {1, 32, 1000}) {
        const auto hits = boundary_search.search(
            prefix+".single-boundary.fa", 0, 0, 0, chunk_size, 7, 3);
        std::vector<std::tuple<std::string, std::size_t, std::size_t>> actual_hits;
        for (const auto& hit : hits)
            actual_hits.emplace_back(hit.label, hit.ref_index, hit.flag);
        std::sort(actual_hits.begin(), actual_hits.end());
        assert(actual_hits == expected_hits);
    }
    Automaton search({"OUT0_L0","OUT0_R0"},{left,right},4);
    check_random_products(prefix+".random.fa",left,right,search,pairs);
    write_fasta(file,{{"good",std::string(15,'N')+left+std::string(20,'N')+right},
        {"inverted",std::string(7,'N')+revcomp(right)+std::string(20,'N')+revcomp(left)},
        {"single",left+std::string(70,'N')},
        {"far",left+std::string(100,'N')+right},
        {"outward",revcomp(left)+std::string(20,'N')+revcomp(right)},
        {"parallel",left+std::string(20,'N')+revcomp(right)},
        {"separate1",left},{"separate2",right}});
    auto whole=search.search_amplicons(file,pairs,0,0,1,60,1000,1024,1);
    assert(whole.size()==2);
    assert(whole[0].contig=="good" && whole[0].start==15 && whole[0].end==59);
    assert(whole[0].forward_hit.ref_index==15 && whole[0].reverse_hit.ref_index==47);
    assert(whole[1].contig=="inverted" && whole[1].start==7 && whole[1].end==51);
    auto chunked=search.search_amplicons(file,pairs,0,0,1,60,20,7,3);
    assert(keys(chunked)==keys(whole));
    auto tiny=search.search_amplicons(file,pairs,0,0,44,44,1,1,2);
    assert(keys(tiny)==keys(whole)); // Exact boundary and overlap deduplication.
    assert(search.search_amplicons(file,pairs,0,0,45,60,20,13,2).empty());
    assert(search.search_amplicons(file,pairs,0,0,1,43,20,13,2).empty());
    // A strong hit alone cannot reject a candidate pair.
    const std::string weak="AAA";
    const auto strong_dg=Thal::compute_dimer_dg(left,left);
    const auto weak_dg=Thal::compute_dimer_dg(weak,weak);
    assert(strong_dg<weak_dg);
    const auto cutoff=(strong_dg+weak_dg)/2;
    Automaton weak_search({"OUT0_L0","OUT0_R0"},{left,weak},3);
    write_fasta(prefix+".weak.fa",{{"weak",left+std::string(20,'N')+weak}});
    assert(weak_search.search_amplicons(prefix+".weak.fa",pairs,0,cutoff,1,60,20,7,2).empty());
    bool rejected=false;
    try{search.search_amplicons(prefix+".missing",pairs,0,0,1,60,20,7,2);}catch(const std::runtime_error&){rejected=true;}
    assert(rejected);
    write_fasta(prefix+".duplicate.fa",{{"same",left},{"same",right}});
    rejected=false;
    try{search.search_amplicons(prefix+".duplicate.fa",pairs,0,0,1,60,20,7,2);}catch(const std::runtime_error&){rejected=true;}
    assert(rejected);
    std::cout<<"PASS: paired chunk search, both orientations, distance, both-dG requirement, global coordinates, contigs and chunk/thread invariance\n";
}
