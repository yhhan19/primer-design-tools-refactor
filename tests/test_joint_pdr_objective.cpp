#include "risk_optimizer.hpp"
#include <random>

int main(int argc,char** argv) {
    assert(argc==2);
    std::mt19937 rng(91);std::string sequence;
    for(int i=0;i<600;++i)sequence+="ACGT"[rng()%4];
    std::vector<std::string> rows={sequence,sequence,sequence};
    for(std::size_t i=100;i<450;i+=17) rows[1][i]=rows[1][i]=='A'?'C':'A';
    for(std::size_t i=200;i<500;i+=19) rows[2][i]=rows[2][i]=='A'?'C':'A';
    std::vector<std::string> labels={"one","two","three"};
    for(const std::string search:{"midpoint","fixed"}) {
        std::vector<index_t> strict_selected;double strict_score=0;
        for(const bool relaxed:{false,true}) {
            const std::string mode="pair-binding";
            Args args;args.pdr_objective=mode;args.pdr_top_pairs=3;args.pdr_min_candidates=1;
            args.pdr_search=search;args.len_amp_min=180;args.len_amp=260;
            args.p3_min_size=args.p3_max_size=args.p3_opt_size=20;
            args.p3_min_tm=40;args.p3_max_tm=80;args.p3_min_gc=10;args.p3_max_gc=90;
            args.temp=60;args.pair_max_mismatches=0;
            // Binding ignores the total-mismatch limit (only the 3-prime window gates it),
            // so relaxing that limit alone must not change the selected layout.
            if(relaxed) args.pair_max_mismatches=20;
            RiskOptimizer optimizer(labels,rows,40,search=="fixed"?260:180,260,80,80,args);
            // Old-scale bounds and an oversized tolerance must not skip the joint search.
            std::ostringstream search_log;
            auto* old_buffer=std::cout.rdbuf(search_log.rdbuf());
            const auto selected=optimizer.search(0,10000,5);
            std::cout.rdbuf(old_buffer);std::cout<<search_log.str();
            const auto retained_at=search_log.str().find("Retained PDR solution: iteration ");
            assert(retained_at!=std::string::npos);
            const auto retained_line=search_log.str().substr(retained_at);
            const auto reported_loss=std::stod(retained_line.substr(retained_line.find("; loss ")+7));
            assert(reported_loss==optimizer.score(selected,ALPHA));
            assert(retained_line.find("; amplicons "+std::to_string(selected.size()/2)+";")!=std::string::npos);
            assert(!selected.empty() && selected.size()%2==0);optimizer.validate_PDR(selected);
            if(!relaxed) {strict_selected=selected;strict_score=optimizer.score(selected,ALPHA);}
            else {
                assert(selected==strict_selected);
                assert(optimizer.score(selected,ALPHA)==strict_score);
            }
            const std::string path=std::string(argv[1])+"."+search+"."+
                (relaxed?"relaxed":"strict")+"."+mode+".tsv";
            optimizer.write_objective_report(path,selected);
            std::ifstream file(path);assert(file);
            std::string line;std::getline(file,line);
            assert(line.find("mean_joint_coverage")!=std::string::npos);
            std::vector<double> selected_costs;std::size_t seen=0;
            while(std::getline(file,line)) {
                std::istringstream stream(line);std::vector<std::string> v;std::string field;
                while(std::getline(stream,field,'\t'))v.push_back(field);
                assert(v.size()==18 && v[0]==mode);
                const double coverage_score=std::stod(v[17]);
                assert(coverage_score>=0 && coverage_score<=1);
                const double q=std::stod(v[8]),cost=std::stod(v[13]);
                assert(q>=0 && q<=1 && std::abs(cost-(1-q))<1e-12);
                assert(std::stoul(v[7])==std::min(std::stoul(v[5]),std::size_t(3)));
                assert(v[11]!="." && v[15]=="60" && v[16]=="200");
                assert(std::stod(v[11])==q);
                if(v[14]=="1") {
                    assert(std::stoul(v[5])>0);selected_costs.push_back(cost);
                    assert(std::stoul(v[1])==selected[2*seen]);
                    assert(std::stoul(v[3])==selected[2*seen+1]);++seen;
                }
            }
            assert(seen==selected.size()/2);
            // Independent fractional tail calculation, including partial final weight.
            std::sort(selected_costs.rbegin(),selected_costs.rend());
            const double mass=ALPHA*selected_costs.size();double expected=0;
            for(std::size_t i=0;i<selected_costs.size();++i)
                expected+=std::max(0.,std::min(1.,mass-i))*selected_costs[i];
            assert(std::abs(optimizer.score(selected,ALPHA)-expected)<1e-12);
            assert(optimizer.score(selected,0)==0);
            assert(std::abs(optimizer.score(selected,1)-
                std::accumulate(selected_costs.begin(),selected_costs.end(),0.))<1e-12);
        }
    }
    std::cout << "PASS: binding-only joint costs independent of mismatch/3-prime settings, fixed/midpoint DP, audit and fractional final scoring\n";
}
