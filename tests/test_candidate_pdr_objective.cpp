#include "risk_optimizer.hpp"
#include <random>

int main(int argc,char** argv) {
    assert(argc==2);
    std::mt19937 rng(91);std::string sequence;
    for(int i=0;i<1000;++i)sequence+="ACGT"[rng()%4];
    std::vector<std::string> rows={sequence,sequence,sequence};
    for(std::size_t i=100;i<900;i+=17) rows[1][i]=rows[1][i]=='A'?'C':'A';
    for(std::size_t i=250;i<800;i+=19) rows[2][i]=rows[2][i]=='A'?'C':'A';
    std::vector<std::string> labels={"one","two","three"};
    for(const auto& mode:{"primer-coverage","primer-binding"}) {
        Args args;args.pdr_objective=mode;args.pdr_top_primers=3;args.pdr_min_candidates=1;
        args.p3_min_tm=40;args.p3_max_tm=80;args.p3_min_gc=10;args.p3_max_gc=90;args.temp=60;
        RiskOptimizer optimizer(labels,rows,40,252,420,80,80,args);
        const auto selected=optimizer.search(0,10000,.1);
        assert(!selected.empty());optimizer.validate_PDR(selected);
        const std::string path=std::string(argv[1])+"."+mode+".tsv";
        optimizer.write_objective_report(path,selected);
        std::ifstream file(path);assert(file);
        std::string line;std::getline(file,line);
        assert(line.find("mean_quality")!=std::string::npos);
        std::vector<double> costs;std::size_t chosen=0;
        bool distinct_strands=false;std::map<int,std::map<std::string,double>> at;
        while(std::getline(file,line)) {
            std::istringstream stream(line);std::vector<std::string> values;std::string v;
            while(std::getline(stream,v,'\t'))values.push_back(v);
            assert(values.size()==16 && values[0]==mode);
            const double quality=std::stod(values[7]),cost=std::stod(values[12]);
            assert(quality>=0 && quality<=1);
            assert(std::abs(cost-1600*(1-quality))<1e-9);
            at[std::stoi(values[2])][values[1]]=cost;
            if(std::string(mode)=="primer-coverage")assert(values[10]=="." && values[14]==".");
            else assert(values[10]!="." && values[14]=="60" && values[15]=="200");
            if(values[13]=="1") {++chosen;costs.push_back(cost);}
        }
        for(const auto& p:at)if(p.second.at("LEFT")!=p.second.at("RIGHT")) distinct_strands=true;
        assert(distinct_strands && chosen==selected.size());
        std::sort(costs.rbegin(),costs.rend());double expected=0;
        for(std::size_t i=0;i<std::size_t(std::ceil(ALPHA*costs.size()));++i)expected+=costs[i];
        assert(std::abs(optimizer.score(selected,ALPHA)-expected)<1e-8);
    }
    std::cout << "PASS: experimental PDR objectives, side-specific costs, tiling validation, unchanged aggregate score and audit values\n";
}
