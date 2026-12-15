#include "graph.hpp"
#include <cstdio>
template<class F> void rejects(F f) {
    bool caught = false;
    try { f(); } catch (const std::invalid_argument&) { caught = true; }
    assert(caught);
}
int main() {
    const char* file = "rank_bottleneck_fixture.tmp";
    {
        std::ofstream out(file);
        out << "3 2 12\n";
        for (int i=0;i<6;++i) out << i << " 0\n";
        for (int p=0;p<3;++p) for(int q=p+1;q<3;++q)
            for(int a=0;a<2;++a) for(int b=0;b<2;++b) {
                double w = (p==0 && q==1) ? -100 : (a==1 && b==1 ? -2 : -10);
                out << p*2+a << ' ' << q*2+b << ' ' << w << '\n';
            }
    }
    KPartiteGraph g{std::string(file)};
    const std::vector<index_t> best{1,1,1};
    assert(g.rank_bottleneck_score(best,0)==-100);
    assert(g.rank_bottleneck_score(best,1)==-2);
    assert(g.rank_bottleneck_score(best,2)==-2);
    // Duplicate weights: strictly-worse count must stay within k.
    for(index_t a=0;a<2;++a) for(index_t b=0;b<2;++b) for(index_t c=0;c<2;++c) {
        std::vector<index_t> sol{a,b,c};
        for(std::size_t k=0;k<3;++k) {
            std::vector<double> edges{-100, a==1&&c==1?-2.0:-10.0, b==1&&c==1?-2.0:-10.0};
            std::sort(edges.begin(),edges.end());
            assert(g.rank_bottleneck_score(sol,k)==edges[k]);
            assert(std::count_if(edges.begin(),edges.end(),[&](double w){return w<edges[k];})<=k);
        }
    }
    assert(g.dimer_sum_score(best)==-104);
    double sum_score;
    seed_random(42);
    auto sum_sol=g.solve_sum_sa(20,100,100,0.95,sum_score);
    assert(sum_score==-104 && g.dimer_sum_score(sum_sol)==sum_score);
    double threshold;
    seed_random(42);
    auto sol=g.solve_rank_bottleneck_sa(20,100,100,0.95,1,threshold);
    assert(threshold==-2 && g.rank_bottleneck_score(sol,1)==threshold);
    seed_random(99);
    auto zero=g.solve_rank_bottleneck_sa(5,20,100,0.95,0,threshold);
    double legacy;
    seed_random(99);
    auto old=g.solve_bottleneck_sa(5,20,100,0.95,legacy);
    assert(zero==old && threshold==legacy);
    rejects([&]{g.rank_bottleneck_score(best,3);});
    rejects([&]{g.rank_bottleneck_score({0,0},0);});
    rejects([&]{g.rank_bottleneck_score({0,0,2},0);});
    rejects([&]{g.solve_rank_bottleneck_sa(0,10,100,0.9,1,threshold);});
    rejects([&]{g.solve_rank_bottleneck_sa(1,10,0,0.9,1,threshold);});
    rejects([&]{g.solve_rank_bottleneck_sa(1,10,100,1.1,1,threshold);});
    std::remove(file);
    std::cout << "rank bottleneck tests passed\n";
}
