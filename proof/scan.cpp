// Scan every graph in a plantri -pa file. One bit per possible marked edge.
// A nonzero mask always means unresolved. This runner never counts it as a proof.
#include <algorithm>
#include <array>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include <omp.h>
#include "modular.hpp"

using Edge = std::pair<int,int>;
constexpr int LIMIT = 16;

struct Graph {
    int n = 0;
    int deg[LIMIT]{};
    int adj[LIMIT][LIMIT]{};
    int after[LIMIT][LIMIT]{};
    std::vector<Edge> edges;

    void read(const std::string& line, int k) {
        const char *p = line.c_str();
        while (*p>='0' && *p<='9') {
            n=10*n+(*p++-'0');
            if (n>=LIMIT) throw std::runtime_error("too many vertices");
        }
        if (n<4 || *p!=' ') throw std::runtime_error("bad graph header");
        ++p;
        edges.reserve(k+1);
        unsigned masks[LIMIT]{};
        for (int i=0;i<n;++i) {
            while (*p && *p!=',') {
                int j=*p++-'a';
                if (j<0 || j>=n || j==i || (masks[i]>>j&1))
                    throw std::runtime_error("invalid neighbor");
                adj[i][deg[i]++]=j;
                masks[i]|=1u<<j;
                if(i<j) edges.emplace_back(i,j);
            }
            if(deg[i]<3 || ((i+1<n) != (*p==','))) throw std::runtime_error("bad row");
            if(*p) ++p;
            for(int h=0;h<deg[i];++h) {
                after[i][adj[i][h]]=adj[i][(h+1)%deg[i]];
            }
        }
        if (*p || int(edges.size())!=k+1) throw std::runtime_error("wrong edge count");
        for (int i=0;i<n;++i) for(int j=0;j<deg[i];++j)
            if (!(masks[adj[i][j]]>>i&1)) throw std::runtime_error("asymmetric graph");
        std::sort(edges.begin(),edges.end());
    }

    // A minimal network and its plane dual both satisfy the binary model.
    // When both have n vertices, keep the smaller invariant or both on ties.
    // The invariant is the sorted list of unordered endpoint degree pairs.
    bool prefer_dual() const {
        if (int(edges.size())+2 != 2*n) return false;
        int face[LIMIT][LIMIT]{}, size[LIMIT+1]{}, nf=0;
        for(int a=0;a<n;++a) for (int t=0;t<deg[a];++t) {
            int b=adj[a][t];
            if(face[a][b]) continue;
            if(++nf>n) throw std::runtime_error("too many faces");
            int u=a,v=b;
            do {
                if (face[u][v]) throw std::runtime_error("bad rotation");
                face[u][v]=nf; ++size[nf];
                int next=after[v][u];
                u=v; v=next;
            } while (u!=a || v!=b);
        }
        if(nf!=n) throw std::runtime_error("Euler test failed");
        std::array<int,32> p{},q{};
        int m=0;
        auto code=[](int a,int b){return std::min(a,b)*64+std::max(a,b);};
        for(auto [i,j]:edges) {
            p[m]=code(deg[i],deg[j]);
            q[m]=code(size[face[i][j]],size[face[j][i]]);
            ++m;
        }
        std::sort(p.begin(),p.begin()+m);
        std::sort(q.begin(),q.begin()+m);
        return p>q;
    }
};

// Input lines are one-based in every log. Run contiguous blocks via skip/count.
int main(int argc, char** argv) {
    if (argc<4 || argc>7) {
        std::cerr<<"usage: scan k file threads [skip [count [use_duality]]]\n";
        return 1;
    }
    const int k=std::stoi(argv[1]), nth=std::stoi(argv[3]);
    const long long skip=argc>4?std::stoll(argv[4]):0;
    const long long limit=argc>5?std::stoll(argv[5]):std::numeric_limits<long long>::max();
    const bool dual=argc>6 && std::stoi(argv[6])!=0;
    if(k<5||k>24||nth<1||nth>128||skip<0||limit<0) return 1;
    std::ifstream in(argv[2]);
    if(!in) throw std::runtime_error("cannot open input");
    std::string line;
    for(long long i=0;i<skip;++i)
        if(!std::getline(in,line)) throw std::runtime_error("offset exceeds length");
    const auto t0=std::chrono::steady_clock::now();
    auto now=[&](){return std::chrono::duration<double>(std::chrono::steady_clock::now()-t0).count();};
    std::vector<modular::Engine> engines;
    engines.reserve(nth);
    for(int i=0;i<nth;++i) engines.emplace_back(k);
    const unsigned DUAL=1u<<31;
    long long done=0,filtered=0,open=0;
    const int block=16384;
    for(;;) {
        std::vector<std::string> lines;
        while(done+int(lines.size())<limit && int(lines.size())<block && std::getline(in,line))
            lines.emplace_back(line);
        if(in.bad()) throw std::runtime_error("read failure");
        if(lines.empty()) break;
        std::vector<unsigned> results(lines.size(),~0u);
        #pragma omp parallel for schedule(dynamic,8) num_threads(nth)
        for (int i=0;i<int(lines.size());++i) {
            Graph g;
            g.read(lines[i],k);
            if(dual && g.prefer_dual()) {
                results[i]=DUAL;
                continue;
            }
            auto& engine=engines[omp_get_thread_num()];
            engine.prepare(g.n,g.edges);
            results[i]=engine.test_all();
            if(results[i]>>(k+1)) throw std::runtime_error("invalid output mask");
        }
        for(int i=0;i<int(lines.size());++i) {
            if(results[i]==DUAL) ++filtered;
            else if(results[i]) {
                open+=__builtin_popcount(results[i]);
                std::cout<<"OPEN "<<k<<" "<<skip+done+i+1<<" "<<results[i]<<" "<<lines[i]<<"\n";
            }
        }
        done+=lines.size();
        std::cout.flush();
        std::cerr<<k<<" processed="<<done<<" dual="<<filtered<<" open="<<open<<" seconds="<<now()<<"\n";
    }
    std::cout<<"SUMMARY "<<k<<" "<<skip<<" "<<done<<" "<<filtered<<" "<<(done-filtered)*(k+1)<<" "<<open<<"\n";
    return open?2:0;
}
