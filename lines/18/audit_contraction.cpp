// Independent enumeration of every labelled quotient with the marked edge.
// Verify all table systems against binary current balances, without elimination.
#include <algorithm>
#include <array>
#include <bitset>
#include <iostream>
#include <map>
#include <stdexcept>
#include <vector>
#include "exceptional_data.hpp"

template<int P,int R> struct Audit {
  using Key = std::array<int,R>;
  using Edge = std::pair<int,int>;
  using Pot = std::array<int,5>;
  using Rows = std::bitset<1<<R>;
  struct Rule{Rows holds; bool used=false;};
  std::map<Key,std::vector<Rule>> library;
  int inv[P]{};
  long long graphs=0, potentials=0, patterns=0, orders=0;
  int n,s,t;
  std::array<Edge,R+1> graph;
  std::array<Edge,R> edges;
  Pot z{};
  Key residue{}, key{}, order{};
  std::vector<int> flows;
  void load() {
    for(int i=1;i<P;i++)for(int j=1;j<P;j++)if(i*j%P==1)inv[i]=j;
    for(auto& rule:exceptional_detail::Table<P,R>::rules) {
      Key a{};
      std::copy_n(rule.a,R,a.begin());
      Rule q;
      for(int m=0;m<(1<<R);m++){
        bool ok=true;
        for(const auto& row:rule.coeff){
          int x=row[0];
          for(int i=0;i<R;i++)if(m>>i&1)x+=row[i+1];
          if(x)ok=false;
        }
        if(ok)q.holds.set(m);
      }
      library[a].push_back(q);
    }
  }
  void check_order(int j,int free) {
    if(j<R){
      for(int i=0;i<R;i++)if((free>>i&1)&&residue[i]==key[j]){
        order[j]=i;
        check_order(j+1,free^(1<<i));
      }
      return;
    }
    ++orders;
    Rows used;
    for(int f:flows){
      int m=0;
      for(int i=0;i<R;i++)m|=((f>>order[i])&1)<<i;
      used.set(m);
    }
    bool ok=false;
    for(auto& rule:library.at(key))if((used&~rule.holds).none()) {
      rule.used=true;
      ok=true;
    }
    if(!ok)throw std::runtime_error("uncovered orientation");
  }
  void check_orientation(int bits) {
    std::array<Edge,R> oriented=edges;
    for(int i=0;i<R;i++){
      auto& [a,b]=oriented[i];
      if(bits>>i&1)std::swap(a,b);
      if((a==t&&t!=0)||(b==s&&s!=0))return;
      residue[i]=(P+z[b]-z[a])%P;
    }
    flows.clear();
    int hit=0,miss=0;
    int separate[R]{};
    for(int m=0;m<(1<<R);m++){
      Pot b{};
      b[s]=-1;b[t]=1;
      for(int i=0;i<R;i++)if(m>>i&1){
        b[oriented[i].first]++;
        b[oriented[i].second]--;
      }
      if(b!=Pot{})continue;
      flows.push_back(m);
      hit|=m;miss|=~m;
      for(int i=0;i<R;i++)separate[i]|=(m>>i&1)?~m:m;
    }
    int full=(1<<R)-1;
    if((hit&miss)!=full)return;
    for(int i=0;i<R;i++)if((separate[i]&full)!=(full^(1<<i)))return;
    ++patterns;
    key=residue;
    std::sort(key.begin(),key.end());
    check_order(0,full);
  }
  void check_potential(int v) {
    if(v<n){
      if(v==s||v==t){check_potential(v+1);return;}
      for(z[v]=0;z[v]<P;z[v]++)check_potential(v+1);
      return;
    }
    Pot b{};
    b[s]=-(P+R);b[t]=P+R;
    for(auto [a,d]:edges){
      int x=inv[(P+z[d]-z[a])%P];
      if(!x)return;
      b[a]+=x;b[d]-=x;
    }
    for(int x:b)if(x%P)return;
    ++potentials;
    for(int bits=0;bits<(1<<R);bits++)check_orientation(bits);
  }
  void check_graph() {
    Pot degree{};
    for(auto [a,b]:graph){degree[a]++;degree[b]++;}
    for(int i=0;i<n;i++)if(degree[i]<3)return;
    for(int mark=0;mark<=R;mark++){
      if(mark&&graph[mark]==graph[mark-1])continue;
      for(int i=0;i<R;i++)edges[i]=graph[i+(i>=mark)];
      s=graph[mark].first;t=graph[mark].second;
      for(int swap=0;swap<2;swap++){
        ++graphs;
        z[s]=0;z[t]=1;
        check_potential(0);
        std::swap(s,t);
      }
    }
  }
  void graph_edges(int i) {
    if(i==R+1){check_graph();return;}
    for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){
      Edge e{a,b};
      if(i&&(graph[i-1]>e||(graph[i-1]==e&&a)))continue;
      graph[i]=e;
      graph_edges(i+1);
    }
  }
  void run() {
    load();
    for(n=2;n<=2*(R+1)/3;n++)graph_edges(0);
    int count=0;
    for(auto& [a,rules]:library)for(auto &r:rules){
      if(!r.used)throw std::runtime_error("unused system");
      ++count;
    }
    std::cout<<"p="<<P<<" r="<<R<<" graphs="<<graphs<<" potentials="<<potentials
             <<" orientations="<<patterns<<" orders="<<orders<<" rules="<<count<<"\n";
  }
};

int main(){
  Audit<11,5>().run();
  Audit<11,6>().run();
  Audit<13,5>().run();
  Audit<11,7>().run();
}
