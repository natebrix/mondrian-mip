// Compare the fan projection's subset bitset and coverage bounds with a
// direct implementation, including the threshold where subset DP is skipped.
#include "fan_projection.hpp"
#include <iostream>
#include <random>
#include <set>

using Dim = long long;

template<int P, int R>
bool direct(const std::vector<Dim>& x,const std::vector<Dim>& y,Dim W,Dim H) {
  std::set<Dim> gaps{0};
  for (int i=R;i<R+P;i++){
    auto prior=gaps;
    for (Dim v:prior) if (v+y[i]<=H) gaps.insert(v+y[i]);
  }
  auto hit=[&](Dim v){return v>=0 && v%P==0 && (H/P>65535 || gaps.count(v));};
  auto width=[&](int mask) {
    Dim v=0;
    for (int i=0;i<R;i++) if(mask>>i&1)v+=x[i];
    return v;
  };
  for (int f=1;f<(1<<R);f++) if (width(f)==W) {
    std::vector<std::pair<int,Dim>> valid;
    for(int z=1;z<(1<<R);z++) if(__builtin_popcount(f&z)==1) {
      Dim gap=H;
      for(int i=0;i<R;i++) if(z>>i&1)gap-=y[i];
      if(hit(gap))valid.emplace_back(z,gap);
    }
    bool ok=true;
    for(int i=0;i<R;i++){
      Dim lo=0,hi=0;
      for(int j=0;j<R;j++){
        bool overlap=false,onlyi=false,onlyj=false;
        for(auto [z,g]:valid){
          bool a=z>>i&1,b=z>>j&1;
          overlap|=a&&b;
          onlyi|=a&&!b;
          onlyj|=b&&!a;
        }
        if((!overlap&&x[i]+x[j]>W)||(!onlyi&&x[i]>x[j]))ok=false;
        if(f>>j&1){
          if(overlap)hi+=x[j];
          if(!onlyj)lo+=x[j];
        }
      }
      if(x[i]<lo||x[i]>hi)ok=false;
    }
    if(!ok)continue;
    for(int j=R;j<R+P;j++){
      int reach=0;
      for (auto [z,g]:valid) if(hit(g-y[j]))reach|=z&f;
      if (width(reach)<x[j])ok=false;
    }
    if(ok)return true;
  }
  return false;
}

template<int P,int R> void test() {
  std::mt19937 rng(42);
  int passed=0,total=0;
  for(int q:{31,63,64,65,127,128,129,4095,65535,65536})for(int it=0;it<24;it++) {
    // Two exceptional fan rows with gaps filled by a p-tile strip form a
    // projection witness. The witness checks the interval relaxation alone.
    std::vector<Dim> x(R+P),y(R+P);
    Dim W=0,H=P*q+5;
    int split=2+(rng()%(R-3));
    for(int i=R;i<R+P;i++){
      x[i]=1+P*(10+i);
      y[i]=P*q;
      W+=x[i];
    }
    for(int i=0;i<R;i++){
      x[i]=P*(i+1);
      y[i]=i<split?1:4;
    }
    x[split-1]=W;
    for(int i=0;i<split-1;i++)x[split-1]-=x[i];
    x[R-1]=W;
    for(int i=split;i<R-1;i++)x[R-1]-=x[i];
    std::array<int,R> ids{};
    for(int i=0;i<R;i++)ids[i]=i;
    for(int mode=0;mode<3;mode++){
      if(mode==1)for(int i=R;i<P+R;i++)y[i]=P*(1+rng()%q);
      if(mode==2)for(int i=0;i<R;i++)y[i]+=P*(rng()%q);
      std::shuffle(ids.begin(),ids.end(),rng);
      FanProjection<P,R> projection(x,y,W,H);
      for(int i=0;i<P+R;i++)projection.add(i);
      bool got=projection.check(ids);
      if(got!=direct<P,R>(x,y,W,H)||(!mode&&!got))
        throw std::runtime_error("projection mismatch");
      if(q<=65535){
        std::set<Dim> achievable{0};
        for(int i=R;i<R+P;i++){
          auto old=achievable;
          for(Dim z:old)if(z+y[i]/P<=q)achievable.insert(z+y[i]/P);
        }
        for(Dim v:achievable)if(!projection.hit(v))
          throw std::runtime_error("lost reachable sum");
        for(int k=0;k<20;k++){
          int z=rng()%(q+1);
          if(bool(achievable.count(z))!=projection.hit(z))
            throw std::runtime_error("subset mismatch");
        }
      }
      total++;passed+=got;
    }
  }
  std::cout<<"p="<<P<<" r="<<R<<" cases="<<total<<" accepted="<<passed<<"\n";
}

int main(){
  test<11,5>();
  test<11,6>();
  test<13,5>();
  test<11,7>();
}
