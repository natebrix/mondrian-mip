#pragma once
#include "exceptional.hpp"
#include <climits>
#include <cstdint>
#include <limits>

namespace exceptional_detail {
using Width = long long;
using Dimensions = std::vector<Width>;

template<int P,int R>
struct Fast {
  using Rule = typename Table<P,R>::System;
  using Choice = std::array<int,R>;
  using Row = std::array<int,R+1>;
  struct Step {
    int var, left, right, lo, hi;
    Row force{};
  };
  struct Plan {
    const Rule *rule;
    bool single;
    std::array<Step,R> steps;
  };

  // Find short linear combinations of the original equations once. Every
  // derived row is a signed sum of given equalities. The original equations
  // are checked again before any solution from the recursive search is used.
  static Plan plan(const Rule &rule) {
    std::vector<Row> equations;
    auto combine = [&](auto &&self,int i,Row row) -> void {
      if (i == R) {
        bool has = false;
        for (int j=0; j<=R; ++j) {
          if (row[j] < -1 || row[j] > 1) return;
          if (j && row[j]) has=true;
        }
        if (has) equations.push_back(row);
        return;
      }
      self(self,i+1,row);
      if (rule.coeff[i][i+1]) {
        for (int sign : {-1,1}) {
          Row t = row;
          for (int j=0; j<=R; ++j) t[j] += sign*rule.coeff[i][j];
          self(self,i+1,t);
        }
      }
    };
    combine(combine,0,{});
    int rank = 0;
    for (int j=0; j<R; ++j) rank += bool(rule.coeff[j][j+1]);
    Plan out{&rule,rank==1,{}};
    std::array<bool,R> known{};
    for (int t=0; t<R;) {
      int score = INT_MAX;
      const Row *best = nullptr;
      for (const auto &eq : equations) {
        int cost = 0;
        for (int j=0; j<R; ++j) if (!known[j] && eq[j+1]) {
          cost += R+1;
          if (j && !known[j-1] && eq[j] && rule.a[j]==rule.a[j-1]) --cost;
        }
        if (cost && cost<score) { score=cost; best=&eq; }
      }
      int last=-1;
      for (int j=0; j<R; ++j) if (!known[j] && (!best || (*best)[j+1])) last=j;
      if (last<0) throw std::logic_error("invalid exceptional variable order");
      for (int j=0; j<R; ++j) if (!known[j] && (!best || (*best)[j+1])) {
        int lo=j, hi=j;
        while (lo>0 && rule.a[lo-1]==rule.a[j] && !known[lo-1]) --lo;
        while (hi+1<R && rule.a[hi+1]==rule.a[j] && !known[hi+1]) ++hi;
        int left=lo && rule.a[lo-1]==rule.a[j] ? lo-1 : -1;
        int right=hi+1<R && rule.a[hi+1]==rule.a[j] ? hi+1 : -1;
        Step &step = out.steps[t++];
        step={j,left,right,j-lo,hi-j,{}};
        if (j==last && best) {
          for(int k=0; k<=R; ++k) step.force[k]=-(*best)[j+1]*(*best)[k];
        }
        known[j]=true;
      }
    }
    return out;
  }
  static const std::vector<Plan> &plans() {
    static const auto result = [] {
      std::vector<Plan> records;
      for (const auto &rule : Table<P,R>::rules) records.push_back(plan(rule));
      return records;
    }();
    return result;
  }

  // A flat hash table avoids integer division during lookup. All hits
  // are checked for exact key equality.
  static std::uint64_t hash(Width v) {
    return (std::uint64_t(v)*11400714819323198485ULL)>>24;
  }
  const Dimensions &x;
  Width w;
  std::vector<int> bucket[P], position, residue, table;
  std::size_t mask;
  std::vector<Choice> solutions;

  Fast(const Dimensions &X,const Dimensions &y,Width W,Width h)
    : x(X), w(W), position(x.size()), residue(x.size()) {
    int inv=1;
    while ((h%P)*inv%P!=1) ++inv;
    std::size_t n=1;
    while (n<x.size()*2) n*=2;
    table.assign(n,-1);
    mask=n-1;
    for (int i=0; i<int(x.size()); ++i) if (x[i]%P==0) {
      int r=y[i]%P*inv%P;
      position[i]=int(bucket[r].size());
      residue[i]=r;
      bucket[r].push_back(i);
      auto j=hash(x[i])&mask;
      while (table[j]>=0) j=(j+1)&mask;
      table[j]=i;
    }
  }
  int lookup(Width target) const {
    auto i=hash(target)&mask;
    while (table[i]>=0 && x[table[i]]!=target) i=(i+1)&mask;
    return table[i];
  }

  // For a single equation, join half-tuples on their exact partial sum.
  struct Half { Width key; Choice ids; int next; };
  std::vector<Half> items;
  std::vector<int> heads;
  void split(const Rule &rule) {
    constexpr int cut=R/2;
    const int *eq=nullptr;
    for (int i=0;i<R;i++) if (rule.coeff[i][i+1]) eq=rule.coeff[i];
    if (!eq) throw std::logic_error("missing exceptional equation");
    items.clear();
    Choice ids{};
    auto first=[&](auto&& self,int i,int from,Width value)->void{
      if (i==cut) { items.push_back({value,ids,-1}); return; }
      auto &v=bucket[rule.a[i]];
      for (int j=from; j<int(v.size()); ++j) {
        ids[i]=v[j];
        self(self,i+1,rule.a[i+1]==rule.a[i]?j+1:0,value+eq[i+1]*x[v[j]]);
      }
    };
    first(first,0,0,w*eq[0]);
    std::size_t n=1;
    while (n<items.size()*2) n*=2;
    heads.assign(n,-1);
    for (int i=0; i<int(items.size()); ++i) {
      auto j=hash(items[i].key)&(n-1);
      items[i].next=heads[j];
      heads[j]=i;
    }
    auto second=[&](auto&&self,int i,int from,Width target)->void{
      if (i==R) {
        for (int h=heads[hash(target)&(n-1)]; h>=0; h=items[h].next) {
          const auto &half=items[h];
          if (half.key!=target) continue;
          if (rule.a[cut-1]==rule.a[cut] && half.ids[cut-1]>=ids[cut]) continue;
          for (int j=0; j<cut; ++j) ids[j]=half.ids[j];
          solutions.push_back(ids);
        }
        return;
      }
      auto &v=bucket[rule.a[i]];
      for (int j=from; j<int(v.size()); ++j) {
        ids[i]=v[j];
        self(self,i+1,i+1<R && rule.a[i+1]==rule.a[i]?j+1:0,target-eq[i+1]*x[v[j]]);
      }
    };
    second(second,cut,0,0);
  }
  void sparse(const Plan &p) {
    const auto &rule=*p.rule;
    Choice ids{};
    auto solve=[&](auto&&self,int t)->void{
      if (t==R) {
        for (const auto &eq:rule.coeff) {
          Width sum=eq[0]*w;
          for (int j=0; j<R; ++j) sum+=eq[j+1]*x[ids[j]];
          if (sum) return;
        }
        solutions.push_back(ids);
        return;
      }
      const auto &s=p.steps[t];
      int i=s.var;
      const auto &v=bucket[rule.a[i]];
      int lo=(s.left>=0?position[ids[s.left]]+1:0)+s.lo;
      int hi=(s.right>=0?position[ids[s.right]]:int(v.size()))-s.hi;
      if (lo>=hi) return;
      if (s.force[i+1]) {
        Width target=s.force[0]*w;
        for (int j=0;j<R;++j)
          if (j!=i && s.force[j+1]) target+=s.force[j+1]*x[ids[j]];
        if (target<=0 || target>=w) return;
        int k=lookup(target);
        if (k<0 || residue[k]!=rule.a[i] || position[k]<lo || position[k]>=hi) return;
        ids[i]=k;
        self(self,t+1);
      } else {
        for (int k=lo; k<hi; ++k) {
          ids[i]=v[k];
          self(self,t+1);
        }
      }
    };
    solve(solve,0);
  }
  template<class F>
  void run(F emit) {
    for (const auto &p:plans()) {
      const auto &rule=*p.rule;
      bool enough=true;
      for (int i=0,start=0;i<R;i++) {
        if (!i || rule.a[i]!=rule.a[i-1]) start=i;
        if (int(bucket[rule.a[i]].size())<=i-start) { enough=false; break; }
      }
      if (!enough) continue;
      solutions.clear();
      if (p.single) split(rule); else sparse(p);
      std::sort(solutions.begin(),solutions.end());
      for (const auto &ids:solutions) emit(ids);
    }
  }
};
}

template<int P,int R,class F>
void fast_exceptional(const std::vector<long long>&x,const std::vector<long long>&y,
                      long long w,long long h,F emit) {
  if (w<=0 || h<=0 || w%P || h%P==0 || x.size()!=y.size() ||
      w>LLONG_MAX/(R+1) || x.size()>4096) {
    exceptional<P,R>(x,y,w,h,emit);
    return;
  }
  exceptional_detail::Fast<P,R>(x,y,w,h).run(emit);
}
