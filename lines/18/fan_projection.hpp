#pragma once
#include <array>
#include <cstdint>
#include <vector>
#include <algorithm>
#include <stdexcept>
template<int P,int R>
struct FanProjection {
 static_assert(R>=2 && R<=8);
 static constexpr int N=1<<R;
 using Width=long long;
 const std::vector<Width>& x;
 const std::vector<Width>& y;
 const Width W,H;
 Width smallh;
 std::vector<uint64_t> dp;
 std::vector<int> unit;
 FanProjection(const std::vector<Width>& X,const std::vector<Width>& Y,Width w,Width h):
 x(X),y(Y),W(w),H(h),smallh(h/P) {
   if(w%P||!(h%P))throw std::logic_error("invalid fan projection");
 }
 void add(int i){if(x[i]%P)unit.push_back(i);}
 void init(){
   if(!dp.empty()||smallh>65535)return;
   int words=int(smallh)/64+1;
   dp.resize(words);dp[0]=1;
   for(int i:unit){
      int a=y[i]/P/64,b=y[i]/P%64;
      for(int j=words-1;j>=a;j--){
        uint64_t old=dp[j-a]<<b;
        if(b&&j>a)old|=dp[j-a-1]>>(64-b);
        dp[j]|=old;
      }
   }
 }
 bool hit(Width z)const{
   return z>=0 && (dp.empty()||((dp[z/64]>>(z%64))&1));
 }
 bool check(std::array<int,R> I){
   if(unit.size()<P)return false;
   init();
   Width sum[N]={},gap[N]={H};
   int fan[N],nf=0;
   int masks[N],nm=0;
   int support=0;
   for(int m=1;m<N;m++){
     int i=I[__builtin_ctz(m)],b=m&(m-1);
     sum[m]=sum[b]+x[i];gap[m]=gap[b]-y[i];
     if(sum[m]==W)fan[nf++]=m;
     if(gap[m]>=0&&gap[m]%P==0&&hit(gap[m]/P)){masks[nm++]=m;support|=m;}
   }
   if(support!=N-1)return false;
   for(int q=0;q<nf;q++){
     int f=fan[q],possible[R]={},required[R],accepted[N],na=0;
     std::fill(required,required+R,N-1);
     for(int t=0;t<nm;t++){
       int m=masks[t];
       if(__builtin_popcount(m&f)!=1)continue;
       accepted[na++]=m;
       for(int z=m;z;z&=z-1){
         int i=__builtin_ctz(z);
         possible[i]|=m;
         required[i]&=m;
       }
     }
     bool valid=true;
     for(int i=0;i<R&&valid;++i){
       if(sum[possible[i]&f]<x[I[i]])valid=false;
       int always=0;
       for(int j=0;j<R;++j){
          if((f>>j&1)&&(required[j]>>i&1))always|=1<<j;
          if((required[i]>>j&1)&&x[I[j]]<x[I[i]])valid=false;
          if(!(possible[i]>>j&1)&&x[I[i]]+x[I[j]]>W)valid=false;
       }
       if(sum[always]>x[I[i]])valid=false;
     }
     if(!valid)continue;
     int count=0;
     for(int e:unit){
       int through=0;
       for(int r=0;r<na;r++){
         int m=accepted[r];
         if(gap[m]>=y[e]&&hit((gap[m]-y[e])/P))through|=f&m;
       }
       if(sum[through]>=x[e]&&++count==P)return true;
     }
   }
   return false;
 }
};
