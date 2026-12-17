#pragma once
// Exact finite-domain separation for marked Mondrian seam graphs.
// Compile with GCC or Clang in C++17 mode. No external libraries are needed.
#ifdef __AVX512BW__
#include <immintrin.h>
#endif
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <cmath>
#include <memory>
#include <stdexcept>
#include <utility>
#include <vector>

namespace modular {
using u32=std::uint32_t;
using u64=std::uint64_t;
using i64=std::int64_t;
using U=__uint128_t;
using Edge=std::pair<int,int>;
enum Status {EXCLUDED=0, OPEN=1};

class Engine {
    static constexpr int N=14, E=26, P=68;
    static constexpr u32 flag=1u<<31;
    static constexpr int primes[]={2,3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67};
    static int first(u32 bits){return __builtin_ctz(bits);}
    static u32 bit(int i){return u32(1)<<i;}
    static int pop(u32 bits){return __builtin_popcount(bits);}
    static int mod(i64 a,int m){int r=a%m;return r<0?r+m:r;}
    static int val(U x,int p){int c=0;while(x%p==0){++c;x/=p;}return c;}

    int k,n=0;
    U F;
    std::vector<U> sizes;
    // Each bucket says zero, one, or more than one possible absolute
    // integer edge lengths. Zero cannot match because p does not divide F.
    struct Table {
        int p, exponent, inv[P]={}, invdiff[2*P]={};
        u32 Q, grid, mask;
        std::vector<u32> keys;
        u32& slot(u32 r){
            u32 i=((r * 0x9e3779b9u) ^ (r>>12)) & mask;
            while(keys[i] && (keys[i]&~flag)!=r) i=(i+1)&mask;
            return keys[i];
        }
        Table(int prime,U F,const std::vector<U>& sizes):p(prime){
            inv[1]=1;
            for(int d=2;d<p;d++)inv[d]=p-(p/d)*inv[p%d]%p;
            for(int i=1;i<2*p;i++)invdiff[i]=inv[i%p];
            exponent=1;Q=p;
            while(Q<std::max<u64>(4096,sizes.size()*24) && u64(Q)*p<flag){
                Q*=p;++exponent;
            }
            grid=F%Q;
            u32 cap=8;
            while(cap<2*sizes.size())cap*=2;
            mask=cap-1;keys.resize(cap);
            for(auto d:sizes){
                u32 r=d%Q;
                r=std::min(r,Q-r);
                u32 &key=slot(r);
                key=key ? (key|flag):r;
            }
        }
    };
    std::unique_ptr<Table> cache[P];
    Table* tab=nullptr;
    int p=0;
    const int* inv=nullptr;
    const int* dinv=nullptr;
    int src[E],dst[E],x[N]={},idx[N][N];
    u32 nb[N],incident[N],all,open;
    struct Step {int v,pivot;u32 earlier,rest,closed;};
    Step steps[N];
    struct Label {double cost;int next;};
    Label opt[1<<N];
    // The choice of order affects only performance, not which residues survive.
    double plan(u32 m){
        if(m==all) return 0;
        if(opt[m].next>=0) return opt[m].cost;
        int closings[N]={};
        int forced=-1;u32 pairs=0;
        for(u32 t=m;t;t&=t-1){
            int a=first(t);
            u32 left=nb[a]&~m;
            if(pop(left)==2)pairs|=left;
            if(left && !(left&(left-1))){
                int v=first(left);
                ++closings[v];
                if(forced<0 || closings[v]>closings[forced]) forced=v;
            }
        }
        double best=1e100;
        int choice=-1;
        for(u32 t=forced>=0 ? bit(forced) : (pairs?pairs:all^m);t;t&=t-1){
            int v=first(t);
            int done=closings[v]+((nb[v]&~m)==0);
            double q=forced>=0?1:std::max(2,k-pop(nb[v]&m));
            double future=q;
            for(int j=0;j<done-(forced>=0);j++)future/=k;
            double cost=q+future*plan(m|bit(v));
            if(cost<best){best=cost;choice=v;}
        }
        opt[m]={best,choice};
        return best;
    }
    void build_order(){
        for(u32 i=0;i<=all;i++)opt[i].next=-1;
        double best=1e100;
        int anchor=-1;
        for(int i=0;i<=k;i++){
            if(pop(nb[src[i]])>3 && pop(nb[dst[i]])>3 && anchor!=-1)continue;
            double c=plan(bit(src[i])|bit(dst[i]));
            if(c<best){best=c;anchor=i;}
        }
        x[src[anchor]]=0;x[dst[anchor]]=1;
        u32 m=bit(src[anchor])|bit(dst[anchor]);
        for(int i=2;i<n;i++){
            int v=opt[m].next;
            u32 older=nb[v]&m;
            m|=bit(v);
            u32 end=0;
            for(u32 t=older;t;t&=t-1)if(!(nb[first(t)]&~m))end|=bit(first(t));
            int pivot=end?first(end):-1;
            if(end)end&=end-1;
            if(!(nb[v]&~m))end|=bit(v);
            steps[i]={v,pivot,older,pivot<0?0u:(nb[pivot]&~bit(v)),end};
        }
    }
    int sum(int a,u32 js) const{
        int s=0;
        const int* r=dinv+x[a];
        for(;js;js&=js-1)s+=r[-x[first(js)]];
        return s;
    }
    // Lift an F_p assignment at one marked edge. False is an exact
    // contradiction. True requests another prime (or an OPEN verdict).
    bool lift(int pole){
        ++roots;
        int a=src[pole], b=dst[pole];
        int pos[N],y[N],r=0;
        int t=dinv[x[b]-x[a]];
        for(int i=0;i<n;i++){
            pos[i]=(i==a||i==b)?n:r++;
            y[i]=mod((x[i]-x[a])*t,p);
        }
        int J[N][2*N]={};
        i64 z[E];
        for(int e=0;e<=k;e++)if(e!=pole){
            int i=src[e],j=dst[e];
            z[e]=dinv[y[i]-y[j]];
            int c=(z[e]*z[e])%p;
            int u=pos[i],v=pos[j];
            if(u<r)J[u][u]+=c;
            if(v<r)J[v][v]+=c;
            if(u<r && v<r)J[u][v]=J[v][u]=-c;
        }
        // J is the negative Jacobian restricted to the interior vertices.
        for(int i=0;i<r;i++)J[i][r+i]=1;
        for(int i=0;i<r;i++){
            int l=i;
            while(l<r && J[l][i]%p==0)++l;
            if(l==r){++singular;return true;}
            if(l!=i)for(int j=i;j<2*r;j++)std::swap(J[l][j],J[i][j]);
            int f=inv[mod(J[i][i],p)];
            for(int j=i;j<2*r;j++)J[i][j]=J[i][j]*f%p;
            for(int h=0;h<r;h++)if(h!=i && J[h][i]){
                int c=J[h][i];
                for(int j=i;j<2*r;j++)J[h][j]=(J[h][j]-c*J[i][j])%p;
            }
        }
        i64 q=p;
        for(int h=1;h<tab->exponent;h++,q*=p){
            i64 R[N+1]={};
            for(int e=0;e<=k;e++)if(e!=pole){
                int i=src[e],j=dst[e];
                i64 d=y[i]-y[j];
                if(h>1){
                    i64 r=q/p;
                    i64 e1=(1-d*z[e])/r;
                    z[e]=z[e]%r+r*mod(e1*(z[e]%p)+z[e]/r,p);
                }
                i64 delta=(1-d*z[e])/q;
                z[e]+=q*mod(delta*(z[e]%p),p);
                R[pos[i]]+=z[e];R[pos[j]]-=z[e];
            }
            for(int i=0;i<r;i++)R[i]=R[i]/q%p;
            for(int i=0;i<n;i++)if(pos[i]<r){
                int s=0;
                for(int j=0;j<r;j++)s+=J[pos[i]][r+j]*int(R[j]);
                y[i]+=q*mod(s,p);
            }
        }
        u32 singleton[E];int count=0;
        for(int e=0;e<=k;e++)if(e!=pole){
            u32 d=mod(i64(y[src[e]]-y[dst[e]])*tab->grid,tab->Q);
            u32 key=tab->slot(std::min(d,tab->Q-d));
            if(key==0)return false;
            if(!(key&flag)){
                for(int i=0;i<count;i++)if(singleton[i]==key)return false;
                singleton[count++]=key;
            }
        }
        return true;
    }
    u32 filter(int a,u32 marks)const{
        int s=sum(a,nb[a])%p;
        if((k+1)%p==0)return s?0:marks;
        if(s==0)return marks&~incident[a];
        u32 allowed=0;
        int target=mod(x[a]-(k+1)*inv[s],p);
        for(u32 t=marks&incident[a];t;t&=t-1){
            int e=first(t);
            if(x[src[e]^dst[e]^a]==target)allowed|=bit(e);
        }
        return allowed;
    }
    void extend(int depth,int value,u32 marks){
        const Step &s=steps[depth];
        for(u32 m=s.earlier;m;m&=m-1)if(x[first(m)]==value)return;
        x[s.v]=value;
        for(u32 m=s.closed;m;m&=m-1){
            marks=filter(first(m),marks);
            if(!marks)return;
        }
        if(depth+1<n)dfs(depth+1,marks);
        else for(u32 m=marks;m;m&=m-1)if(lift(first(m)))open|=bit(first(m));
    }
#ifdef __AVX512BW__
    // At the last free label, explore all residues in parallel. Each lane
    // carries one scalar DFS branch modulo p<=31. All vector additions and
    // subtractions are normalized immediately to the range 0..p-1.
    using V=__m512i;
    V X[N],vals,prime,vi,weighted,coef;
    int lastfree;
    static V splat(int s){return _mm512_set1_epi16((short)s);}
    V plus(V a,V b)const{
        V z=_mm512_add_epi16(a,b);
        return _mm512_min_epu16(z,_mm512_sub_epi16(z,prime));
    }
    V minus(V a,V b)const{
        V z=_mm512_sub_epi16(a,b);
        return _mm512_min_epu16(z,_mm512_add_epi16(z,prime));
    }
    static V look(V a,V table){return _mm512_permutexvar_epi16(a,table);}
    static u32 zero(V a){return _mm512_cmpeq_epi16_mask(a,_mm512_setzero_si512());}
    V v_sum(int a,u32 js,u32 special) const{
        V r=_mm512_setzero_si512();
        for(;js;js&=js-1){
            int b=first(js);
            V table=(special&incident[b])?weighted:vi;
            r=plus(r,look(minus(X[a],X[b]),table));
        }
        return r;
    }
    void lanes_end(int depth,u32 marks,u32 live){
        alignas(64) unsigned short buf[N][32];
        for(int d=lastfree;d<depth;d++){
            int j=steps[d].v;
            _mm512_store_si512(buf[j],X[j]);
        }
        for(;live;live&=live-1){
            int lane=first(live);
            for(int d=lastfree;d<depth;d++){
                int j=steps[d].v;
                x[j]=buf[j][lane];
            }
            marks&=~open;
            if(!marks)return;
            if(depth==n){
                for(u32 m=marks;m;m&=m-1)if(lift(first(m)))open|=bit(first(m));
            }else dfs(depth,marks);
        }
    }
    void lanes(int depth,u32 marks,u32 live){
        for(;depth<n;depth++){
            const Step &s=steps[depth];
            int a=s.pivot;
            if(a>=0){
                u32 changed=incident[a]&marks;
                if(changed && (marks&(marks-1))){
                    for(u32 t=changed;t;t&=t-1)lanes(depth,t&-t,live);
                    marks^=changed;
                    if(!marks)return;
                    changed=0;
                }
                V sumv=v_sum(a,s.rest,changed);
                live&=~zero(sumv);
                if(!live)return;
                X[s.v]=plus(X[a],look(sumv,(changed&incident[s.v])?weighted:vi));
            }else X[s.v]=vals;
            for(u32 m=s.earlier;m;m&=m-1)
                live&=_mm512_cmpneq_epi16_mask(X[first(m)],X[s.v]);
            if(!live)return;
            for(u32 t=s.closed;t;t&=t-1){
                int j=first(t);
                u32 changed=marks&incident[j];
                V total=v_sum(j,nb[j],0);
                for(u32 tmp=changed;tmp;tmp&=tmp-1){
                    int e=first(tmp);
                    V diff=minus(X[j],X[src[e]^dst[e]^j]);
                    u32 surviving=live&_mm512_cmpeq_epi16_mask(total,look(diff,coef));
                    if(surviving){
                        for(u32 rest=t&(t-1);rest;rest&=rest-1){
                            int b=first(rest);
                            surviving&=zero(v_sum(b,nb[b],bit(e)&incident[b]));
                        }
                        if(surviving)lanes_end(depth+1,bit(e),surviving);
                    }
                }
                marks^=changed;
                if(!marks)return;
                live&=zero(total);
                if(!live)return;
            }
            if(s.closed && pop(live)<=2){
                lanes_end(depth+1,marks,live);return;
            }
        }
        lanes_end(depth,marks,live);
    }
    void init_lanes(){
        lastfree=-1;
        if(p>31)return;
        for(int i=2;i<n;i++)if(steps[i].pivot<0)lastfree=i;
        alignas(64) short a[32],b[32],c[32],d[32];
        for(int i=0;i<32;i++){
            a[i]=i;b[i]=inv[i%p];
            c[i]=mod(-k*b[i],p);
            d[i]=mod((k+1)*b[i],p);
        }
        vals=_mm512_load_si512(a);vi=_mm512_load_si512(b);
        weighted=_mm512_load_si512(c);coef=_mm512_load_si512(d);
        prime=splat(p);
    }
#endif
    void dfs(int depth,u32 marks){
#ifdef __AVX512BW__
        if(depth==lastfree){
            for(int i=0;i<n;i++)X[i]=splat(x[i]);
            lanes(depth,marks,bit(p)-1);
            return;
        }
#endif
        ++visits;
        const Step &s=steps[depth];
        int a=s.pivot;
        if(a<0){
            for(int value=0;value<p;value++){
                marks&=~open;
                if(!marks)break;
                extend(depth,value,marks);
            }
            return;
        }
        int partial=sum(a,s.rest);
        u32 changed=(k+1)%p==0 ? 0u : marks&incident[a];
        if((marks^changed) && partial%p)
            extend(depth,(x[a]+inv[partial%p])%p,marks^changed);
        for(u32 m=changed;m;m&=m-1){
            int e=first(m),j=src[e]^dst[e]^a;
            int w=j==s.v ? -k:1;
            int rest=j==s.v ? partial%p:mod(partial-(k+1)*dinv[x[a]-x[j]],p);
            if(rest)extend(depth,mod(x[a]+w*inv[rest],p),bit(e));
        }
    }
public:
    u64 visits=0,roots=0,singular=0;
    explicit Engine(int count):k(count){
        if(k<4||k>24)throw std::invalid_argument("4 <= k <= 24 required");
        F=k;
        for(int j=2;j<=k-2;j++)F*=j;
        sizes.push_back(1);
        for(int p:primes)if(p<=k){
            int maxpower=2*val(F,p)-val(k,p);
            auto count=sizes.size();
            for(size_t i=0;i<count;i++){
                U d=sizes[i];
                for(int j=0;j<maxpower;j++){
                    d*=p;
                    if(d>=F)break;
                    sizes.push_back(d);
                }
            }
        }
        sizes.erase(std::remove_if(sizes.begin(),sizes.end(),
                    [this](U d){return d*k<=F;}),sizes.end());
    }
    size_t lengths()const{return sizes.size();}
    void prepare(int vertices,const std::vector<Edge>& edges){
        if(vertices<4||vertices>N||edges.size()!=size_t(k+1))
            throw std::invalid_argument("bad graph dimensions");
        n=vertices;all=bit(n)-1;
        std::fill(nb,nb+n,0);
        std::fill(incident,incident+n,0);
        for(int e=0;e<=k;e++){
            auto [a,b]=edges[e];
            if(a<0||b<0||a>=n||b>=n||a==b||(nb[a]&bit(b)))
                throw std::invalid_argument("expected a simple graph");
            src[e]=a;dst[e]=b;idx[a][b]=idx[b][a]=e;
            nb[a]|=bit(b);nb[b]|=bit(a);
            incident[a]|=bit(e);incident[b]|=bit(e);
        }
        for(int i=0;i<n;i++)if(pop(nb[i])<3)
            throw std::invalid_argument("minimum degree three required");
        build_order();
    }
    u32 test_all(u32 marked=~u32(0),int prime_limit=67){
        if(!n)throw std::logic_error("call prepare first");
        marked&=bit(k+1)-1;
        if(sizes.size()<size_t(k))return 0;
        for(int pp:primes)if(pp<=prime_limit && F%pp){
            if(!cache[pp])cache[pp]=std::make_unique<Table>(pp,F,sizes);
            tab=cache[pp].get();p=pp;inv=tab->inv;dinv=tab->invdiff+p;
            open=0;
#ifdef __AVX512BW__
            init_lanes();
#endif
            dfs(2,marked);
            marked=open;
            if(!marked)break;
        }
        return marked;
    }
    Status test(int a,int b){
        if(a<0||b<0||a>=n||b>=n||!(nb[a]&bit(b)))
            throw std::invalid_argument("missing poles");
        return test_all(bit(idx[a][b]))?OPEN:EXCLUDED;
    }
    Status test(int vertices,int a,int b,std::vector<Edge> edges){
        edges.push_back({a,b});prepare(vertices,edges);
        return test(a,b);
    }
};
} // namespace modular
