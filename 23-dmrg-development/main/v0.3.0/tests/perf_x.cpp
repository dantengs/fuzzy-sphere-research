// Open block2 0.5.4 LP64 doublet controls only. Compile against its actual headers.
// The Python sweep callback precedes precompute. The first Tasked parallel region
// sees the completed queue. Its body, DGEMM, thread-private W and reduction stay native.
#include "batch_gemm.hpp"
#include <array>
#include <chrono>
#include <numeric>
#include <typeinfo>

using Seq = block2::BatchGEMMSeq<double>;
using Batch = block2::BatchGEMM<double>;
using Body = void(*)(void *);
using Launch = void(*)(Body, void *, unsigned, unsigned);
using U = uint64_t;
constexpr int T = 32;
static_assert(sizeof(MKL_INT)==4 && sizeof(void*)==8);
static Launch original_launch;
static Body tasked;
static thread_local Seq *seq;
static thread_local int mode;
static thread_local struct Record {
    U calls, pairs, swaps, before, after, runs_before, runs_after, plan_bytes;
    U old_work, new_work, max_before, max_after, setup_ns;
} stats;
static_assert(sizeof(Record)==13*sizeof(U));

#define API extern "C" __attribute__((visibility("default")))
API const type_info *queue_type() { return &typeid(Seq); }
API const char *queue_name() { return typeid(Seq).name(); }
API const char *info_name() { return typeid(type_info).name(); }
API void set_launch(Launch f) { original_launch=f; }

static void require(bool x, int line) {
    if (!x) {
        fprintf(stderr, "unsupported open Tasked queue at line %d\n", line);
        abort();
    }
}
#define CHECK(x) require((x),__LINE__)
API void arm(Seq *s, int flags) {
    CHECK(!seq && s && s->mode==block2::SeqTypes::Tasked && s->batch.size()==2);
    CHECK(flags>=0 && flags<=3 && (!flags || tasked));
    seq=s; mode=flags; stats={};
}
API void finish(Record *out) {
    *out=stats;
    seq=nullptr;
}

static void arrange(Seq &s) {
    auto start=chrono::steady_clock::now();
    auto &a=*s.batch[0], &b=*s.batch[1];
    int n=a.gp.size();
    CHECK(n>0 && n<=150000 && !s.max_rwork && s.max_work);
    for (auto *d:{&a,&b}) {
        auto z=size_t(n);
        CHECK(d->acidxs.empty() && d->acc_gp.empty() && d->a.size()==z &&
              d->b.size()==z && d->c.size()==z && d->gp.size()==z &&
              d->ta.size()==z && d->tb.size()==z && d->alpha.size()==z &&
              d->beta.size()==z && d->m.size()==z && d->n.size()==z &&
              d->k.size()==z && d->lda.size()==z && d->ldb.size()==z && d->ldc.size()==z);
    }
    stats.pairs=n;
    // A view comprises offset, shape and row stride. Densely number the views.
    auto key=[&](int i){return make_tuple(uintptr_t(a.a[i]),a.m[i],a.k[i],a.lda[i]);};
    vector<int> ix(n), x(n), dst(n), seen(n,-1);
    vector<U> cost(n);
    iota(ix.begin(),ix.end(),0);
    iota(dst.begin(),dst.end(),0);
    sort(ix.begin(),ix.end(),[&](int i,int j){
        return key(i)==key(j) ? i<j : key(i)<key(j);
    });
    auto band=[](int m,int k,int p){int l=min({m,k,p});return l>=17 && l<=64;};
    int group=0;
    for(int j=0;j<n;j++){
        int i=ix[j];
        if(j && key(i)!=key(ix[j-1])) group++;
        x[i]=group;
        CHECK(a.gp[i]==1 && b.gp[i]==1 && a.ta[i]==block2::CblasNoTrans &&
              b.tb[i]==block2::CblasNoTrans && a.alpha[i]==1 && a.beta[i]==0 && b.beta[i]==1 &&
              a.m[i]==b.k[i] && a.n[i]==b.n[i] && a.ldc[i]==b.ldb[i]);
        U m=a.m[i], k=a.k[i], p=a.n[i], l=b.m[i];
        CHECK(m && k && p && l && m*p<=s.max_work);
        cost[i]=m*p*(k+l);
        stats.old_work+=cost[i];
    }
    auto bound=[&](int t){return (n/T)*t+min(n%T,t);};
    auto count=[&](U &distinct,U &runs,U &peak) {
        fill(seen.begin(),seen.end(),-1);
        for(int t=0;t<T;t++){
            U work=0;
            int prev=-1;
            for(int j=bound(t);j<bound(t+1);j++){
                int i=dst[j],z=x[i];
                if(seen[z]!=t){distinct++;seen[z]=t;}
                if(prev!=z) runs++;
                prev=z;work+=cost[i];
            }
            peak=max(peak,work);
        }
    };
    count(stats.before,stats.runs_before,stats.max_before);
    // Reuse the existing 17..64 rule. acidxs=3 selects X as first B, W as second A.
    // In Tasked, both references to W are offsets from the same private work buffer.
    if(mode&2){
        a.acidxs.assign(n,0);
        a.nflop=b.nflop=0;
        for(int i=0;i<n;i++){
            int m=a.m[i],k=a.k[i],p=a.n[i],l=b.m[i];
            U alt=U(l)*k*(m+p);
            a.c[i]=nullptr;
            b.b[i]=nullptr;
            if((band(m,k,p)||band(l,m,p)) && U(l)*k<=U(m)*p && alt<cost[i]){
                a.acidxs[i]=3;
                // A=L, B=X; second A=W, B=R.
                auto X=a.a[i], R=a.b[i];
                a.a[i]=b.a[i]; a.b[i]=X; b.a[i]=nullptr; b.b[i]=R;
                swap(a.ta[i],b.ta[i]); swap(a.tb[i],b.tb[i]);
                int ldX=a.lda[i], ldR=a.ldb[i];
                a.lda[i]=b.lda[i]; a.ldb[i]=ldX; a.ldc[i]=k;
                b.lda[i]=k; b.ldb[i]=ldR;
                a.m[i]=l; a.k[i]=m; a.n[i]=k; b.k[i]=k;
                stats.swaps++; cost[i]=alt;
            }
            a.nflop+=U(a.m[i])*a.k[i]*a.n[i];
            b.nflop+=U(b.m[i])*b.k[i]*b.n[i];
        }
    }
    stats.new_work=accumulate(cost.begin(),cost.end(),U(0));
    stats.plan_bytes=U(n)*(4*sizeof(int)+sizeof(U));
    if(mode&1){
        // Break up expensive views, then distribute heavy chunks first. Respect
        // libgomp's exact static slice lengths including the n%32 extra entries.
        struct Chunk { U w; int lo,hi; };
        vector<Chunk> chunks;
        chunks.reserve(n);
        U cap=max<U>(1,stats.new_work/(T*12));
        for(int lo=0;lo<n;){
            int hi=lo+1;
            U w=cost[ix[lo]];
            while(hi<n && x[ix[hi]]==x[ix[lo]] && w+cost[ix[hi]]<=cap)
                w+=cost[ix[hi++]];
            chunks.push_back({w,lo,hi});lo=hi;
        }
        sort(chunks.begin(),chunks.end(),[](Chunk i,Chunk j){
            return i.w==j.w ? i.lo<j.lo : i.w>j.w;
        });
        array<int,T> pos{};
        array<U,T> load{};
        for(int t=0;t<T;t++) pos[t]=bound(t);
        for(auto chunk:chunks){
            for(int j=chunk.lo;j<chunk.hi;){
                int t=-1;
                for(int u=0;u<T;u++) if(pos[u]<bound(u+1) && (t<0 || load[u]<load[t])) t=u;
                CHECK(t>=0);
                while(j<chunk.hi && pos[t]<bound(t+1)){
                    int i=ix[j++];
                    dst[pos[t]++]=i;load[t]+=cost[i];
                }
            }
        }
        for(int t=0;t<T;t++){
            CHECK(pos[t]==bound(t+1));
            sort(dst.begin()+bound(t),dst.begin()+pos[t],[&](int i,int j){
                return x[i]==x[j]?i<j:x[i]<x[j];
            });
        }
        stats.plan_bytes+=chunks.capacity()*sizeof(Chunk);
    }
    count(stats.after,stats.runs_after,stats.max_after);
    if(mode&1){
        // Permute the two descriptors together, in place, never matrix payloads.
        for(int j=0;j<n;j++) ix[dst[j]]=j;
        for(int i=0;i<n;i++) while(ix[i]!=i){
            int j=ix[i];
            for(auto *d:{&a,&b}){
                auto flip=[&](auto &v){swap(v[i],v[j]);};
                flip(d->ta);flip(d->tb);flip(d->m);flip(d->k);flip(d->n);
                flip(d->lda);flip(d->ldb);flip(d->ldc);flip(d->gp);
                flip(d->alpha);flip(d->beta);flip(d->a);flip(d->b);flip(d->c);
                if(!d->acidxs.empty()) flip(d->acidxs);
            }
            swap(ix[i],ix[j]);
        }
    }
    if(mode&2){
        a.build_acc_gp(); b.build_acc_gp();
        stats.plan_bytes+=a.acidxs.capacity()+sizeof(int)*(a.acc_gp.capacity()+b.acc_gp.capacity());
    }
    stats.setup_ns=chrono::duration_cast<chrono::nanoseconds>(chrono::steady_clock::now()-start).count();
}

// The private test process learns the Tasked region from one isolated seq(x,y).
// All other parallel work goes to the wheel's own libgomp unchanged.
API void GOMP_parallel(Body f,void *data,unsigned nt,unsigned flags) {
    if(seq && !mode && nt==T) {
        CHECK(!tasked || f==tasked);
        tasked=f; stats.calls++;
    } else if(seq && mode && f==tasked) {
        CHECK(nt==T);
        if(!stats.calls) arrange(*seq);
        CHECK(seq->batch[0]->gp.size()==stats.pairs);
        stats.calls++;
    }
    original_launch(f,data,nt,flags);
}
