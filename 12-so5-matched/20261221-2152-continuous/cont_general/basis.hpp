// Real M=0 determinants in the bit convention of exact/basis.py.
#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>
#include <omp.h>
using namespace std;
using Bits = uint64_t;
using Vec = vector<double>;
inline void insist(bool ok, const char *msg) { if (!ok) throw runtime_error(msg); }
inline int pop(Bits x) { return __builtin_popcountll(x); }
inline Bits orb(int n,int j,int f) { return 1ULL << ((f/2)*2*n+2*j+(f%2)); }
inline int parity(Bits x) { return pop(x)%2 ? -1 : 1; }

// Representative amplitudes are orthonormal orbit sums. R reverses orbitals;
// A,B rotate (0,3),(1,2) by pi with one minus sign per doublet.
// A,B are used only for N0=N3, N1=N2. No PH projection is made.
struct Sector {
    int n,spin;
    Bits mask;
    vector<int> offset, local, signed_id;
    vector<Bits> configs, reps;
    Vec sizes;
    int index(Bits z) const { return offset[z & mask]+local[z>>(2*n)]; }
    int label(Bits z) const {
        int i=index(z);
        insist(i>=0 && size_t(i)<configs.size() && configs[i]==z,"sector closure");
        return signed_id[i];
    }
    pair<Bits,int> transform(Bits z,int g) const {
        Bits out=0;
        int s=((g&1) && spin) ? -1 : 1; // Current is R odd.
        while (z) {
            int i=__builtin_ctzll(z);
            z&=z-1;
            int j=(i%(2*n))/2, f=2*(i/(2*n))+i%2;
            if (g&1) j=n-1-j;
            if ((f==0||f==3) ? (g&2) : (g&4)) {
                if (f>=2) s=-s;
                f=3-f;
            }
            Bits bit=orb(n,j,f);
            s*=parity(out & ~(bit-1)); // inversions of occupied modes
            out|=bit;
        }
        return {out,s};
    }
    Sector(int n_,int spin_):n(n_),spin(spin_),mask((1ULL<<(2*n))-1) {
        // The suffix dictionary factors by valley occupation and orbital M.
        const int B=2*n*n;
        vector<vector<Bits>> by_charge((n+1)*(2*B+1));
        auto key=[&](Bits a,bool complement){
            int v=pop(a&0x55555555ULL),m=0;
            for (int j=0;j<n;j++) m+=(2*j+1-n)*pop((a>>(2*j))&3);
            return (complement?n-v:v)*(2*B+1)+B+(complement?-m:m);
        };
        offset.assign(mask+1,-1); local.assign(mask+1,-1);
        for (Bits d=0;d<=mask;d++) if (pop(d)==n-spin) {
            auto &bucket=by_charge[key(d,false)];
            local[d]=int(bucket.size());
            bucket.push_back(d<<(2*n));
        }
        for (Bits u=0;u<=mask;u++) if (pop(u)==n+spin) {
            offset[u]=int(configs.size());
            for (Bits d:by_charge[key(u,true)]) configs.push_back(u|d);
        }
        constexpr int unseen=numeric_limits<int>::min();
        signed_id.assign(configs.size(),unseen);
        for (size_t i=0;i<configs.size();i++) if (signed_id[i]==unseen) {
            array<pair<int,int>,8> images;
            int num=0;
            bool removed=false;
            for (int g=0;g<(spin?2:8);g++) {
                auto [v,s]=transform(configs[i],g);
                int k=index(v);
                insist(configs.at(k)==v && signed_id[k]==unseen,"orbit closure");
                int a=0;
                while (a<num && images[a].first!=k) ++a;
                if (a<num) removed|=images[a].second!=s;
                else images[num++]={k,s};
            }
            if (!removed) {
                reps.push_back(configs[i]); sizes.push_back(sqrt(double(num)));
            }
            for (int a=0;a<num;a++)
                signed_id[images[a].first]=removed ? 0 : int(reps.size())*images[a].second;
        }
        cerr<<"sector "<<spin<<" full "<<configs.size()<<" projected "<<reps.size()<<endl;
    }
    Vec trial() const {
        Bits z=0;
        for (int j=0;j<n;j++) z|=orb(n,j,0)|orb(n,j,3);
        int k=label(z)-1;
        insist(k>=0 && sizes[k]==1.,"trial lost");
        Vec v(reps.size()); v[k]=1;
        return v;
    }
};

// Lower the exact highest weight in long double, then enforce exchange
// symmetry within roundoff before forming the real pair operators.
struct Pair { Bits i,j; double w; };
using Channel=vector<Pair>;
using Channels=vector<Channel>;
inline Channels interactions(int n,int k,bool h) {
    int ell=n-1-k;
    insist(ell>=0 && k%2==0 && (!h || !k),"invalid pair rank");
    int t=n-1+ell;
    using Table=array<array<long double,8>,8>;
    Table v{};
    auto rp=[&](int j){ return sqrtl((j+1)*(n-1-j)); };
    v[ell][n-1]=1;
    for (int j=ell+1;j<n;j++) v[j][t-j]=-v[j-1][t-j+1]*rp(j-1)/rp(t-j);
    long double norm=0;
    for (int j=ell;j<n;j++) norm+=v[j][t-j]*v[j][t-j];
    for (auto &r:v) for (auto &w:r) w/=sqrtl(norm);
    Channels out;
    for (int m=ell;m>=-ell;m--) {
        int x=m+n-1;
        norm=0;
        for (int a=max(0,x+1-n);a<=min(x,n-1);a++) {
            int b=x-a;
            insist(fabsl(v[a][b]-v[b][a])<1.e-12L,"pair exchange");
            norm+=v[a][b]*v[a][b];
        }
        insist(fabsl(norm-1)<1.e-12L,"pair normalization");
        auto append=[&](int f,int q,double s) {
            for (int a=max(0,x+1-n);a<=min(x,n-1);a++) {
                int b=x-a;
                double w=double((v[a][b]+v[b][a])/2);
                if (w!=0.) out.back().push_back({orb(n,a,f),orb(n,b,q),s*w});
            }
        };
        // H(g=1) = |P03-P12|^2 + 2 sum_{other pairs} |Pfh|^2.
        out.emplace_back(); append(0,3,1); append(1,2,h?-1:1);
        if (h) for (int f=0;f<4;f++) for (int q=f+1;q<4;q++) if (f+q!=3) {
            out.emplace_back(); append(f,q,sqrt(2.));
        }
        if (m>-ell) {
            Table next{};
            for (int a=0;a<n;a++) for (int b=0;b<n;b++) {
                if (a) next[a-1][b]+=rp(a-1)*v[a][b];
                if (b) next[a][b-1]+=rp(b-1)*v[a][b];
            }
            for (auto &r:next) for (auto &w:r) w/=sqrtl((ell+m)*(ell-m+1));
            v=next;
        }
    }
    return out;
}

struct CSR {
    // Parallel local chunks avoid a second full-sized COO allocation.
    static constexpr int rows=1024;
    struct Chunk { vector<int> col,ptr; Vec val; };
    int nr,nc;
    vector<Chunk> chunks;
    CSR(const Sector& r,const Sector& c,int k,bool h=false):
        nr(int(r.reps.size())),nc(int(c.reps.size())),chunks((nr+rows-1)/rows) {
        const auto channels=k>=0 ? interactions(r.n,k,h) : Channels{};
        insist(k>=0 ? &r==&c : r.spin==1 && !c.spin,"operator sectors");
        #pragma omp parallel for schedule(dynamic)
        for (int b=0;b<int(chunks.size());b++) {
            auto &a=chunks[b];
            vector<pair<int,double>> terms;
            terms.reserve(512); a.ptr.push_back(0);
            for (int i=b*rows;i<min(nr,(b+1)*rows);i++) {
                Bits z=r.reps[i];
                terms.clear();
                auto emit=[&](Bits dst,double w) {
                    int id=c.label(dst);
                    if (id) terms.emplace_back(abs(id)-1,id>0 ? w : -w);
                };
                if (k<0) {
                    // Row on a spin-raised determinant, so apply J_0^dagger.
                    double s=(r.n-1)*.5;
                    for (int j=0;j<r.n;j++) for (int f=0;f<2;f++) {
                        Bits p=orb(r.n,j,f),q=orb(r.n,j,f+2);
                        if ((z&p) && !(z&q)) {
                            int sign=parity(z&(p-1))*parity((z^p)&(q-1));
                            emit(z^p^q,sign*sqrt(3.)*(j-s)/(s+1));
                        }
                    }
                } else for (const auto &ch:channels) for (const auto &p:ch) {
                    if (!(z&p.i) || !(z&p.j)) continue;
                    Bits x=z^p.i^p.j;
                    double u=p.w*parity(z&(p.i-1))*parity((z^p.i)&(p.j-1));
                    for (const auto &q:ch) if (!(x&(q.i|q.j))) {
                        double w=q.w*parity(x&(q.j-1))*parity((x^q.j)&(q.i-1));
                        emit(x|q.i|q.j,u*w);
                    }
                }
                stable_sort(terms.begin(),terms.end(),[](auto &x,auto &y){return x.first<y.first;});
                for (size_t j=0;j<terms.size();) {
                    int col=terms[j].first;
                    long double w=0;
                    do { w+=terms[j++].second; } while (j<terms.size() && terms[j].first==col);
                    if (w!=0.) {
                        a.col.push_back(col); a.val.push_back(double(w)*r.sizes[i]/c.sizes[col]);
                    }
                }
                a.ptr.push_back(int(a.col.size()));
            }
            a.col.shrink_to_fit(); a.val.shrink_to_fit();
        }
        size_t nnz=0;
        for (const auto &a:chunks) nnz+=a.col.size();
        cerr<<"matrix spin "<<r.spin<<" k "<<k<<" H "<<h<<" nnz "<<nnz<<endl;
        if (k>=0) check_symmetric();
    }
    void check_symmetric() const {
        double err=0.;
        #pragma omp parallel for schedule(dynamic) reduction(max:err)
        for (int b=0;b<int(chunks.size());b++) {
            auto &a=chunks[b];
            for (int i=0;i+1<int(a.ptr.size());i++) for (int k=a.ptr[i];k<a.ptr[i+1];k++) {
                int j=a.col[k];
                auto &z=chunks[j/rows];
                auto lo=z.col.begin()+z.ptr[j%rows], hi=z.col.begin()+z.ptr[j%rows+1];
                auto it=lower_bound(lo,hi,b*rows+i);
                double w=(it<hi && *it==b*rows+i) ? z.val[it-z.col.begin()] : 0.;
                err=max(err,abs(w-a.val[k]));
            }
        }
        insist(err<=1e-11,"projected matrix asymmetry");
    }
    Vec operator()(const Vec &x) const {
        insist(int(x.size())==nc,"matvec extent");
        Vec y(nr);
        #pragma omp parallel for schedule(static)
        for (int b=0;b<int(chunks.size());b++) {
            auto &a=chunks[b];
            for (int i=0;i+1<int(a.ptr.size());i++) {
                double s=0;
                #pragma omp simd reduction(+:s)
                for (int k=a.ptr[i];k<a.ptr[i+1];k++) s+=a.val[k]*x[a.col[k]];
                y[b*rows+i]=s;
            }
        }
        return y;
    }
};
