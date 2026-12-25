// Independent scalar G, <D> and <D^2>. No file I/O or embedded spectra.
// Auxiliary validator uses a finite-width determinant, not the main solver.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <stdexcept>
#include <unordered_map>
#include <utility>
#include <vector>

namespace {
using X = std::uint64_t;
using R = long double;
constexpr int W = 16;
using Row = std::array<R,W>;
using States = std::unordered_map<X,Row>;
using Pair = std::pair<X,Row>;
constexpr X halves = 0x5555555555555555ULL;
constexpr X neg_first = 0x2222222222222222ULL;
constexpr X neg_second = 0x8888888888888888ULL;
constexpr X empty_key = ~X(0);

void check(bool ok) {
    if (!ok) throw std::runtime_error("scalar check");
}
int pop(X x) { return __builtin_popcountll(x); }
X site(int orbital, int flavor) {
    // Adjacent ordered doublets 02 and 31.
    constexpr int loc[4] = {0,3,1,2};
    return X(1) << (4 * orbital + loc[flavor]);
}
X group(X x) { return (x & halves) + ((x >> 1) & halves); }
X mix(X x) {
    x = (x ^ (x >> 30)) * 0xbf58476d1ce4e5b9ULL;
    x = (x ^ (x >> 27)) * 0x94d049bb133111ebULL;
    return x ^ (x >> 31);
}

struct Transition {
    X from, to, parity;
    R coefficient;
    // c^+_a c^+_b c_d c_c, with no assumption about repeated sites.
    Transition(X a,X b,X c,X d,R weight) : from(c|d), to(a|b), parity(0), coefficient(weight) {
        check(a!=b && c!=d);
        X toggled=0;
        for (X p : {c,d,b,a}) {
            if (pop(toggled & (p-1))&1) coefficient=-coefficient;
            parity^=p-1;
            toggled^=p;
        }
    }
    bool apply(X x, X& y, R& weight) const {
        if ((x&from)!=from) return false;
        x^=from;
        if (x&to) return false;
        y=x|to;
        weight = pop((x^from)&parity)&1 ? -coefficient : coefficient;
        return true;
    }
};

// Explicit highest weight followed by normalized L_-. Use reflection
// below the equator to avoid unstable long recurrences at the south pole.
using Waves = std::vector<std::vector<R>>;
Waves orbital(int n,int r) {
    const int m=n-1,l=m-r;
    Waves p(2*m+1,std::vector<R>(n));
    auto &top = p[m+l];
    top[m]=1;
    for (int d=0;d<r;++d) {
        top[m-d-1] = -top[m-d]*std::sqrt(R((r-d)*(m-r+d+1))/R((d+1)*(m-d)));
    }
    R norm=0;
    for (R v:top) norm+=v*v;
    for (R &v:top) v/=std::sqrt(norm);
    for (int t=m+l;t>m;--t) {
        const R den=std::sqrt(R((t-r)*(2*m-r-t+1)));
        for (int i=t-m;i<=m;++i) {
            const int j=t-i;
            if (i) p[t-1][i-1]+=p[t][i]*std::sqrt(R(i*(m+1-i)))/den;
            if (j) p[t-1][i]+=p[t][i]*std::sqrt(R(j*(m+1-j)))/den;
        }
        for (int i=0;i<n;++i) p[2*m-t][m-i]=p[t][i]; // even r
    }
    for (int t=r;t<=2*m-r;++t) {
        R sum=0;
        for (int i=std::max(0,t-m);i<=std::min(t,m);++i) {
            check(std::abs(p[t][i]-p[t][t-i])<1.e-12L);
            sum+=p[t][i]*p[t][i];
        }
        check(std::abs(sum-1)<1.e-12L);
    }
    return p;
}

struct Model {
    int n,u,nbase,width;
    X filled=0;
    std::vector<Waves> waves;
    std::vector<Transition> rules,local;

    Model(int count,int a): n(count),u(2*n-1),nbase(1+(n+1)/2),width(2*nbase) {
        check(n>=3 && n<=14 && (a==0 || a==1) && width<=W);
        for (int i=0;i<n;++i) filled|=site(i,0)|site(i,3);
        for (int r=0;r<n;r+=2) waves.push_back(orbital(n,r));
        for (int t=0;t<u;++t) {
            for (int i=std::max(0,t+1-n);i<=std::min(t,n-1);++i) {
                for (int j=std::max(0,t+1-n);j<=std::min(t,n-1);++j) {
                    auto include = [&](int b,int c,int f,int g,int factor) {
                        Transition w(site(i,b),site(t-i,c),site(j,f),site(t-j,g),
                                     factor*waves[0][t][i]*waves[0][t][j]);
                        rules.push_back(w);
                        if (t==a) local.push_back(w);
                    };
                    for (int b=0;b<4;++b) for (int c=b+1;c<4;++c) {
                        include(b,c,b,c,b+c==3 ? 1 : 2);
                    }
                    include(0,3,1,2,-1);
                    include(1,2,0,3,-1);
                }
            }
        }
        if (a==1) {
            std::reverse(rules.begin(),rules.end());
            std::reverse(local.begin(),local.end());
        }
    }

    States columns() const {
        States initial,answer;
        initial[filled][0]=1;
        for (int t=0;t<u;++t) {
            for (int i=std::max(0,t+1-n);i<=std::min(t,n-1);++i) {
                for (int j=std::max(0,t+1-n);j<=std::min(t,n-1);++j) {
                    Transition move(site(i,1),site(t-i,2),site(j,0),site(t-j,3),1);
                    X y=0;
                    R sign=0;
                    check(move.apply(filled,y,sign) && !initial.count(y));
                    auto &v=initial[y];
                    for (int k=0;k<nbase-1;++k) v[k+1]=sign*waves[k][t][i]*waves[k][t][j];
                }
            }
        }
        for (const auto &p:initial) {
            auto &target=answer[p.first];
            for (int k=0;k<nbase;++k) {
                target[k]=p.second[k];
                target[k+nbase]-=u*p.second[k];
            }
            for (const auto &r:rules) {
                X y; R value;
                if (!r.apply(p.first,y,value)) continue;
                auto &out=answer[y];
                for (int k=0;k<nbase;++k) out[k+nbase]+=value*p.second[k];
            }
        }
        for (const auto &p:answer) {
            check(std::abs(p.second[nbase]+p.second[1])<1.e-12L);
            check(pop(p.first)==2*n);
        }
        return answer;
    }

    States local_image(const States &all) const {
        States image;
        for (const auto &p:all) {
            auto &self=image[p.first];
            for (int k=0;k<width;++k) self[k]-=p.second[k];
            for (const auto &r:local) {
                X y; R value;
                if (!r.apply(p.first,y,value)) continue;
                auto &out=image[y];
                for (int k=0;k<width;++k) out[k]+=value*p.second[k];
            }
        }
        return image;
    }
};

struct Bucket {
    std::vector<Pair> states;
};
struct Rotation {
    std::unordered_map<X,Bucket> blocks;
    R beta[W][W]{};
    int width;
    Rotation(const States &rows,int w):width(w) {
        for (int m=0;m<W;++m) for (int h=0;h<=m;++h)
            beta[m][h]=6*std::tgamma(R(m-h+2))*std::tgamma(R(h+2))/std::tgamma(R(m+4));
        for (const auto &p:rows) {
            if (std::any_of(p.second.begin(),p.second.end(),[](R v){return v!=0;}))
                blocks[group(p.first)].states.push_back(p);
        }
    }
    bool project(X x,Row &out) const {
        auto it=blocks.find(group(x));
        if (it==blocks.end()) return false;
        out.fill(0);
        const int singles=pop((x^(x>>1)) & halves);
        check(singles%2==0 && singles/2<W);
        const auto *mass=beta[singles/2];
        for (const auto &entry:it->second.states) {
            const X y=entry.first;
            const X diff=x^y;
            const int d=pop(diff);
            check(d%4==0 && d<=2*singles);
            const bool odd=pop(((x&neg_first)|(y&neg_second))&diff)&1;
            const R v=odd ? -mass[d/4] : mass[d/4];
            for (int k=0;k<width;++k) out[k]+=v*entry.second[k];
        }
        return true;
    }
};

struct Cache {
    // Bounded, direct mapped. Always check the complete key before use.
    const Rotation &rotation;
    std::vector<X> key;
    std::vector<Row> data;
    explicit Cache(const Rotation &v,int n):rotation(v),
        key(std::size_t(1) << (n<8 ? 15 : 19),empty_key), data(key.size()) {}
    const Row *get(X x) {
        const auto pos=mix(x)&(key.size()-1);
        if (key[pos]==x) return &data[pos];
        if (!rotation.project(x,data[pos])) return nullptr;
        key[pos]=x;
        return &data[pos];
    }
};

struct Sum {
    R total=0,correction=0;
    void add(R value) {
        const R y=value-correction;
        const R t=total+y;
        correction=(t-total)-y;
        total=t;
    }
};
using Accumulator = std::array<std::array<Sum,W>,W>;

void calculate(int n,int leg,double *dst,std::uint64_t *count) {
    Model m(n,leg);
    States all=m.columns();
    const int b=m.width;
    count[0]=all.size();
    std::vector<X> order;
    order.reserve(all.size());
    for (const auto &p:all) order.push_back(p.first);
    std::sort(order.begin(),order.end());
    if (leg) std::reverse(order.begin(),order.end());
    Accumulator gram{},op{},square{};
    {
        Rotation projection(all,b);
        for (X x:order) {
            const Row &x0=all.at(x);
            Row g{};
            projection.project(x,g);
            for (int i=0;i<b;++i) if (x0[i]!=0)
                for (int j=0;j<b;++j) gram[i][j].add(x0[i]*g[j]);
        }
    }
    // On the right, only one component is used. The left insertion is full.
    Rotation one(m.local_image(all),b);
    count[1]=one.blocks.size();
    Cache cache(one,n);
    for (X x:order) {
        const Row &x0=all.at(x);
        Row diag{};
        if (const Row *local=cache.get(x)) diag=*local;
        Row acc{};
        R self=-m.u;
        for (const auto &r:m.rules) {
            X y; R w;
            if (!r.apply(x,y,w)) continue;
            if (x==y) { self+=w; continue; }
            const Row *rot=cache.get(y);
            if (!rot) continue;
            for (int j=0;j<b;++j) acc[j]+=w*(*rot)[j];
        }
        for (int j=0;j<b;++j) {
            acc[j]+=self*diag[j];
            for (int i=0;i<b;++i) if (x0[i]!=0) {
                op[i][j].add(m.u*x0[i]*diag[j]);
                square[i][j].add(m.u*x0[i]*acc[j]);
            }
        }
    }
    for (int i=0;i<b;++i) for (int j=0;j<b;++j) {
        const int k=i*b+j;
        dst[k]=double(gram[i][j].total);
        dst[b*b+k]=double(op[i][j].total);
        dst[2*b*b+k]=double(square[i][j].total);
    }
    count[2]=m.rules.size();
    count[3]=m.local.size();
}
} // namespace

extern "C" int scalar_norm(int n,int leg,double *dst,std::size_t len,std::uint64_t *count,std::size_t nchars) {
    try {
        if (n<3 || n>14 || !dst || !count || (leg!=0 && leg!=1)) return 2;
        const std::size_t b=2*(1+(n+1)/2);
        if (len!=3*b*b || nchars!=4) return 3;
        calculate(n,leg,dst,count);
        for (std::size_t i=0;i<len;++i) if (!std::isfinite(dst[i])) return 4;
        return 0;
    } catch (...) {
        return 1;
    }
}
