// Variational pole generator with a cap. The orbit metric and both outer
// H insertions are untruncated. No file I/O, fitted levels or stored vectors.
// CAR and angular-wave conventions follow the 2.0.0 residual validator.
#include <algorithm>
#include <cfloat>
#include <limits>
#include <memory>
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

struct Sum {
    R total=0,correction=0;
    void add(R value) {
        const R y=value-correction;
        const R t=total+y;
        correction=(t-total)-y;
        total=t;
    }
};

constexpr int depth = 8;
constexpr X filledmask = 0x5555555555555555ULL; // 0,3 in 0231 order
constexpr X chargemask = 0x9999999999999999ULL; // 0,1
using Id=std::uint32_t;
struct Hash { std::size_t operator()(X x) const {return mix(x);} };
using Index = std::unordered_map<X,Id,Hash>;
Id narrow(std::size_t j) { check(j<std::numeric_limits<Id>::max()); return Id(j); }
int hcount(X x) {return pop(x & ~filledmask);}
int charge(X x) {return pop(x & chargemask) - pop(x)/2;}

std::vector<R> trace(int n, int ell, bool alternate) {
    const int u=2*n-1;
    std::vector<int> points;
    for (int i=0;i<=ell;++i) points.push_back(i);
    // For the smallest allowed shell the T stencil is already complete.
    if (alternate && n>ell+1) points.back()++;
    std::vector<R> w(u);
    auto z=[=](int t) {return (t+1-n)*(t+1-n);};
    for (int a:points) for (int t=0;t<u;++t) {
        R term=1;
        for (int b:points) if (a!=b) term*=R(z(t)-z(b))/R(z(a)-z(b));
        w[a]+=term;
    }
    for (int k=0;k<=ell;++k) {
        R target=0,actual=0;
        for (int t=0;t<u;++t) {
            R y=1;
            for (int i=0;i<k;++i) y*=z(t);
            target+=y;
            actual+=w[t]*y;
        }
        check(std::abs(actual-target)<1.e-13L*target);
    }
    return w;
}

using Combos = std::vector<std::vector<X>>;
Combos subsets(int n,int a,int ka,int b,int kb) {
    // k=0,1,2 only. Group two independent subsets by total orbital index.
    Combos out((ka+kb)*(n-1)+1);
    auto walk=[&](auto&& f,int first,int left,int other,int t,X word)->void {
        if (!left && !other) {out.at(t).push_back(word);return;}
        const bool first_leg=left>0;
        const int count=first_leg ? left : other;
        for (int i=first;i<=n-count;++i) {
            int next=first_leg && left==1 ? 0 : i+1;
            f(f,next,left-int(first_leg),other-int(!first_leg),t+i,
              word|site(i,first_leg?a:b));
        }
    };
    walk(walk,0,ka,kb,0,0);
    return out;
}

struct Edge {
    Id j;
    int code;
};

struct Model {
    const int n,u,ell,cap,seeds,cols;
    X full=0;
    std::vector<X> words;
    Index index;
    std::vector<Transition> rules,local,raising;
    std::vector<Waves> waves;
    std::vector<R> diag;
    std::vector<std::size_t> offset;
    std::vector<Edge> edges;

    Model(int size, int sector, int leg):n(size),u(2*n-1),ell(sector),
        cap(ell==1 ? 3:4),seeds(ell ? 1:std::max(1,(n+1)/2-1)),cols(seeds*depth) {
        check(n>=3 && n<=16 && ell>=0 && ell<=2 && (leg==0 || leg==1));
        for (int i=0;i<n;++i) full|=site(i,0)|site(i,3);
        for (int r=0;r<2*seeds;r+=2) waves.push_back(orbital(n,r));
        auto weights=trace(n,ell,leg);
        for (int t=0;t<u;++t) {
            for (int i=std::max(0,t+1-n);i<=std::min(t,n-1);++i) {
                for (int j=std::max(0,t+1-n);j<=std::min(t,n-1);++j) {
                    auto include=[&](int b,int c,int f,int g,int factor) {
                        Transition w(site(i,b),site(t-i,c),site(j,f),site(t-j,g),
                                     factor*waves[0][t][i]*waves[0][t][j]);
                        rules.push_back(w);
                        if (f==0 && g==3 && b==1 && c==2) raising.push_back(w);
                        if (weights[t]!=0) {
                            w.coefficient*=weights[t];
                            local.push_back(w);
                        }
                    };
                    for (int b=0;b<4;++b) for (int c=b+1;c<4;++c)
                        include(b,c,b,c,b+c==3?1:2);
                    include(0,3,1,2,-1);
                    include(1,2,0,3,-1);
                }
            }
        }
        if (leg) for (auto p:{&rules,&raising,&local}) std::reverse(p->begin(),p->end());
        for (int k=0;k<=cap/2;++k) {
            for (int sign=0;sign<=(ell==1);++sign) {
                int a=k+int(ell==1 && sign==0),b=k+int(ell==1 && sign==1);
                auto holes=subsets(n,0,a,3,b);
                auto particles=subsets(n,2,a,1,b);
                for (std::size_t t=0;t<holes.size();++t)
                    for (X x:holes[t]) for (X y:particles[t]) words.push_back(full^x^y);
            }
        }
        std::sort(words.begin(),words.end());
        if (leg) std::reverse(words.begin(),words.end());
        index.reserve(words.size());
        for (std::size_t k=0;k<words.size();++k) {
            X x=words[k];
            check(pop(x)==2*n && hcount(x)<=cap && std::abs(charge(x))==(ell==1));
            check(index.emplace(x,narrow(k)).second);
        }
        prepare();
    }

    void prepare() {
        // CSR of the internal recurrence only. Full-space terms re-enter at both outer legs.
        offset.reserve(words.size()+1);
        diag.reserve(words.size());
        edges.reserve(words.size()*80);
        for (X x:words) {
            offset.push_back(edges.size());
            Sum self;
            self.add(-u);
            for (int i=0;i<int(rules.size());++i) {
                const auto& rule=rules[i];
                R v;
                X y;
                if (!rule.apply(x,y,v) || hcount(y)>cap) continue;
                if (x==y) self.add(v);
                else edges.push_back({index.at(y),v==rule.coefficient?i+1:-i-1});
            }
            diag.push_back(self.total);
        }
        offset.push_back(edges.size());
    }

    R strength(int code) const {
        R v=rules[std::abs(code)-1].coefficient;
        return code>0?v:-v;
    }

    template<class A>
    void start(std::vector<A>& q) const {
        if (ell==1) {
            for (int i=0;i<n;++i) for (int f:{0,3}) {
                X from=site(i,f),to=site(i,f==0?2:1),watch=site(i,3-f),y=0;
                R v=0,mag=R(2*i+1-n)/2;
                check(Transition(to,watch,from,watch,mag).apply(full,y,v));
                check(v==mag);
                q[index.at(y)][0]=v;
            }
            return;
        }
        if (ell==0) q[index.at(full)][0]=1;
        for (int t=0;t<u;++t) {
            for (int i=std::max(0,t+1-n);i<=std::min(t,n-1);++i) {
                for (int j=std::max(0,t+1-n);j<=std::min(t,n-1);++j) {
                    X y=0;
                    R v=0;
                    check(Transition(site(i,1),site(t-i,2),site(j,0),site(t-j,3),1).apply(full,y,v));
                    auto& z=q[index.at(y)];
                    const R entry=v*waves[0][t][i]*waves[0][t][j];
                    if (ell==2) z[0]=entry*(R(3*(t+1-n)*(t+1-n))/(n*(n-1))-1);
                    else for (int k=1;k<seeds;++k) {
                        const R c=R(2*(n-1-2*k)+1)/(n*(n+1)/2-u);
                        z[k]=v*waves[k][t][i]*waves[k][t][j]+c*entry;
                    }
                }
            }
        }
    }
};

template<int W>
struct Vectors {
    using Row=std::array<R,W>;
    const Model& h;
    const int b,m;
    std::vector<Row> q;
    std::vector<R> lengths;
    explicit Vectors(const Model& model):h(model),b(h.cols),m(h.seeds),
        q(h.words.size()),lengths(b) {
        check(b<=W);
        h.start(q);
        for (int d=0;d<depth;++d) {
            if (d) {
                const int prev=(d-1)*m,next=d*m;
                for (std::size_t i=0;i<q.size();++i) {
                    Row& y=q[i];
                    for (int k=0;k<m;++k) y[next+k]=h.diag[i]*y[prev+k];
                    for (std::size_t z=h.offset[i];z<h.offset[i+1];++z) {
                        const auto& edge=h.edges[z];
                        R v=h.strength(edge.code);
                        const Row& x=q[edge.j];
                        for (int k=0;k<m;++k) y[next+k]+=v*x[prev+k];
                    }
                }
                for (int pass=0;pass<2;++pass) for (int j=0;j<d;++j) {
                    std::array<Sum,7> dot{};
                    for (const auto& x:q)
                        for (int k=0;k<m;++k) dot[k].add(x[next+k]*x[j*m+k]);
                    for (auto& y:q)
                        for (int k=0;k<m;++k) y[next+k]-=dot[k].total*y[j*m+k];
                }
            }
            for (int k=0;k<m;++k) {
                int col=d*m+k;
                Sum sq;
                for (const auto& x:q) sq.add(x[col]*x[col]);
                R length=lengths[col]=std::sqrt(sq.total);
                check(std::isfinite(length) && (d || length>1.e-9L));
                if (length>1.e-9L) for (auto& x:q) x[col]/=length;
                else for (auto& x:q) x[col]=0;
                for (int j=k;j<=col;j+=m) {
                    Sum dot;
                    for (const auto& x:q) dot.add(x[j]*x[col]);
                    check(std::abs(dot.total-(j==col && length>1.e-9L))<1.e-12L);
                }
            }
        }
    }
};

template<int W>
struct Orbit {
    using Row=std::array<R,W>;
    using Entry=std::pair<X,Id>;
    const int b,ell;
    R beta[17][17]{};
    std::unordered_map<X,std::vector<Entry>,Hash> blocks;
    const Row* data;

    Orbit(const std::vector<X>& words,const std::vector<Row>& cols,int width,int sector):
        b(width),ell(sector),data(cols.data()) {
        check(words.size()==cols.size() && width<=W);
        for (int m=0;m<=16;++m) for (int h=0;h<=m;++h)
            beta[m][h]=6*std::tgamma(R(m-h+2))*std::tgamma(R(h+2))/std::tgamma(R(m+4));
        for (std::size_t i=0;i<words.size();++i) {
            if (std::any_of(cols[i].begin(),cols[i].begin()+b,[](R v){return v!=0;}))
                blocks[group(words[i])].push_back({words[i],narrow(i)});
        }
    }

    bool apply(X x,Row& out) const {
        auto it=blocks.find(group(x));
        if (it==blocks.end()) return false;
        const int singles=pop((x^(x>>1))&halves),m=singles/2;
        check(singles%2==0 && m<=16);
        std::fill_n(out.begin(),b,R(0));
        int a=charge(x);
        for (const auto& entry:it->second) {
            X y=entry.first,diff=x^y;
            int d=pop(diff);
            check(d%4==0 && d/4<=m);
            const int j=d/4;
            const bool odd=pop(((x&neg_first)|(y&neg_second))&diff)&1;
            R v=odd ? -beta[m][j]:beta[m][j];
            if (ell==1) {
                check(std::abs(a)==1 && std::abs(charge(y))==1);
                v*= (a*charge(y)+3*R(m-2*j)/(m+4))/10;
            }
            const auto& other=data[entry.second];
            for (int k=0;k<b;++k) out[k]+=v*other[k];
        }
        return true;
    }
};

template<int W>
struct Image {
    using Row=std::array<R,W>;
    std::vector<X> words;
    std::vector<Row> rows;

    explicit Image(const Vectors<W>& v) {
        const Model& m=v.h;
        const int b=v.b;
        Index idx;
        // Assign additional rows their own indices before allocating the dense
        // slab. Local d_t may leave the cap. Do not discard any such term.
        words=m.words;
        idx=m.index;
        for (X x:m.words) for (const auto& r:m.local) {
            X y; R w;
            if (r.apply(x,y,w) && idx.emplace(y,narrow(words.size())).second)
                words.push_back(y);
        }
        rows.resize(words.size());
        for (std::size_t i=0;i<m.words.size();++i) {
            const Row& q=v.q[i];
            for (int k=0;k<b;++k) rows[i][k]-=m.u*q[k];
            for (const auto& r:m.local) {
                X y; R w;
                if (!r.apply(m.words[i],y,w)) continue;
                auto& o=rows[idx.at(y)];
                for (int k=0;k<b;++k) o[k]+=w*q[k];
            }
        }
    }
};

template<int W>
void compute(const Model& m,double* dst,std::uint64_t* stats) {
    using Row=std::array<R,W>;
    Vectors<W> v(m);
    const int b=m.cols;
    stats[0]=m.words.size();
    stats[1]=m.edges.size();
    stats[2]=m.local.size();
    stats[3]=LDBL_MANT_DIG;
    int count=b+3*b*b;
    std::vector<Sum> matrix(count);
    for (int k=0;k<b;++k) matrix[k].add(v.lengths[k]);
    auto accumulate=[&](int slot,const Row& x,const Row& y) {
        for (int i=0;i<b;++i) if (x[i]!=0)
            for (int j=0;j<b;++j) matrix[b+slot*b*b+i*b+j].add(x[i]*y[j]);
    };
    {
        Orbit<W> rot(m.words,v.q,b,m.ell);
        for (std::size_t i=0;i<m.words.size();++i) {
            Row t{};
            if (rot.apply(m.words[i],t)) accumulate(0,v.q[i],t);
        }
    }
    Image<W> local(v);
    stats[4]=local.words.size();
    Orbit<W> rot(local.words,local.rows,b,m.ell);
    stats[5]=rot.blocks.size();
    // Full D on the left. Terms into the clipped space use the precomputed
    // CSR. All complementary terms raise h by two from its maximal value.
    const std::size_t slots=std::size_t(1)<<(m.n<8?14:19);
    std::vector<X> tags(slots,empty_key);
    std::vector<Row> memo(slots);
    for (std::size_t i=0;i<m.words.size();++i) {
        X x=m.words[i];
        const Row& left=v.q[i];
        Row right{};
        rot.apply(x,right);
        accumulate(1,left,right);
        Row inside{};
        for (int k=0;k<b;++k) inside[k]=m.diag[i]*left[k];
        for (std::size_t z=m.offset[i];z<m.offset[i+1];++z) {
            const Edge& edge=m.edges[z];
            R coeff=m.strength(edge.code);
            const Row& in=v.q[edge.j];
            for (int k=0;k<b;++k) inside[k]+=coeff*in[k];
        }
        accumulate(2,inside,right);
        if (hcount(x)!=m.cap) continue;
        Row outside{};
        for (const auto& r:m.raising) {
            X y; R w;
            if (!r.apply(x,y,w)) continue;
            const std::size_t j=mix(y)&(slots-1);
            if (tags[j]!=y) {
                if (!rot.apply(y,memo[j])) continue;
                tags[j]=y;
            }
            for (int k=0;k<b;++k) outside[k]+=w*memo[j][k];
        }
        accumulate(2,left,outside);
    }
    for (int i=0;i<count;++i) {
        R exact=matrix[i].total;
        check(std::isfinite(exact));
        dst[i]=double(exact);
        dst[i+count]=double(exact-R(dst[i]));
        check(R(dst[i])+R(dst[i+count])==exact);
    }
}
} // namespace

extern "C" int orbit_moments(int n,int ell,int leg,double *dst,std::size_t len,
                            std::uint64_t *stats,std::size_t nstats) {
    try {
        if (n<3 || n>16 || ell<0 || ell>2 || (leg!=0 && leg!=1) || !dst ||
            !stats || nstats!=6 || LDBL_MANT_DIG<63) return 2;
        const std::size_t b=depth*(ell ? 1:std::max(1,(n+1)/2-1));
        if (len!=2*(b+3*b*b)) return 3;
        Model m(n,ell,leg);
        if (b<=8) compute<8>(m,dst,stats);
        else if (b<=24) compute<24>(m,dst,stats);
        else if (b<=40) compute<40>(m,dst,stats);
        else compute<56>(m,dst,stats);
        // Additional storage-layout validation only. These recomputed values
        // never enter the output. Use the same inputs and every outer leg.
        if (n<=6) {
            std::vector<double> test(len);
            std::array<std::uint64_t,6> meta{};
            for (int width:{24,40,56}) if (int(b)<=width) {
                if (width==24) compute<24>(m,test.data(),meta.data());
                if (width==40) compute<40>(m,test.data(),meta.data());
                if (width==56) compute<56>(m,test.data(),meta.data());
                check(std::equal(meta.begin(),meta.end(),stats));
                for (std::size_t j=0;j<len;++j)
                    check(std::abs(dst[j]-test[j])<=1.e-12*std::max(1.,std::abs(dst[j])));
            }
        }
        return 0;
    } catch (...) {return 1;}
}
