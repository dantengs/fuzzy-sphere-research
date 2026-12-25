#include "scalar_pairs.hpp"
#include <chrono>
#include <limits>

#ifdef __FAST_MATH__
#error "Pair contractions require ordinary IEEE arithmetic."
#endif

namespace dqcp::scalar_pairs {
namespace {
using Real=long double;
using Cx=std::complex<Real>;
using Vec=std::vector<Cx>;
using Table=std::vector<Real>;
static_assert(std::numeric_limits<Real>::digits>=64,"need at least a 64-bit significand");

// Fixed total s gives M=s-(n-1), L=n-1-k. The Hahn weight at k=0 is
// proportional to sqrt(binomial(n-1,a) binomial(n-1,s-a)). Multiplication
// by a-b followed by two reorthogonalizations generates the next degree.
// Explicitly impose swap parity, then verify the angular-momentum equation.
Table shell(int n,int s) {
    const int lo=std::max(0,s-n+1), m=std::min(s,2*n-2-s)+1;
    Table w(size_t(m)*m);
    auto f=[](int i){return std::lgamma(Real(i+1));};
    auto logw=[&](int a){int b=s-a;return -(f(a)+f(n-1-a)+f(b)+f(n-1-b))/2;};
    const Real shift=logw(s/2);
    for (int k=0;k<m;++k) {
        Real* u=w.data()+k*m;
        for (int x=0;x<m;++x) {
            const int a=x+lo;
            u[x]=k ? (2*a-s)*u[x-m] : std::exp(logw(a)-shift);
        }
        for (int pass=0;pass<2;++pass) {
            for (int x=0;x<=(m-1)/2;++x) {
                const int y=m-1-x,p=(k&1)?-1:1;
                u[x]=(u[x]+p*u[y])/2;
                u[y]=p*u[x];
            }
            for (int j=k%2;j<k;j+=2) {
                const Real* v=w.data()+j*m;
                Real dot=0;
                for (int x=0;x<m;++x) dot+=u[x]*v[x];
                for (int x=0;x<m;++x) u[x]-=dot*v[x];
            }
        }
        Real norm2=0;
        for (int x=0;x<m;++x) norm2+=u[x]*u[x];
        check(std::isfinite(norm2) && norm2>0,"invalid Hahn recurrence");
        const Real scale=(u[m-1]<0?-1:1)/std::sqrt(norm2);
        for (int x=0;x<m;++x) u[x]*=scale;
        const Real j=Real(n-1)/2,L=n-1-k;
        auto hop=[&](int a,int b){return std::sqrt(Real(n-1-a)*(a+1)*b*(n-b));};
        Real err=0;
        for (int x=0;x<m;++x) {
            const int a=lo+x,b=s-a;
            Real v=(2*j*(j+1)+2*(a-j)*(b-j)-L*(L+1))*u[x];
            if (x) v+=hop(b,a)*u[x-1];
            if (x+1<m) v+=hop(a,b)*u[x+1];
            err+=v*v;
        }
        check(std::sqrt(err)<1e-13L*n*n,"failed pair angular momentum check");
    }
    return w;
}

struct Flavor {
    int f,h;
    int weight() const {return f==h?1:2;} // D_k sums all ordered flavor pairs.
    bool active(int k) const {return f!=h || (k&1);}
};
// Grouped by conserved spin counts uu, dd, ud. Pair 03 plus 12 creates V.
constexpr Flavor flavors[]={{0,1},{0,0},{1,1}, {2,3},{2,2},{3,3}, {0,2},{0,3},{1,2},{1,3}};
struct Sector {int start,width,offset;};
constexpr Sector sectors[]={{0,3,0},{3,3,9},{6,4,18}};

struct Kernel {
    int n,d,block,span,nv,nc;
    const std::vector<Table>& tables;
    Vec late,early,g,h,bg,ah,work,tmp,transformed,a,b,c;
    Kernel(int n_,const std::vector<Table>& w)
        : n(n_),d(2*n),block(d*d),span(2*block),nv((n+1)/2),nc(n+nv),tables(w),
          late(span),early(span),g(span),h(span),bg(size_t(nc)*span),ah(bg.size()),
          work(span),tmp(size_t(n)*n),transformed(34*tmp.size()),a(nc),b(nc),c(size_t(nc)*nc) {}

    // Only equal-spin lines are present. Global flavor 2*spin+valley.
    int idx(int x,int f,int y,int p) const {
        return (f/2)*block+(2*x+(f&1))*d+2*y+(p&1);
    }
    void lines(const Z* row) {
        for (int i=0;i<d;++i) for (int j=0;j<d;++j) {
            const int x=i*d+j,y=j*d+i;
            const Real sign=((i^j)&1)?-1:1;
            late[x]=Cx(row[x]); early[x]=Cx(row[block+x]);
            g[x]=Cx(row[2*block+x]); h[x]=Cx(row[3*block+x]);
            late[block+x]=Real(i==j)-sign*std::conj(Cx(row[y]));
            early[block+x]=Real(i==j)-sign*std::conj(Cx(row[block+y]));
            g[block+x]=sign*std::conj(Cx(row[3*block+y]));
            h[block+x]=sign*std::conj(Cx(row[2*block+y]));
        }
    }

    // One internal contraction leaves L. The flavor tensor of D is
    // 2(delta_fg delta_hq - (-1)^k delta_fq delta_hg). For V it is the
    // real antisymmetric form Omega_03=Omega_12=1 on each side.
    void endpoint(const Vec& rho,const Vec& line,Vec& products,Vec& values) {
        std::fill(products.begin(),products.end(),Cx{});
        for (int s=0;s<2*n-1;++s) {
            const int lo=std::max(0,s-n+1),m=std::min(s,2*n-2-s)+1;
            const auto& w=tables[s];
            for (int x=0;x<m;++x) for (int y=0;y<m;++y) {
                int u=lo+x,v=lo+y,r=s-v,t=s-u;
                Cx tr{};
                for (int f=0;f<4;++f) tr+=rho[idx(r,f,t,f)];
                for (int k=0;k<m;++k) {
                    const Real z=w[k*m+x]*w[k*m+y];
                    for (int f=0;f<4;++f) for (int p=f&2;p<(f&2)+2;++p) {
                        const int off=idx(u,f,v,p);
                        const Cx exchange=rho[idx(r,f,t,p)];
                        products[size_t(nv+k)*span+off]+=2*z*((f==p?tr:Cx{})+((k&1)?exchange:-exchange));
                        if (!(k&1)) products[size_t(k/2)*span+off]+=z*rho[idx(r,3-p,t,3-f)];
                    }
                }
            }
        }
        for (int ch=0;ch<nc;++ch) {
            Cx* v=products.data()+size_t(ch)*span;
            std::fill(work.begin(),work.end(),Cx{});
            Cx value{};
            for (int q : {0,block}) for (int i=0;i<d;++i) for (int j=0;j<d;++j) {
                const Cx x=v[q+i*d+j];
                value+=x*rho[q+j*d+i];
                for (int l=0;l<d;++l) work[q+i*d+l]+=x*line[q+j*d+l];
            }
            values[ch]=value/Real(2);
            std::copy(work.begin(),work.end(),v);
        }
    }

    // For each (s,t), transform the exterior square of G in the two orbital
    // indices separately. Matrix rank in each fixed spin sector is bounded
    // by 3,3,4 in flavor space, independent of n. No many-body states.
    void project(int s,int t,int m,int l) {
        const int u=std::max(0,s-n+1),v=std::max(0,t-n+1);
        const auto& w=tables[s]; const auto& z=tables[t];
        for (auto sec:sectors) for (int i=0;i<sec.width;++i) for (int j=0;j<sec.width;++j) {
            auto f=flavors[sec.start+i],p=flavors[sec.start+j];
            Cx* out=transformed.data()+size_t(sec.offset+i*sec.width+j)*m*l;
            std::fill_n(tmp.data(),m*l,Cx{});
            for (int x=0;x<m;++x) for (int y=0;y<l;++y) {
                int r=u+x,q=v+y;
                Cx minor=g[idx(r,f.f,q,p.f)]*g[idx(s-r,f.h,t-q,p.h)];
                if (sec.width==3) minor-=g[idx(r,f.f,t-q,p.h)]*g[idx(s-r,f.h,q,p.f)];
                for (int k=(f.f==f.h);k<m;k+=(f.f==f.h?2:1))
                    tmp[k*l+y]+=w[k*m+x]*minor;
            }
            for (int k=0;k<m;++k) if (f.active(k))
                for (int h0=0;h0<l;++h0) if (p.active(h0)) {
                    Cx value{};
                    for (int y=0;y<l;++y) value+=tmp[k*l+y]*z[h0*l+y];
                    out[k*l+h0]=value;
                }
        }
    }

    // H^T is the conjugate spin-flipped G with one valley sign per leg.
    // For ud the spin flip also reverses the canonical pair, giving -(-1)^k.
    // The formula is valid field by field; it never interchanges late/early.
    void exchange(int s,int t) {
        const int m=std::min(s,2*n-2-s)+1,l=std::min(t,2*n-2-t)+1;
        project(s,t,m,l);
        for (int k=0;k<m;++k) for (int j=0;j<l;++j) {
            auto at=[&](int id){return transformed[size_t(id)*m*l+k*l+j];};
            auto add=[&](int i,int h0,Cx x){c[size_t(i)*nc+h0]+=x;};
            Cx dd{};
            for (auto sec:sectors) {
                bool ud=sec.width==4;
                auto dual=[&](int i,int l0) {
                    const auto f=flavors[sec.start+i];
                    const int sign=((f.f^f.h)&1)?-1:1;
                    return sign*(ud && !(l0&1)?-1:1);
                };
                auto flip=[&](int i){return ud && (i==1 || i==2) ? 3-i : i;};
                int other=ud ? 18 : 9-sec.offset;
                for (int i=0;i<sec.width;++i) for (int h0=0;h0<sec.width;++h0) {
                    auto f=flavors[sec.start+i],p=flavors[sec.start+h0];
                    if (!f.active(k) || !p.active(j)) continue;
                    auto x=at(sec.offset+i*sec.width+h0);
                    auto y=std::conj(at(other+flip(i)*sec.width+flip(h0)));
                    dd+=Real(f.weight()*p.weight()*dual(i,k)*dual(h0,j))*x*y;
                }
            }
            add(nv+k,nv+j,dd);
            auto ud=[&](int i,int h0){return at(18+4*i+h0);};
            // V is the coherent sum of the two ud flavors, with unit weights.
            // Only the other (D) endpoint contributes a multiplicity of two.
            auto mixed=[&](bool late_v) {
                auto sum=[&](int i){return late_v?ud(1,i)+ud(2,i):ud(i,1)+ud(i,2);};
                Cx total{};
                for (int i=0;i<4;++i) {
                    int q=(i==1 || i==2)?3-i:i;
                    Real phase=(i==q?-1:1)*(((late_v?j:k)&1)?-1:1);
                    total+=2*phase*sum(i)*std::conj(sum(q));
                }
                return total;
            };
            if (!(k&1)) add(k/2,nv+j,mixed(true));
            if (!(j&1)) add(nv+k,j/2,mixed(false));
            if (!((k|j)&1)) add(k/2,j/2,std::norm(ud(1,1)+ud(1,2)+ud(2,1)+ud(2,2)));
        }
    }

    void pair(const Z* row) {
        lines(row);
        endpoint(early,h,ah,a);
        endpoint(late,g,bg,b);
        for (int i=0;i<nc;++i) for (int j=0;j<nc;++j) {
            Cx value=b[i]*a[j];
            const Cx* x=bg.data()+size_t(i)*span;
            const Cx* y=ah.data()+size_t(j)*span;
            for (int q : {0,block}) for (int r=0;r<d;++r) for (int t=0;t<d;++t)
                value+=x[q+r*d+t]*y[q+t*d+r];
            c[size_t(i)*nc+j]=value;
        }
        for (int s=0;s<2*n-1;++s) for (int t=0;t<2*n-1;++t) exchange(s,t);
    }
};
} // namespace

Basis::Basis(int n) : n_(n) {
    check(n>=2 && n<=std::numeric_limits<int>::max()/8/n,"invalid pair dimension");
    for (int s=0;s<2*n-1;++s) tables_.push_back(shell(n,s));
}

Moments Basis::measure(const std::vector<Z>& packed,std::vector<double>* timings) const {
    using Clock=std::chrono::steady_clock;
    const size_t width=16u*size_t(n_)*n_,nc=channels(),pairs=packed.size()/width;
    check(pairs && packed.size()==pairs*width,"invalid packed Green shape");
    for (Z z:packed) if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
        throw std::runtime_error("nonfinite Green input");
    Kernel kernel(n_,tables_);
    Moments out;
    out.one.resize(pairs*nc); out.late.resize(pairs*nc); out.two.resize(pairs*nc*nc);
    if (timings) timings->resize(pairs);
    for (size_t i=0;i<pairs;++i) {
        auto start=timings?Clock::now():Clock::time_point{};
        kernel.pair(packed.data()+i*width);
        auto copy=[&](const Vec& src,std::vector<Z>& dst) {
            for (size_t j=0;j<src.size();++j) {
                Z z(src[j]);
                if (!std::isfinite(z.real()) || !std::isfinite(z.imag()))
                    throw std::runtime_error("nonfinite scalar channel");
                dst[i*src.size()+j]=z;
            }
        };
        copy(kernel.a,out.one);copy(kernel.b,out.late);copy(kernel.c,out.two);
        if (timings) (*timings)[i]=std::chrono::duration<double>(Clock::now()-start).count();
    }
    return out;
}
} // namespace dqcp::scalar_pairs
