// Finite-projection block moments. No many-body sector, K estimator or path projector.
#include <array>
#include <cmath>
#include <complex>
#include <random>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <algorithm>
#include <numeric>
#include <vector>
#include <stdexcept>
#include <string>
#include <omp.h>
#include <cstdint>
using Z=std::complex<double>;
#include "schema.hpp"
constexpr int N=5, pairs=N*(N-1)/2;
constexpr uint64_t master=0x62c97bd43ff10000ULL;
#include "tensors.hpp"
struct Term { M f; int spin,rank; };
// Ordered orbital pair projectors J=4 and 3 at fixed i+j. The J=3
// wavefunction has an extra antisymmetric factor and its own normalization.
static double projector(int a,int b,int i,int j,bool odd){
    if(a+b!=i+j)return 0.;
    constexpr double choose[N]={1,4,6,4,1};
    auto amplitude=[&](int r,int s){
        return std::sqrt(choose[r]*choose[s])*(odd?r-s:1.);
    };
    double n=0;
    for(int r=std::max(0,i+j-N+1);r<=std::min(i+j,N-1);++r){
        double y=amplitude(r,i+j-r);
        n+=y*y;
    }
    return n?amplitude(a,b)*amplitude(i,j)/n:0.;
}
struct Model {
    std::vector<Term> terms;
    double ec=0, mu2=0, mu4=0;
    Model(){
        auto axes=harmonics();
        std::array<double,N> p{},u{},b{};
        double alpha=0, w=(2.*N-1)/N;
        for(int l=0;l<N;++l){
            if(l) w*=double(N-l)/(N+l);
            p[l]=w;
            u[l]=w*(v0+v1*(2*N-3)/(2*N-1)*(1.-2.*l*(l+1)/(N-1)));
            alpha=std::max(alpha,std::abs(u[l])/p[l]);
        }
        for(int l=0;l<N;++l){
            b[l]=(alpha*p[l]-u[l])*.5;
            if(std::abs(b[l])<1e-13)b[l]=0;
            double a=u[l]+b[l];
            check(a>0 && (l?b[l]>0:b[l]==0));
            ec-=.5*(2*l+1)*(a+b[l]);
            if(!l)ec+=.5*N*a;
            for(auto &f:axes[l]) for(int s=0;s<2;++s){
                double g=s?b[l]:a;
                if(g==0 || !l)continue;
                terms.push_back({combine(f,std::sqrt(g),{},0.),s,l});
            }
        }
        check(terms.size()==2*(N*N-1) && std::abs(ec)<1e-11);
        // Gaussian moments of the unscaled spin matrix S.  Wick pairings:
        // 2 tr(F_i^2 F_j^2) + tr(F_i F_j F_i F_j).
        for(auto &x:terms) if(x.spin){
            const auto f2=mul(x.f,x.f);
            mu2+=dot(x.f,x.f).real();
            for(auto &y:terms) if(y.spin){
                auto xy=mul(x.f,y.f);
                mu4+=2*dot(f2,mul(y.f,y.f)).real()+dot(adj(xy),xy).real();
            }
        }
        // Independent two-particle check of all ordered matrix elements.
        for(int a=0;a<N;++a) for(int b1=0;b1<N;++b1)
        for(int i=0;i<N;++i) for(int j=0;j<N;++j){
            Z opposite=0., same=0.;
            for(int l=0;l<N;++l) for(auto &f:axes[l]){
                Z val=f[a][i]*f[b1][j];
                opposite+=u[l]*val;
                same+=(u[l]+2*b[l])*val;
            }
            double j4=projector(a,b1,i,j,false),j3=projector(a,b1,i,j,true);
            check(std::abs(opposite-v0*j4-v1*j3)<1e-11);
            check(std::abs(same-alpha*j4)<1e-11);
        }
    }
};
static M exponential(M a){
    // exp(i*a) for Hermitian a; scaling/squaring and bounded Taylor tail.
    double n=norm(a);
    check(std::isfinite(n));
    int m=0;
    while(n>.5){ n*=.5; ++m; }
    const Z scale(0.,std::ldexp(1.,-m));
    M r=ident();
    for(int k=15;k>0;--k) r=combine(ident(),1.,mul(a,r),scale/double(k));
    while(m-->0)r=mul(r,r);
    return r;
}
static Prop start(){
    Prop y{};
    for(int i=0;i<N;++i){
        y[0][i][i]=y[0][i][N+i]=y[1][i][i]=is2;
        y[1][i][N+i]=-is2;
    }
    return y;
}
static void field(Prop &y,double c,double s){
    for(int i=0;i<N;++i)for(int j=0;j<2*N;++j){
        Z a=y[0][i][j], b=y[1][i][j];
        y[0][i][j]=c*a+s*b;
        y[1][i][j]=c*b+s*a;
    }
}
struct Pair {int i,j,k,l,m,sign;};
static constexpr auto splits=[]{
    std::array<Pair,pairs> out{};
    int r=0;
    for(int i=0;i<N;++i)for(int j=i+1;j<N;++j){
        int idx[3]{},s=0;
        for(int k=0;k<N;++k)if(k!=i && k!=j)idx[s++]=k;
        out[r++]={i,j,idx[0],idx[1],idx[2],((i+j)&1)?1:-1};
    }
    return out;
}();
static Z det(const M& a){
    // Laplace expansion along rows 0,1. No determinant inverses.
    Z d=0.;
    for(auto [i,j,k,l,m,sign]:splits){
        Z first=a[0][i]*a[1][j]-a[0][j]*a[1][i];
        Z rest=a[2][k]*(a[3][l]*a[4][m]-a[3][m]*a[4][l])
              -a[2][l]*(a[3][k]*a[4][m]-a[3][m]*a[4][k])
              +a[2][m]*(a[3][k]*a[4][l]-a[3][l]*a[4][k]);
        d+=double(sign)*first*rest;
    }
    return d;
}
using Blocks=std::array<std::array<M,2>,2>;
static Blocks blocks(const Prop &p){
    Blocks b{};
    for(int a=0;a<2;++a) for(int k=0;k<2;++k)
    for(int i=0;i<N;++i) for(int j=0;j<N;++j)
        b[a][k][i][j]=is2*(p[0][i][k*N+j]+(a?-1.:1.)*p[1][i][k*N+j]);
    return b;
}

using Tiny=std::array<std::array<double,2>,2>;
using Leg=std::array<M,2>;
using Source=std::array<Leg,2>;
static Blocks identity(){
    Blocks b{};
    b[0][0]=b[1][1]=ident();
    return b;
}
static Blocks multiply(const Blocks& u,const Blocks& v){
    Blocks z{};
    for(int i=0;i<2;++i) for(int j=0;j<2;++j)
        z[i][j]=combine(mul(u[i][0],v[0][j]),1.,mul(u[i][1],v[1][j]),1.);
    return z;
}
static Blocks adjoint(const Blocks& u){
    Blocks v{};
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)v[j][i]=adj(u[i][j]);
    return v;
}
static Blocks flipped(Blocks u){
    // Global X in the +/- basis. It negates the spin HS field only.
    for(int i=0;i<2;++i)for(auto& row:u[i][1-i])for(auto& z:row)z=-z;
    return u;
}
static void invariant(const Blocks& b, Sample& sample){
    auto p=b;
    std::swap(p[0],p[1]);
    auto d=multiply(adjoint(b),p);
    for(int i=0;i<2;++i)for(int j=0;j<2;++j){
        const double err=norm(combine(d[i][j],1.,ident(),double(i==j?0:-1)));
        sample.metric=std::max(sample.metric,err);
        check(std::isfinite(err) && err<2e-9);
    }
}
struct Noise { M c1,s,c2; };
using Stream=std::vector<Noise>;
struct Fields { Stream left,right,middle; };
static Stream generate(const Model& model, std::mt19937_64& rng,int n){
    std::normal_distribution<double> normal;
    Stream raw(n);
    for(auto& sample:raw){
        for(auto& term:model.terms){
            auto add=[&](M& m){
                const auto z=normal(rng);
                for(int i=0;i<N;++i) for(int j=0;j<N;++j)
                    m[i][j]+=z*term.f[i][j];
            };
            if(term.spin)add(sample.s);
            else { add(sample.c1); add(sample.c2); }
        }
    }
    return raw;
}
static Noise increment(const Stream& stream, int index, int width, double dt){
    Noise r{};
    const double w=std::sqrt(dt/width);
    for(int n=0;n<width;++n){
        const auto& t=stream[index*width+n];
        r.c1=combine(r.c1,1.,t.c1,w*is2);
        r.s =combine(r.s, 1.,t.s, w);
        r.c2=combine(r.c2,1.,t.c2,w*is2);
    }
    return r;
}
static Z trace(const M& m){
    Z v{};
    for(int i=0;i<N;++i)v+=m[i][i];
    return v;
}
static void update_proxy(Tiny& proxy, double r, double hdt){
    // In the x basis the two transverse half steps square to exp(+-h dt)
    // on intensities.  Independent charge half steps are unitary.
    const double keep=(1+r)*.5, flip=(1-r)*.5;
    for(int j=0;j<2;++j){
        auto up=proxy[0][j],down=proxy[1][j];
        proxy[0][j]=keep*std::exp( 2*hdt)*up+flip*down;
        proxy[1][j]=keep*std::exp(-2*hdt)*down+flip*up;
    }
}
static void microstep(Prop& y, Tiny& proxy, const Model& model, const Noise& z, double dt){
    const double c=std::cosh(.5*h*dt), s=std::sinh(.5*h*dt);
    auto a=exponential(z.c1), b=exponential(z.c2), f=exponential(z.s);
    field(y,c,s);
    y[0]=mul(mul(b,mul(f,a)),y[0]);
    y[1]=mul(mul(b,mul(adj(f),a)),y[1]);
    field(y,c,s);
    const auto s2=mul(z.s,z.s);
    const double r=(trace(mul(f,f)).real()
                   +2*(trace(s2).real()-dt*model.mu2)
                   -(2./3)*(dot(s2,s2).real()-dt*dt*model.mu4))/N;
    update_proxy(proxy,r,h*dt);
}
static void controls(Datum& d,int slot,double t,const Blocks& u,const Tiny& proxy){
    // For an arbitrary input the two-block squared norms evolve in expectation
    // by the proxy above (Schur's lemma and S -> -S).  The difference on
    // every independent segment has mean zero, even at finite microstep.
    double w[4]{};
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)
        w[2*i+j]=dot(u[i][j],u[i][j]).real()/N-proxy[i][j];
    double* v=d.z.data()+slot*nctl;
    for(int i=0;i<4;++i)v[i]+=w[i];
    v[4]+=t*w[1]; v[5]+=t*w[2];
    v[6]+=(3*t*t-1)*w[1]; v[7]+=(3*t*t-1)*w[2];
}
using Table=std::vector<Blocks>;
static Table powers(const std::array<Blocks,8>& segments){
    // Table indexed by an eight-bit time-ordered sign word. No resampling.
    Table v(256);
    v[0]=identity();
    for(int i=0;i<8;++i){
        const auto& u=segments[i];
        auto m=flipped(u);
        for(int p=0;p<(1<<i);++p){
            v[p+(1<<i)]=multiply(m,v[p]);
            v[p]=multiply(u,v[p]);
        }
    }
    return v;
}
static Table propagate(const Model& model,const Stream& raw,int runs,int offset,
                       int count,double dt,Sample& out,Datum& d,int slot){
    check(runs%count==0 && raw.size()%runs==0 && offset+8<=count);
    const int stepcount=runs/count;
    std::array<Blocks,8> b{};
    for(int j=0;j<8;++j){
        auto p=start();
        Tiny proxy{};
        proxy[0][0]=proxy[1][1]=1.;
        const int segment=j+offset;
        for(int l=0;l<stepcount;++l)
            microstep(p,proxy,model,increment(raw,segment*stepcount+l,raw.size()/runs,dt),dt);
        b[j]=blocks(p);
        invariant(b[j],out);
        controls(d,slot,2.*(segment+.5)/count-1.,b[j],proxy);
    }
    return powers(b);
}
// GF(2^5), polynomial x^5+x^2+1.  Pair sums of (x,x^3) are unique.
// Global spin reversal is redundant because both insertions are even.
static constexpr int binary_product(int x,int y){
    int z=0;
    for(int i=0;i<5;++i){
        if(y&1)z^=x;
        x<<=1;
        if(x&32)x^=37;
        y>>=1;
    }
    return z;
}
static constexpr int label(int x){
    return x+(binary_product(x,binary_product(x,x))<<5);
}
static constexpr auto words=[]{
    std::array<std::array<int,4>,signs> masks{};
    for(int f=0;f<signs;++f)for(int x=0;x<32;++x){
        int y=f&label(x),q=0;
        while(y){q^=y&1; y>>=1;}
        masks[f][x/8]|=q<<(x%8);
    }
    return masks;
}();
// Methods to apply I and one-particle sigma_z to every boundary orbital.
// R(q) = exp(i q M_z) on a Slater with x-basis columns V is represented by
// cos(q) V + i sin(q) sigma_z V. Five nodes reproduce the insertions exactly.
static Source sources(const Blocks& boundary,const Blocks& middle){
    Source z{};
    for(int op=0;op<2;++op)
        for(int i=0;i<2;++i)
            z[op][i]=combine(mul(middle[i][0],boundary[op][0]),1.,
                             mul(middle[i][1],boundary[1-op][0]),1.);
    return z;
}
static Blocks kernel(const Source& left,const Source& right){
    Blocks k{};
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)
        k[i][j]=combine(mul(adj(left[i][0]),right[j][0]),1.,
                        mul(adj(left[i][1]),right[j][1]),1.);
    return k;
}
struct Node { double c,s,w; };
static const std::array<Node,5> nodes=[]{
    const double b=1/std::sqrt(10.),r=std::sqrt(3.);
    return std::array<Node,5>{{{1.,0.,10*b/3},
        {.5,r*.5,2*b/3},{.5,-r*.5,2*b/3},
        {r*.5,.5,-2*r*b},{r*.5,-.5,-2*r*b}}};
}();
static Z node_det(const Blocks& x,const Node& left,const Node& right){
    M z{};
    const double c=left.c*right.c,d=left.s*right.s;
    const Z q(0.,left.c*right.s),r(0.,-left.s*right.c);
    for(int i=0;i<N;++i)for(int j=0;j<N;++j)
        z[i][j]=c*x[0][0][i][j]+q*x[0][1][i][j]
               +r*x[1][0][i][j]+d*x[1][1][i][j];
    return det(z);
}
static Trio measure(const Blocks& x,Sample& out){
    std::array<Z,4> f{};
    for(int i=0;i<5;++i)for(int j=0;j<5;++j){
        const Z v=node_det(x,nodes[i],nodes[j]);
        if(!i&&!j)f[0]=v;
        if(!i)f[1]+=nodes[j].w*v;
        if(!j)f[2]+=nodes[i].w*v;
        f[3]+=nodes[i].w*nodes[j].w*v;
    }
    for(auto z:f){
        check(std::isfinite(z.real()) && std::abs(z.imag())<2e-8);
        out.imaginary=std::max(out.imaginary,std::abs(z.imag()));
    }
    return {f[0].real(),.5*(f[1]+f[2]).real(),f[3].real()};
}
static void trajectory(const Model& model,const Fields& raw,int g,Sample& sample){
    static_assert(a_transfer==2*theta);
    auto& d=sample.grid[g];
    const int n=L>>g;
    const double dt=a_transfer/n;
    auto left=propagate(model,raw.left,n/2,0,edge_blocks,dt,sample,d,0);
    auto right=propagate(model,raw.right,n/2,0,edge_blocks,dt,sample,d,0);
    for(int k=0;k<times;++k){
        Table one(1,identity()),two(1,identity());
        if(k){
            one=propagate(model,raw.middle,n*k,0,center_blocks,dt,sample,d,k);
            two=propagate(model,raw.middle,n*k,8,center_blocks,dt,sample,d,k);
            for(auto& b:two)b=adjoint(b);
        }
        std::array<long double,nelem> acc{};
        const double weight=std::exp(-model.ec*(2*theta+k*a_transfer)+k*a_transfer*E_star)/signs;
        for(auto& w:words){
            auto l=sources(left[w[0]],two[k?w[2]:0]);
            auto r=sources(right[w[3]],one[k?w[1]:0]);
            auto f=measure(kernel(l,r),sample);
            for(int i=0;i<nelem;++i)acc[i]+=f[i];
            if(!g && !k)sample.denominator_abs+=weight*std::abs(f[0]);
        }
        for(int i=0;i<nelem;++i)d.y[k*nelem+i]=double(acc[i]*weight);
    }
}
static Sample sample(const Model& model,int id){
    std::mt19937_64 gen(master+id);
    // All signs, layers and times use only this one independent tuple.
    Fields raw{generate(model,gen,L/2),generate(model,gen,L/2),generate(model,gen,12*L)};
    Sample result{};
    result.id=id;
    for(int g=0;g<levels;++g)trajectory(model,raw,g,result);
    return result;
}

// Independent permutation determinant for the manufactured contraction tests.
static Z permutation_det(const M& a){
    std::array<int,N> p{0,1,2,3,4};
    Z total=0.;
    do{
        Z term=1.;
        for(int i=0;i<N;++i){
            term*=a[i][p[i]];
            for(int j=0;j<i;++j)if(p[j]>p[i])term=-term;
        }
        total+=term;
    }while(std::next_permutation(p.begin(),p.end()));
    return total;
}
static void test_moments(const Model& model){
    // Complete two-particle interaction identities are checked in Model().
    // Check Wick with independent explicit traces and the spin intensity proxy.
    M square{};
    for(auto& v:model.terms)if(v.spin)square=combine(square,1.,mul(v.f,v.f),1.);
    check(norm(combine(square,1.,ident(),-model.mu2/N))<1e-11);
    double wick=2*trace(mul(square,square)).real();
    for(auto& x:model.terms)if(x.spin)for(auto& y:model.terms)if(y.spin)
        wick+=trace(mul(mul(x.f,y.f),mul(x.f,y.f))).real();
    check(std::abs(model.mu4-wick)<1e-10);
    Noise z{};
    z.s=combine(model.terms[1].f,.013,model.terms[5].f,.025);
    z.c1=combine(model.terms[0].f,.027,model.terms[2].f,-.015);
    z.c2=adj(z.c1);
    auto u=start(),v=start();
    Tiny t{},t2{};
    t[0][0]=t[1][1]=1.; t2=t;
    constexpr double dt=.00025;
    microstep(u,t,model,z,dt);
    auto s2=mul(z.s,z.s);
    const double r=trace(exponential(combine(z.s,2.,{},0.))).real()/N;
    Tiny p{};
    p[0][0]=p[1][1]=1.;
    update_proxy(p,r,h*dt);
    auto b=blocks(u);
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)
        check(std::abs(dot(b[i][j],b[i][j]).real()/N-p[i][j])<1e-12);
    const double r0=r+2*(trace(s2).real()-dt*model.mu2)/N
                   -2*(trace(mul(s2,s2)).real()-dt*dt*model.mu4)/(3*N);
    check(std::abs(t[0][1]-(1-r0)/2)<1e-12);
    z.s=combine(z.s,-1.,{},0.);
    microstep(v,t2,model,z,dt);
    auto neg=flipped(b),actual=blocks(v);
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)
        check(norm(combine(neg[i][j],1.,actual[i][j],-1.))<1e-12);
}
static void test(){
    static_assert(L==64 && edge_blocks==8 && center_blocks==16 && signs==1024);
    std::array<bool,signs> seen{};
    for(int i=0;i<32;++i)for(int j=0;j<i;++j){
        auto index=label(i)^label(j);
        check(index && !seen[index]);
        seen[index]=true;
        int s=0;
        for(const auto& q:words)s+=(((q[i/8]>>(i%8))^(q[j/8]>>(j%8)))&1)?-1:1;
        check(s==0);
    }
    for(int m=-N;m<=N;m+=2){
        Z p=0.;
        for(auto w:nodes)p+=w.w*std::pow(Z(w.c,w.s),m);
        check(std::abs(p-double(m*m-N)/(2*std::sqrt(10.)))<1e-13);
    }
    Model model;
    test_moments(model);
    // Synthetic, generic fields exercise noncommuting time order and both insertions.
    std::array<Blocks,8> segments{};
    for(int i=0;i<8;++i){
        auto v=start();
        auto& f=model.terms[2*i].f;
        auto& g=model.terms[2*i+1].f;
        auto r=exponential(combine(f,.08,g,.13));
        auto s=exponential(combine(f,.08,g,-.13));
        v[0]=mul(r,v[0]); v[1]=mul(s,v[1]);
        field(v,std::cosh(.02),std::sinh(.02));
        segments[i]=blocks(v);
    }
    auto table=powers(segments);
    constexpr int mask=185;
    auto p=identity();
    for(int i=0;i<8;++i)p=multiply((mask>>i)&1?flipped(segments[i]):segments[i],p);
    for(int i=0;i<2;++i)for(int j=0;j<2;++j)
        check(norm(combine(p[i][j],1.,table[mask][i][j],-1.))<1e-12);
    Sample synthetic{};
    invariant(p,synthetic);
    auto k=kernel(sources(table[58],adjoint(table[41])),sources(table[54],p));
    auto f=measure(k,synthetic);
    std::array<Z,4> independent{};
    // Instead of five phase nodes, apply O1 directly in the z-spin
    // decomposition, summing the 2^5 row and 2^5 column choices.
    for(int l=0;l<(1<<N);++l)for(int r=0;r<(1<<N);++r){
        M a{};
        int ml=0,mr=0;
        for(int i=0;i<N;++i){
            ml+=1-2*((l>>i)&1); mr+=1-2*((r>>i)&1);
            for(int j=0;j<N;++j){
                double sl=1-2*((l>>i)&1),sr=1-2*((r>>j)&1);
                a[i][j]=.25*(k[0][0][i][j]+sl*k[1][0][i][j]+sr*k[0][1][i][j]
                              +sl*sr*k[1][1][i][j]);
            }
        }
        auto w=permutation_det(a);
        double x=double(ml*ml-N)/(2*std::sqrt(10.)),y=double(mr*mr-N)/(2*std::sqrt(10.));
        independent[0]+=w; independent[1]+=y*w;
        independent[2]+=x*w; independent[3]+=x*y*w;
    }
    check(std::abs(f[0]-independent[0])<1e-11);
    check(std::abs(f[1]-.5*(independent[1]+independent[2]))<1e-11);
    check(std::abs(f[2]-independent[3])<1e-11);
    // Free interaction: complete production propagation, insertions, all masks,
    // time pairing and layer indexing. No interacting production draws.
    model.terms.clear();
    model.ec=model.mu2=model.mu4=0.;
    const auto free=sample(model,0);
    for(auto& d:free.grid){
        const double norm0=std::exp(2*N*h*theta);
        for(int k=0;k<times;++k){
            check(std::abs(d.y[3*k]-norm0*std::exp(N*h*k*a_transfer))<2e-9);
            check(std::abs(d.y[3*k+1])<2e-9);
            check(std::abs(d.y[3*k+2]-norm0*std::exp((N-4)*h*k*a_transfer))<2e-9);
        }
        for(double z:d.z)check(std::abs(z)<2e-10);
    }
}
static int run(int argc,char** argv){
    if(argc==2 && std::string(argv[1])=="--test"){test(); return 0;}
    check(argc==5);
    const int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),cores=std::stoi(argv[3]);
    check(0<=lo && lo<hi && hi<=paths && cores>0);
    Model model;
    std::vector<Sample> result(hi-lo);
    std::vector<int> status(hi-lo);
    auto tick=std::chrono::steady_clock::now();
    omp_set_dynamic(0);
    #pragma omp parallel num_threads(cores)
    {
        const bool requested=omp_get_num_threads()==cores;
        #pragma omp for schedule(dynamic,1)
        for(int i=lo;i<hi;++i){
            try{ check(requested); result[i-lo]=sample(model,i); }
            catch(...){status[i-lo]=1;}
        }
    }
    double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-tick).count();
    std::ofstream out(argv[4]);
    out<<std::setprecision(17);
    for(int i=lo;i<hi;++i){
        auto& s=result[i-lo];
        if(status[i-lo]){out<<i<<"\tERROR\n"; continue;}
        out<<s.id;
        for(const auto &d:s.grid){
            for(auto x:d.y)out<<'\t'<<x;
            for(auto x:d.z)out<<'\t'<<x;
        }
        out<<'\t'<<s.metric<<'\t'<<s.imaginary<<'\t'<<s.denominator_abs<<'\n';
    }
    out.close();check(bool(out));
    std::ofstream timing(std::string(argv[4])+".time");
    timing<<std::setprecision(12)<<wall<<'\n';
    timing.close();check(bool(timing));
    return std::accumulate(status.begin(),status.end(),0)?3:0;
}
int main(int argc,char** argv){
    try{return run(argc,argv);}
    catch(...){return 2;}
}
