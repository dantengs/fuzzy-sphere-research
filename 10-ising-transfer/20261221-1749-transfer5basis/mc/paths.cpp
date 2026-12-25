// N=5 short-time transfer matrices only. No Fock basis, K or path projector.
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
constexpr int N=5, paths=8192, L=32, pairs=N*(N-1)/2;
constexpr uint64_t master=0xd892e3a7c15b4000ULL;
constexpr std::array<double,3> times={.008,.020,.032};
#include "tensors.hpp"
constexpr int P=4, T=P*(P+1)/2;
using Trio=std::array<double,3>;
using Upper=std::array<double,T>; // column major upper triangle of (D,D2,D4,Bperp)
using Series=std::array<std::array<Upper,3>,3>; // 32,16,8; time; entry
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
    double ec=0;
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
using Amplitudes=std::array<std::array<Z,P>,P>;
using Slots=std::array<int,N>;
struct Slater {
    Slots slot{0,1,2,3,4}; // keep column order, even for off-site substitutions
    std::array<double,P> weight{};
};
static auto trials(){
    std::vector<Slater> orbit;
    Slater d;
    d.weight[0]=1;
    orbit.push_back(d);
    for(auto hole:splits)for(auto part:splits){
        if(hole.i+hole.j!=part.i+part.j) continue;
        Slater a;
        a.slot[hole.i]=N+part.i;
        a.slot[hole.j]=N+part.j;
        const double id=(hole.i==part.i);
        // The normalized unordered wedge has amplitude sqrt(2)*CG.
        const double p3=2*projector(part.i,part.j,hole.i,hole.j,true);
        const double p1=id-p3;
        a.weight[1]=id/std::sqrt(10.);
        a.weight[3]=(std::sqrt(7./3.)*p1-std::sqrt(3./7.)*p3)/std::sqrt(10.);
        orbit.push_back(a);
    }
    for(int anchor=0;anchor<N;++anchor){
        Slater a;
        for(int i=0;i<N;++i)if(i!=anchor)a.slot[i]+=N;
        a.weight[2]=1/std::sqrt(5.);
        orbit.push_back(a);
    }
    check(orbit.size()==22);
    for(int i=0;i<P;++i)for(int j=0;j<P;++j){
        double gram=0.;
        for(auto &a:orbit)gram+=a.weight[i]*a.weight[j];
        check(std::abs(gram-(i==j))<1e-13);
    }
    return orbit;
}
static Amplitudes coeff(const Blocks &b){
    static const auto orbit=trials();
    Amplitudes f{};
    for(auto &r:orbit)for(auto &c:orbit){
        M a{};
        for(int i=0;i<N;++i)for(int j=0;j<N;++j){
            int x=r.slot[i], y=c.slot[j];
            a[i][j]=b[x/N][y/N][x%N][y%N];
        }
        auto z=det(a);
        for(int i=0;i<P;++i)if(r.weight[i]!=0.)
        for(int j=0;j<P;++j)if(c.weight[j]!=0.)f[i][j]+=r.weight[i]*c.weight[j]*z;
    }
    return f;
}
struct Stability {double metric=0,imag=0;};
static Upper measure(const Prop& y,double scalar,Stability& worst){
    // The traceless rotations and transverse factors preserve J=diag(I,-I)
    // in the up/down basis. In the input +/- basis J swaps the two blocks.
    for(int i=0;i<2*N;++i)for(int j=i;j<2*N;++j){
        Z d=0.;
        for(int k=0;k<N;++k)
            d+=std::conj(y[0][k][i])*y[0][k][j]-std::conj(y[1][k][i])*y[1][k][j];
        double r=std::abs(d-double(j==i+N));
        check(r<1e-10);
        worst.metric=std::max(worst.metric,r);
    }
    auto f=coeff(blocks(y));
    for(auto &row:f)for(auto v:row){
        check(std::isfinite(v.real()) && std::abs(v.imag())<1e-10);
        worst.imag=std::max(worst.imag,std::abs(v.imag()));
    }
    Upper out{};
    int q=0;
    for(int j=0;j<P;++j)for(int i=0;i<=j;++i)
        out[q++]=.5*scalar*(f[i][j]+f[j][i]).real();
    return out;
}
static double frob(const Upper& v,int p){
    double ss=0.;
    int q=0;
    for(int j=0;j<p;++j)for(int i=0;i<=j;++i){
        double x=v[q++];
        ss+=(i==j?1.:2.)*x*x;
    }
    return std::sqrt(ss);
}
struct Sample {
    int id,draws;
    double omega;
    std::array<double,N-1> z;
    Series f;
    std::array<Trio,2> sign_ref;
    Stability worst;
};
static Sample sample(const Model& model,int id){
    std::mt19937_64 rng(master+id);
    std::normal_distribution<double> normal;
    std::uniform_real_distribution<double> uniform;
    int draws=0;
    Stability worst;
    for(;;){
        Sample s{};
        s.id=id; s.draws=++draws;
        std::array<std::array<M,2>,L> v{};
        for(auto& term:model.terms){
            double sum=0.;
            for(auto &pair:v){
                double z=normal(rng);
                sum+=z;
                auto &mat=pair[term.spin];
                for(int i=0;i<N;++i) for(int j=0;j<N;++j) mat[i][j]+=z*term.f[i][j];
            }
            if(term.spin) s.z[term.rank-1]+=(sum*sum/L-1.)/std::sqrt(2.*(2*term.rank+1));
        }
        double u=uniform(rng);
        bool reject=false;
        for(int k=0;k<3;++k){
            const int steps=L>>k;
            for(int t=0;t<3;++t){
                const double dt=times[t]/steps, root=std::sqrt(dt);
                double c=std::cosh(h*.5*dt), sh=std::sinh(h*.5*dt);
                Prop right=start(),anti=start();
                for(int l=0;l<steps;++l){
                    field(right,c,sh);field(anti,c,sh);
                    const auto &a=v[l][0], &b=v[l][1];
                    M up=exponential(combine(a,root,b,root));
                    M dn=exponential(combine(a,root,b,-root));
                    right[0]=mul(up,right[0]); right[1]=mul(dn,right[1]);
                    // All Gaussian fields negated jointly, same time order.
                    anti[0]=mul(adj(up),anti[0]); anti[1]=mul(adj(dn),anti[1]);
                    field(right,c,sh);field(anti,c,sh);
                }
                double scalar=std::exp(-times[t]*model.ec);
                auto a=measure(right,scalar,worst), b=measure(anti,scalar,worst);
                for(int p=2;p<=P;++p){
                    double bound=std::sqrt(double(p))*std::exp((N*h-model.ec)*times[t]);
                    check(frob(a,p)<=bound*(1+1e-10) && frob(b,p)<=bound*(1+1e-10));
                }
                if(!k){s.sign_ref[0][t]=a[0];s.sign_ref[1][t]=b[0];}
                for(int j=0;j<T;++j)s.f[k][t][j]=.5*(a[j]+b[j]);
            }
            if(!k){
                s.omega=1.;
                for(int t=0;t<3;++t)
                    s.omega+=frob(s.f[k][t],2)/(3.*std::sqrt(2.)*std::exp((N*h-model.ec)*times[t]));
                check(s.omega>=1. && s.omega<=2.+1e-12);
                if(2*u>s.omega){ reject=true; break; }
            }
            if(k<2) for(int i=0;i<steps/2;++i)for(int f=0;f<2;++f)
                v[i][f]=combine(v[2*i][f],is2,v[2*i+1][f],is2);
        }
        if(!reject){s.worst=worst;return s;}
    }
}
// A second, independent determinant formula for the synthetic Fourier test.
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
// Independent Bperp check: build J^2 by raising normalized unordered
// wedges, and use sorted Slaters with explicit fermionic reordering signs.
static auto test_column(){
    double up[pairs][pairs]{};
    for(int j=0;j<pairs;++j)for(int i=0;i<pairs;++i){
        const auto a=splits[j], b=splits[i];
        if(b.i==a.i+1 && b.j==a.j)up[i][j]=std::sqrt(double((a.i+1)*(4-a.i)));
        if(b.i==a.i && b.j==a.j+1)up[i][j]=std::sqrt(double((a.j+1)*(4-a.j)));
    }
    auto orbit=trials();
    for(auto &a:orbit)a.weight[3]=0;
    int q=1;
    for(int i=0;i<pairs;++i)for(int j=0;j<pairs;++j){
        auto a=splits[i], b=splits[j];
        int m=a.i+a.j-4;
        double j2=m*(m+1)*(i==j);
        for(int k=0;k<pairs;++k)j2+=up[k][i]*up[k][j];
        double p3=(j2-2*(i==j))/10;
        check(std::abs(p3-2*projector(a.i,a.j,b.i,b.j,true))<1e-13);
        if(a.i+a.j!=b.i+b.j)continue;
        auto &v=orbit[q++];
        v.slot={a.k,a.l,a.m,N+b.i,N+b.j};
        double sign=((4-a.i)+(4-a.j)-1)%2?-1.:1.;
        v.weight[1]=sign*(i==j)/std::sqrt(10.);
        v.weight[3]=sign*(7*(i==j)-10*p3)/std::sqrt(210.);
    }
    check(q==17);
    return orbit;
}
static void test(){
    Model model;
    auto y=start();
    Stability worst;
    field(y,std::cosh(h*.032),std::sinh(h*.032));
    auto f=measure(y,1.,worst);
    int q=0;
    const int flips[P]={0,2,4,2};
    for(int j=0;j<P;++j)for(int i=0;i<=j;++i){
        double expected=(i==j?std::exp((N-2*flips[i])*h*.032):0.);
        check(std::abs(f[q++]-expected)<1e-12);
    }
    auto orbit=test_column();
    for(auto& term:model.terms){
        auto e=exponential(term.f);
        check(norm(combine(mul(e,adj(e)),1.,ident(),-1.))<1e-12);
        field(y,std::cosh(.001),std::sinh(.001));
        y[0]=mul(e,y[0]);
        y[1]=mul(term.spin?adj(e):e,y[1]);
    }
    measure(y,1.,worst);
    // Synthetic dense and singular kernels vs. independent Fourier extraction.
    std::mt19937_64 rng(1234);
    std::normal_distribution<double> g;
    for(int k=0;k<5;++k){
        Blocks b{};
        for(auto &row:b)for(auto &a:row)for(auto &x:a)for(auto &z:x)z={g(rng),g(rng)};
        if(!k)b[0][0]={};
        if(k==1)b[0][0][0]=b[0][0][1];
        if(k==2)b[0][0][1]=b[0][0][0]=b[0][0][2];
        auto c=coeff(b);
        Amplitudes d{};
        constexpr int n=N+1;
        for(int i=0;i<n;++i)for(int j=0;j<n;++j){
            Z x=std::polar(1.,2*std::acos(-1.)*i/n), y=std::polar(1.,2*std::acos(-1.)*j/n);
            M a=combine(combine(b[0][0],1.,b[0][1],y),1.,combine(b[1][0],x,b[1][1],x*y),1.);
            Z z=permutation_det(a);
            auto powers=[](Z z){
                return std::array<Z,3>{1.,std::conj(z*z)/std::sqrt(10.),std::conj(z*z*z*z)/std::sqrt(5.)};
            };
            auto l=powers(x),r=powers(y);
            for(int u=0;u<3;++u)for(int v=0;v<3;++v)
                d[u][v]+=z*l[u]*r[v]/double(n*n);
        }
        for(auto &r:orbit)for(auto &s:orbit){
            if(r.weight[3]==0. && s.weight[3]==0.)continue;
            M a{};
            for(int i=0;i<N;++i)for(int j=0;j<N;++j){
                int x=r.slot[i],y=s.slot[j];
                a[i][j]=b[x/N][y/N][x%N][y%N];
            }
            auto z=permutation_det(a);
            for(int i=0;i<P;++i)for(int j=0;j<P;++j)
                if(i==3 || j==3)d[i][j]+=r.weight[i]*s.weight[j]*z;
        }
        for(int i=0;i<P;++i)for(int j=0;j<P;++j)check(std::abs(d[i][j]-c[i][j])<1e-10);
    }
}
int main(int argc,char** argv){
    if(argc==2 && std::string(argv[1])=="--test"){ test(); return 0; }
    check(argc==5);
    const int lo=std::stoi(argv[1]),hi=std::stoi(argv[2]),cores=std::stoi(argv[3]);
    check(0<=lo && lo<hi && hi<=paths);
    Model model;
    std::vector<Sample> result(hi-lo);
    auto tick=std::chrono::steady_clock::now();
    #pragma omp parallel
    {
        check(omp_get_num_threads()==cores);
        #pragma omp for schedule(dynamic,1)
        for(int i=lo;i<hi;++i)result[i-lo]=sample(model,i);
    }
    double wall=std::chrono::duration<double>(std::chrono::steady_clock::now()-tick).count();
    std::ofstream out(argv[4]);
    out<<std::setprecision(17);
    for(const auto &s:result){
        out<<s.id<<' '<<s.draws<<' '<<s.omega;
        for(double z:s.z)out<<' '<<z;
        for(auto &m:s.f)for(auto &row:m) for(double x:row)out<<' '<<x;
        for(auto &p:s.sign_ref)for(double x:p)out<<' '<<x;
        out<<' '<<s.worst.metric<<' '<<s.worst.imag<<'\n';
    }
    out.close();check(bool(out));
    std::ofstream timing(std::string(argv[4])+".time");
    timing<<std::setprecision(12)<<wall<<'\n';
    timing.close();check(bool(timing));
}
