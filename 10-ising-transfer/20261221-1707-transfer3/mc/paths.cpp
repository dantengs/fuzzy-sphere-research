// N=3 short-time transfer matrices only. No Fock basis, K or path projector.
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
constexpr int N=3, paths=8192, L=32;
constexpr uint64_t master=0x79f8a51c0d2e4300ULL;
constexpr std::array<double,3> times={.008,.020,.032};
#include "tensors.hpp"
using Trio=std::array<double,3>; // 00, 02 (symmetrized), 22
using Series=std::array<std::array<Trio,3>,3>; // 32,16,8; time; element
struct Term { M f; int spin,rank; };
struct Model {
    std::vector<Term> terms;
    double ec=0;
    Model(){
        auto axes=harmonics();
        Trio p{}, u{}, b{};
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
            check(a>=0 && b[l]>=0);
            ec-=.5*(2*l+1)*(a+b[l]);
            if(!l)ec+=.5*N*a;
            for(auto &f:axes[l]) for(int s=0;s<2;++s){
                double g=s?b[l]:a;
                if(g==0 || !l)continue;
                terms.push_back({combine(f,std::sqrt(g),{},0.),s,l});
            }
        }
        check(b[0]==0 && terms.size()==16);
        // Independent two-particle check. For j=1, J=2 is symmetric
        // traceless and J=1 is antisymmetric. Check every ordered entry.
        for(int a=0;a<N;++a) for(int b1=0;b1<N;++b1)
        for(int i=0;i<N;++i) for(int j=0;j<N;++j){
            Z opposite=0., same=0.;
            for(int l=0;l<N;++l) for(auto &f:axes[l]){
                Z val=f[a][i]*f[b1][j];
                opposite+=u[l]*val;
                same+=(u[l]+2*b[l])*val;
            }
            double d=(a==i && b1==j), x=(a==j && b1==i);
            double j0=(a+b1==2 && i+j==2)?(((a+i)&1)?-1.:1.)/3.:0.;
            double j2=.5*(d+x)-j0;
            check(std::abs(opposite-v0*j2-v1*.5*(d-x))<1e-11);
            check(std::abs(same-alpha*j2)<1e-11);
        }
    }
};
static M exponential(M a){
    // exp(i*a) for Hermitian a; scaling/squaring and bounded Taylor tail.
    double n=norm(a);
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
static Z det(const M &a){
    return a[0][0]*(a[1][1]*a[2][2]-a[1][2]*a[2][1])
          -a[0][1]*(a[1][0]*a[2][2]-a[1][2]*a[2][0])
          +a[0][2]*(a[1][0]*a[2][1]-a[1][1]*a[2][0]);
}
using Blocks=std::array<std::array<M,2>,2>;
static Blocks blocks(const Prop &p){
    Blocks b{};
    for(int a=0;a<2;++a) for(int k=0;k<2;++k)
    for(int i=0;i<N;++i) for(int j=0;j<N;++j)
        b[a][k][i][j]=is2*(p[0][i][k*N+j]+(a?-1.:1.)*p[1][i][k*N+j]);
    return b;
}
using Mat2=std::array<std::array<Z,2>,2>;
static Mat2 coeff(const Blocks &b){
    // Multilinearity in the rows and columns of det(A+xB+yC+xyD).
    // Four masks only at N=3; safe even on singular Slater overlaps.
    Mat2 f{};
    for(int r:{0,3,5,6}) for(int c:{0,3,5,6}){
        M a{};
        for(int i=0;i<3;++i)for(int j=0;j<3;++j)
            a[i][j]=b[(r>>i)&1][(c>>j)&1][i][j];
        f[r!=0][c!=0]+=det(a);
    }
    f[0][1]/=std::sqrt(3.); f[1][0]/=std::sqrt(3.); f[1][1]/=3.;
    return f;
}
static Trio measure(const Prop& y,double scalar){
    auto f=coeff(blocks(y));
    for(auto &row:f)for(auto v:row)check(std::isfinite(v.real()) && std::abs(v.imag())<1e-10);
    return {scalar*f[0][0].real(),.5*scalar*(f[1][0]+f[0][1]).real(),scalar*f[1][1].real()};
}
static double frob(const Trio& a){return std::sqrt(a[0]*a[0]+2*a[1]*a[1]+a[2]*a[2]);}
struct Sample {
    int id,draws;
    double omega;
    std::array<double,2> z;
    Series f;
    std::array<Trio,2> sign_ref;
};
static Sample sample(const Model& model,int id){
    std::mt19937_64 rng(master+id);
    std::normal_distribution<double> normal;
    std::uniform_real_distribution<double> uniform;
    int draws=0;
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
                auto a=measure(right,scalar), b=measure(anti,scalar);
                if(!k){s.sign_ref[0][t]=a[0];s.sign_ref[1][t]=b[0];}
                for(int j=0;j<3;++j)s.f[k][t][j]=.5*(a[j]+b[j]);
            }
            if(!k){
                s.omega=1.;
                for(int t=0;t<3;++t)
                    s.omega+=frob(s.f[k][t])/(3.*std::sqrt(2.)*std::exp((N*h-model.ec)*times[t]));
                check(s.omega>=1. && s.omega<=2.+1e-12);
                if(2*u>s.omega){ reject=true; break; }
            }
            if(k<2) for(int i=0;i<steps/2;++i)for(int f=0;f<2;++f)
                v[i][f]=combine(v[2*i][f],is2,v[2*i+1][f],is2);
        }
        if(!reject)return s;
    }
}
static void test(){
    Model model;
    auto y=start();
    field(y,std::cosh(h*.032),std::sinh(h*.032));
    auto f=measure(y,1.);
    check(std::abs(f[0]-std::exp(3*h*.032))<1e-12 && std::abs(f[1])<1e-12 &&
          std::abs(f[2]-std::exp(-h*.032))<1e-12);
    for(auto& term:model.terms){
        auto e=exponential(term.f);
        check(norm(combine(mul(e,adj(e)),1.,ident(),-1.))<1e-12);
    }
    // Synthetic dense and singular kernels vs. independent Fourier extraction.
    std::mt19937_64 rng(1234);
    std::normal_distribution<double> g;
    for(int k=0;k<5;++k){
        Blocks b{};
        for(auto &row:b)for(auto &a:row)for(auto &x:a)for(auto &z:x)z={g(rng),g(rng)};
        if(!k)b[0][0]={};
        auto c=coeff(b);
        Mat2 d{};
        for(int i=0;i<4;++i)for(int j=0;j<4;++j){
            Z x=std::polar(1.,std::acos(-1.)*i/2), y=std::polar(1.,std::acos(-1.)*j/2);
            M a=combine(combine(b[0][0],1.,b[0][1],y),1.,combine(b[1][0],x,b[1][1],x*y),1.);
            for(int l=0;l<2;++l)for(int m=0;m<2;++m)
                d[l][m]+=det(a)*(l?std::conj(x*x)/std::sqrt(3.):1.)*(m?std::conj(y*y)/std::sqrt(3.):1.)/16.;
        }
        for(int l=0;l<2;++l)for(int m=0;m<2;++m)check(std::abs(d[l][m]-c[l][m])<1e-11);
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
        out<<s.id<<' '<<s.draws<<' '<<s.omega<<' '<<s.z[0]<<' '<<s.z[1];
        for(auto &m:s.f)for(auto &row:m) for(double x:row)out<<' '<<x;
        for(auto &p:s.sign_ref)for(double x:p)out<<' '<<x;
        out<<'\n';
    }
    out.close();check(bool(out));
    std::ofstream timing(std::string(argv[4])+".time");
    timing<<std::setprecision(12)<<wall<<'\n';
    timing.close();check(bool(timing));
}
