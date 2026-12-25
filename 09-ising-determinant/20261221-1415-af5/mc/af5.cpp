// One-particle auxiliary-field simulation. All orbital indices ascend from m=-2.
// The two flavor blocks are up,down. Columns are the five + then five - inputs.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>
#include <sys/resource.h>

namespace {
using Z = std::complex<double>;
template<int K> using Mat = std::array<std::array<Z,K>,5>;
using M = Mat<5>;
using Prop = std::array<Mat<10>,2>;
using Tensor = std::array<Z,625>;
constexpr int N=5, paths=32768, levels=2, nt=2, fine_steps=48;
constexpr uint64_t seed = 0x8bf9d413a7210080ULL;
constexpr double dt=1./240, h=3.16, v0=9.5, v1=2.;
const double is2=1/std::sqrt(2.);
void check(bool x) { if(!x) throw std::runtime_error("failed invariant"); }
M ident() {
    M r{};
    for(int i=0;i<N;++i) r[i][i]=1.;
    return r;
}
template<std::size_t K>
auto mul(const M& x, const std::array<std::array<Z,K>,N>& y) {
    std::array<std::array<Z,K>,N> r{};
    for(int i=0;i<N;++i) for(int k=0;k<N;++k) {
        Z a=x[i][k];
        if(a==Z{}) continue;
        for(std::size_t j=0;j<K;++j) r[i][j]+=a*y[k][j];
    }
    return r;
}
M adj(const M& a) {
    M r{};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) r[i][j]=std::conj(a[j][i]);
    return r;
}
M combine(const M& x,Z a,const M& y,Z b) {
    M r{};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) r[i][j]=a*x[i][j]+b*y[i][j];
    return r;
}
Z dot(const M& a,const M& b) {
    Z r{};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) r+=std::conj(a[i][j])*b[i][j];
    return r;
}
double norm(const M& a) { return std::sqrt(dot(a,a).real()); }

// T_ll proportional to L_+^l. Lower by the commutator and use Hermitian axes.
auto harmonics() {
    std::array<std::vector<M>,N> out;
    M lp{}, t=ident();
    for(int i=0;i<4;++i) lp[i+1][i]=std::sqrt(double((i+1)*(4-i)));
    auto lm=adj(lp);
    std::vector<M> all;
    for(int l=0;l<N;++l) {
        auto u=combine(t,1/norm(t),{},0.);
        for(int m=l;m>0;--m) {
            out[l].push_back(combine(u,is2,adj(u),is2));
            out[l].push_back(combine(u,Z(0,-is2),adj(u),Z(0,is2)));
            double d=1/std::sqrt(double((l+m)*(l-m+1)));
            u=combine(mul(lm,u),d,mul(u,lm),-d);
        }
        out[l].push_back(u);
        for(auto& f:out[l]) {
            check(norm(combine(f,1.,adj(f),-1.))<1e-12);
            check(std::abs(dot(f,f)-1.)<1e-12);
            for(auto& g:all) check(std::abs(dot(g,f))<1e-12);
            all.push_back(f);
        }
        t=mul(lp,t);
    }
    return out;
}
int id(int a,int b,int i,int j) {return ((5*a+b)*5+i)*5+j;}
double pair_y(int i,int j, bool odd) {
    constexpr double c[5]={1,4,6,4,1};
    return std::sqrt(c[i]*c[j])*(odd ? i-j : 1);
}
double pair_norm2(int s,bool odd) {
    double n=0;
    for(int i=std::max(0,s-4);i<=std::min(4,s);++i) {
        double p=pair_y(i,s-i,odd);
        n+=p*p;
    }
    return n;
}
// Matrix exponential for small anti-Hermitian arguments only, tabulated once.
M rotation(const M& f,double x) {
    check(std::abs(x)<1.5);
    M r=ident();
    for(int k=28;k>=1;--k) r=combine(ident(),1.,mul(f,r),Z(0,x/k));
    check(norm(combine(mul(adj(r),r),1.,ident(),-1.))<1e-12);
    return r;
}
struct Channel {
    bool spin;
    // q=-6,...,6 in that order. dt_coarse=2 dt, x_coarse=(x0+x1)/sqrt(2).
    std::array<M,13> rot;
};
struct Model {
    std::vector<Channel> fields;
    double scalar=0;
    Model() {
        Tensor target{}, opposite{}, same{};
        for(int s=0;s<=8;++s) for(bool odd:{false,true}) {
            double n=pair_norm2(s,odd);
            if(n==0) continue;
            int lo=std::max(0,s-4), hi=std::min(4,s);
            for(int a=lo;a<=hi;++a) for(int i=lo;i<=hi;++i)
                target[id(a,s-a,i,s-i)]+=(odd?v1:v0)*pair_y(a,s-a,odd)*pair_y(i,s-i,odd)/n;
        }
        auto F=harmonics();
        // Fix b4=1/10, b0=b3=0. Solving same-flavor J=1,3 cancellation
        // gives b1=119/80, b2=691/400. Verify all orbital components below.
        const double b[N]={0,119./80,691./400,0,1./10};
        for(int l=0;l<N;++l) {
            Tensor t{};
            for(auto& f:F[l]) for(int a=0;a<N;++a) for(int d=0;d<N;++d)
                for(int i=0;i<N;++i) for(int j=0;j<N;++j)
                    t[id(a,d,i,j)]+=f[a][i]*f[d][j];
            Z u{};
            for(int k=0;k<625;++k) u+=std::conj(t[k])*target[k];
            check(std::abs(u.imag())<1e-12);
            double a=u.real()/(2*l+1)+b[l];
            check(a>=0 && b[l]>=0);
            for(int k=0;k<625;++k) {
                opposite[k]+=(a-b[l])*t[k];
                same[k]+=(a+b[l])*t[k];
            }
            // Subtract one-body contractions and integrate C(I/sqrt5)^2=5.
            scalar-=.5*(2*l+1)*(a+b[l]);
            if(l==0) { scalar+=.5*N*a; continue; }
            for(auto& f:F[l]) for(bool spin:{false,true}) {
                double w=spin? b[l] : a;
                if(w==0) continue;
                Channel field{};
                field.spin=spin;
                for(int q=-6;q<=6;++q) field.rot[q+6]=rotation(f,q*std::sqrt(dt*w));
                fields.push_back(field);
            }
        }
        for(int k=0;k<625;++k) {
            int swapped=k/25*25+k%5*5+k%25/5;
            check(std::abs(opposite[k]-target[k])<2e-12);
            check(std::abs(same[k]-same[swapped])<2e-12);
        }
        check(std::abs(scalar)<2e-12 && fields.size()==41);
    }
};
Prop initial() {
    Prop p{};
    for(int i=0;i<N;++i) {
        p[0][i][i]=p[1][i][i]=p[0][i][i+N]=is2;
        p[1][i][i+N]=-is2;
    }
    return p;
}
void transverse(Prop& p,double d) {
    double c=std::cosh(h*d),s=std::sinh(h*d);
    for(int i=0;i<N;++i) for(int j=0;j<10;++j) {
        Z u=p[0][i][j], v=p[1][i][j];
        p[0][i][j]=c*u+s*v;
        p[1][i][j]=s*u+c*v;
    }
}
using Draw=std::array<int,41>;
void step(Prop& p,const Model& m,const Draw& draw,bool reversed,double d) {
    transverse(p,d/2);
    for(int i=0;i<int(draw.size());++i) {
        int k=reversed ? int(draw.size())-1-i : i;
        int q=draw[k];
        if(q==0) continue;
        const auto& f=m.fields[k];
        p[0]=mul(f.rot[6+q],p[0]);
        p[1]=mul(f.rot[6+(f.spin?-q:q)],p[1]);
    }
    transverse(p,d/2);
}

// A row for each measured Slater minor. Start from the five + rows, replace
// holes in ascending order by - rows in ascending particle order. This fixes
// signs including off-diagonal pair transfers. Coefficients in D,J1,J3,D4.
struct Minor {
    std::array<int,5> rows{0,1,2,3,4};
    std::array<double,4> w{};
};
auto minors() {
    std::vector<Minor> list;
    Minor d;
    d.w[0]=1.;
    list.push_back(d);
    for(int i=0;i<N;++i) for(int j=i+1;j<N;++j)
        for(int a=0;a<N;++a) for(int b=a+1;b<N;++b) {
            if(i+j!=a+b) continue;
            Minor q;
            q.rows[i]=a+N; q.rows[j]=b+N;
            double P3=2*pair_y(i,j,true)*pair_y(a,b,true)/pair_norm2(i+j,true);
            q.w[1]=((i==a&&j==b)-P3)/std::sqrt(3.);
            q.w[2]=P3/std::sqrt(7.);
            list.push_back(q);
        }
    for(int i=0;i<N;++i) {
        Minor q;
        for(int j=0;j<N;++j) if(j!=i) q.rows[j]+=N;
        q.w[3]=1/std::sqrt(5.);
        list.push_back(q);
    }
    check(list.size()==22);
    for(int i=0;i<4;++i) for(int j=0;j<4;++j) {
        double dot=0;
        for(const auto& q:list) dot+=q.w[i]*q.w[j];
        check(std::abs(dot-(i==j))<1e-12);
    }
    return list;
}
using Endpoint=std::array<Z,8>;  // row-major [invariant,trial]
Endpoint measure(const Prop& p,const std::vector<Minor>& list,double scale) {
    Prop x=p;
    for(int i=0;i<N;++i) for(int j=0;j<10;++j) {
        x[0][i][j]=is2*(p[0][i][j]+p[1][i][j]);
        x[1][i][j]=is2*(p[0][i][j]-p[1][i][j]);
    }
    Endpoint y{};
    for(const auto& q:list) {
        // det(R_+ + z R_-) mod z^3 via Laplace expansion over column subsets.
        // No inverse, rank cutoff, or division by a sampled determinant.
        std::array<std::array<Z,3>,32> t{};
        t[0][0]=1.;
        for(int mask=0;mask<31;++mask) {
            int r=q.rows[__builtin_popcount(mask)];
            const auto& row=x[r/N][r%N];
            for(int j=0;j<N;++j) if(!(mask&(1<<j))) {
                auto& out=t[mask|(1<<j)];
                double sign=__builtin_parity(mask>>(j+1))?-1.:1.;
                Z a=row[j]*sign,b=row[j+N]*sign;
                out[0]+=a*t[mask][0];
                out[1]+=a*t[mask][1]+b*t[mask][0];
                out[2]+=a*t[mask][2]+b*t[mask][1];
            }
        }
        for(int i=0;i<4;++i) {
            y[2*i]+=scale*q.w[i]*t[31][0];
            y[2*i+1]+=scale*q.w[i]*t[31][2]/std::sqrt(10.);
        }
    }
    return y;
}

// Integer quadrature, probabilities (1,9,45,70,45,9,1)/180 at -3,...,3.
// Both x and (x0+x1)/sqrt(2) match the Gaussian through degree 7.
int quantile(int u) {
    if(u<55) return -(1+(u<10)+(u<1));
    if(u<125) return 0;
    return 1+(u>=170)+(u>=179);
}
using Record=std::array<std::array<Endpoint,levels>,nt>;
Record simulate(int id,const Model& model,const std::vector<Minor>& list) {
    std::mt19937_64 gen(seed+id);
    std::uniform_int_distribution<int> uniform(0,179);
    Prop fine=initial(),coarse=fine;
    Record result{};
    for(int k=0;k<fine_steps;k+=2) {
        Draw a{},b{},c{};
        for(int j=0;j<int(a.size());++j) {
            a[j]=quantile(uniform(gen));
            b[j]=quantile(uniform(gen));
            c[j]=a[j]+b[j];
        }
        bool rev=gen()&1;
        step(fine,model,a,rev,dt);
        step(fine,model,b,gen()&1,dt);
        step(coarse,model,c,rev,2*dt);
        if((k+2)%24==0) {
            int t=(k+2)/24-1;
            double scale=std::exp(-model.scalar*(k+2)*dt);
            result[t][0]=measure(fine,list,scale);
            result[t][1]=measure(coarse,list,scale);
        }
    }
    return result;
}
void selftest(const Model& model,const std::vector<Minor>& list) {
    constexpr int moments[8]={1,0,1,0,3,0,15,0};
    for(int p=0;p<=7;++p) {
        int sum=0;
        for(int x=0;x<180;++x) {
            int q=1;
            for(int i=0;i<p;++i) q*=quantile(x);
            sum+=q;
        }
        check(sum==180*moments[p]);
    }
    auto free=initial();
    for(int i=0;i<=1;++i) {
        if(i) step(free,model,Draw{},false,dt);
        auto y=measure(free,list,1.);
        Endpoint exact{};
        exact[0]=std::exp(5*h*i*dt);
        exact[3]=std::sqrt(.3)*std::exp(h*i*dt);
        exact[5]=std::sqrt(.7)*std::exp(h*i*dt);
        for(int j=0;j<8;++j) check(std::abs(y[j]-exact[j])<1e-12);
    }
    // Global spin mixing: T |+> = |+> + i |->. Check the z^0 coefficients.
    auto spin=initial();
    for(int i=0;i<5;++i) {
        spin[0][i][i]*=Z(1,1);
        spin[1][i][i]*=Z(1,-1);
    }
    auto y=measure(spin,list,1.);
    check(std::abs(y[0]-1.)<1e-12 && std::abs(y[2]+std::sqrt(3.))<1e-12);
    check(std::abs(y[4]+std::sqrt(7.))<1e-12 && std::abs(y[6]-std::sqrt(5.))<1e-12);
}
} // namespace

int main(int argc,char** argv) {
    try {
        using Clock=std::chrono::steady_clock;
        auto start=Clock::now();
        check(argc==2);
        const Model model;
        const auto list=minors();
        selftest(model,list);
        if(std::string(argv[1])=="--check") return 0;
        std::vector<Record> data(paths);
        int team=0;
        auto begin=Clock::now();
        #pragma omp parallel
        {
            #pragma omp single
            team=omp_get_num_threads();
            #pragma omp for schedule(static)
            for(int j=0;j<paths;++j) data[j]=simulate(j,model,list);
        }
        auto end=Clock::now();
        std::ofstream out(argv[1],std::ios::binary);
        out.exceptions(std::ios::badbit|std::ios::failbit);
        static_assert(sizeof(Record)==64*sizeof(double));
        out.write(reinterpret_cast<const char*>(data.data()),paths*sizeof(Record));
        out.close();
        // Preserve all raw records even on a failed check.
        for(const auto& sample:data) for(const auto& t:sample) for(const auto& y:t)
            for(auto z:y) check(std::isfinite(z.real()) && std::isfinite(z.imag()));
        rusage r{};
        check(getrusage(RUSAGE_SELF,&r)==0);
        std::ofstream meta(std::string(argv[1])+".json");
        meta.exceptions(std::ios::badbit|std::ios::failbit);
        meta.precision(17);
        meta<<"{\"N\":5,\"Ne\":5,\"h\":"<<h<<",\"V0\":"<<v0<<",\"V1\":"<<v1
            <<",\"paths\":"<<paths<<",\"dt\":"<<dt<<",\"seed\":"<<seed
            <<",\"threads\":"<<team<<",\"identity_scalar\":"<<model.scalar
            <<",\"setup_s\":"<<std::chrono::duration<double>(begin-start).count()
            <<",\"sample_s\":"<<std::chrono::duration<double>(end-begin).count()
            <<",\"solver_s\":"<<std::chrono::duration<double>(Clock::now()-start).count()
            <<",\"maxrss_kib\":"<<r.ru_maxrss<<"}\n";
        meta.close();
        return 0;
    } catch(...) { return 2; }
}
