// All deletion replicas recompute the control coefficients and both GEVPs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <stdexcept>
#include <vector>
using R=long double;
constexpr int B=64, width=128, P=18;
constexpr R step=.012L;
template<int k> using Vec=std::array<R,k>;
using M=Vec<3>;                 // (00,02,22) of a symmetric 2 x 2
using Row=Vec<P>;               // 3 times x 3, 2 GEVPs x 3, closure x 3
using Times=std::array<M,3>;
using Stats=std::array<Vec<30>,3>; // [1,z1,z2]^T (1,z1,z2,27 entries)/omega
static void require(bool ok){if(!ok)throw std::runtime_error("validation");}
static R sq(R x){return x*x;}
static Stats sub(Stats a,const Stats& b,R sign=-1){
    for(int i=0;i<3;++i)for(int j=0;j<30;++j)a[i][j]+=sign*b[i][j];
    return a;
}
static R kappa(const M &a){
    R mid=(a[0]+a[2])/2, rad=std::hypot((a[0]-a[2])/2,a[1]);
    require(mid-rad>1e-8L && (mid+rad)/(mid-rad)<=1.e8L);
    return (mid+rad)/(mid-rad);
}
static R largest_residual=0,largest_condition=0;
static M energy(const M& a,const M& b){
    // L^-1 b L^-T for a=L L^T.
    R l=std::sqrt(a[0]), m=a[1]/l, n=std::sqrt(a[2]-m*m);
    R d=b[0]/(l*l), e=(b[1]/l-d*m)/n, f=(b[2]-2*e*m*n-d*m*m)/(n*n);
    R mid=(d+f)/2, rad=std::hypot((d-f)/2,e);
    require(mid>rad && rad>0);
    R theta=std::atan2(2*e,d-f)/2;
    for(int k=0;k<2;++k){
        R lambda=mid+(k?-rad:rad);
        R y=(k?std::cos(theta):std::sin(theta))/n;
        R x=((k?-std::sin(theta):std::cos(theta))-m*y)/l;
        R r=std::hypot((b[0]-lambda*a[0])*x+(b[1]-lambda*a[1])*y,
                       (b[1]-lambda*a[1])*x+(b[2]-lambda*a[2])*y);
        require(r<1e-9L);
        largest_residual=std::max(largest_residual,r);
    }
    R x=-std::log(mid+rad)/step, y=-std::log(mid-rad)/step;
    return {x,y,y-x};
}
static Row observables(const Times& t){
    Row row{};
    for(int i=0;i<3;++i){
        largest_condition=std::max(largest_condition,kappa(t[i]));
        std::copy(t[i].begin(),t[i].end(),row.begin()+3*i);
    }
    for(int i=0;i<2;++i){
        auto v=energy(t[i],t[i+1]);
        std::copy(v.begin(),v.end(),row.begin()+9+3*i);
    }
    // D = C2 - C1 C0^-1 C1; only expected to vanish in a closed basis.
    auto a=t[0], b=t[1], c=t[2];
    R d=a[0]*a[2]-a[1]*a[1];
    row[15]=c[0]-(a[2]*sq(b[0])-2*a[1]*b[0]*b[1]+a[0]*sq(b[1]))/d;
    row[16]=c[1]-(a[2]*b[0]*b[1]-a[1]*(sq(b[1])+b[0]*b[2])+a[0]*b[1]*b[2])/d;
    row[17]=c[2]-(a[2]*sq(b[1])-2*a[1]*b[1]*b[2]+a[0]*sq(b[2]))/d;
    for(auto x:row)require(std::isfinite(x));
    return row;
}
enum {central,linear,fine,medium,coarse,plain,drift,nout};
using Pack=std::array<Row,nout>;
static Pack eval(const Stats& s){
    // Weighted least squares with known zero-mean Gaussian controls.
    R d=s[1][1]*s[2][2]-sq(s[1][2]);
    require(d>1e-8L*sq(s[0][0]));
    R g=(s[0][1]*s[2][2]-s[0][2]*s[1][2])/d;
    R h=(s[0][2]*s[1][1]-s[0][1]*s[1][2])/d;
    R a=s[0][0]-g*s[1][0]-h*s[2][0];
    require(a>1.e-8L*s[0][0]);
    Times c[6]{};
    for(int i=0;i<9;++i){
        R y[3]{},z[3]{};
        for(int k=0;k<3;++k){
            int j=3+9*k+i;
            y[k]=(s[0][j]-g*s[1][j]-h*s[2][j])/a;
            z[k]=s[0][j]/s[0][0];
            c[fine+k][i/3][i%3]=y[k];
        }
        c[central][i/3][i%3]=(8*y[0]-6*y[1]+y[2])/3;
        c[linear][i/3][i%3]=2*y[0]-y[1];
        c[plain][i/3][i%3]=(8*z[0]-6*z[1]+z[2])/3;
    }
    Pack p{};
    for(int k=0;k<6;++k)p[k]=observables(c[k]);
    for(int i=0;i<P;++i)p[drift][i]=p[central][i]-p[linear][i];
    return p;
}
static void add(Pack& a,const Pack& b,R scale){
    for(int k=0;k<nout;++k)for(int i=0;i<P;++i)a[k][i]+=scale*b[k][i];
}
static void validate(const Pack& p){
    for(int k=0;k<nout;++k){
        for(R x:p[k])require(std::isfinite(x));
        if(k==drift)continue;
        for(int i:{9,12})require(p[k][i+2]>0 && std::abs(p[k][i+1]-p[k][i]-p[k][i+2])<1.e-10L);
        for(int i:{0,3,6})kappa({p[k][i],p[k][i+1],p[k][i+2]});
    }
}
struct Result {Pack raw,center,se; std::vector<Pack> outer;};
static Result jack(const std::array<Stats,B>& blocks){
    Stats total{};
    for(auto& s:blocks)total=sub(total,s,1.);
    auto raw=eval(total);
    Pack center{},mean{},se{};
    add(center,raw,B);
    std::vector<Pack> reps(B);
    for(int i=0;i<B;++i){
        auto single=sub(total,blocks[i]);
        auto p=eval(single);
        add(center,p,-R(B-1)/B);
        add(reps[i],p,B-1);
        for(int j=i+1;j<B;++j){
            auto pair=eval(sub(single,blocks[j]));
            add(reps[i],pair,-R(B-2)/(B-1));
            add(reps[j],pair,-R(B-2)/(B-1));
        }
    }
    validate(center);
    for(auto& r:reps){validate(r);add(mean,r,1.L/B);}
    for(auto& r:reps)for(int k=0;k<nout;++k)for(int i=0;i<P;++i)
        se[k][i]+=R(B-1)/B*sq(r[k][i]-mean[k][i]);
    for(auto& r:se)for(auto& x:r)x=std::sqrt(x);
    return {raw,center,se,reps};
}
static void accumulate(Stats& a,const Vec<30>& v,R w){
    for(int i=0;i<3;++i)for(int j=0;j<30;++j)a[i][j]+=v[i]*v[j]*w;
}
static void test(){
    // Rotated transfer matrix with two exact eigenvalues. Perturbations
    // linear in known controls and 1/steps, 1/steps^2 must cancel.
    std::array<Stats,B> b{};
    for(int i=0;i<B;++i)for(int j=0;j<7;++j){
        Vec<30> x{};
        x[0]=1;x[1]=(i+2*j)%5-2;x[2]=(i*i+3*j)%7-3;
        for(int k=0;k<3;++k)for(int t=0;t<3;++t){
            R time=.008L+t*step,u=std::exp(.7L*time),v=std::exp(-.9L*time);
            R l=1.L/(32>>k),d=.003L*x[1]+.002L*x[2]+.01L*l+.1L*l*l;
            int q=3+9*k+3*t;
            x[q]=.36L*u+.64L*v+d;x[q+1]=.48L*(u-v);x[q+2]=.64L*u+.36L*v;
        }
        accumulate(b[i],x,.5L+.03L*j);
    }
    auto res=jack(b);
    for(int i:{9,12}){
        require(std::abs(res.center[0][i]+.7L)<1e-10L);
        require(std::abs(res.center[0][i+1]-.9L)<1e-10L);
        require(res.se[0][i+2]<1e-10L);
    }
    for(int i:{15,16,17})require(std::abs(res.center[0][i])<1.e-12L);
}
template<class T>static void vec(std::ostream& o,const T& x){
    o<<'[';bool first=true;
    for(auto y:x){if(!first)o<<',';o<<y;first=false;}o<<']';
}
int main(int argc,char** argv){
    if(argc==2 && std::string(argv[1])=="--test"){test();return 0;}
    std::array<Stats,B> blocks{};
    long long draws=0;
    R sw=0,sw2=0;
    M signed_f{},abs_f{},neg{};
    int id=0;
    for(int f=1;f<argc;++f){
        std::ifstream in(argv[f]);require(bool(in));
        while(in>>std::ws && in.peek()!=EOF){
            int n,tries;R omega;
            in>>n>>tries>>omega;
            require(bool(in) && id==n && n<B*width && tries>=1 && omega>=1 && omega<=2+1e-12L);
            draws+=tries;
            R w=1/omega;sw+=w;sw2+=w*w;
            Vec<30> v{};v[0]=1;
            for(int i=1;i<30;++i){in>>v[i];require(bool(in)&&std::isfinite(v[i]));}
            for(int j=0;j<2;++j)for(int t=0;t<3;++t){
                R y;in>>y;require(bool(in)&&std::isfinite(y));
                abs_f[t]+=w*std::abs(y);signed_f[t]+=w*y;neg[t]+=(y<0);
            }
            accumulate(blocks[id/width],v,w);
            ++id;
        }
        require(in.eof());
    }
    require(id==B*width);
    auto r=jack(blocks);
    M sign{},condition{};
    for(int t=0;t<3;++t){
        require(abs_f[t]>0);
        sign[t]=signed_f[t]/abs_f[t];
        auto& c=r.center[0];condition[t]=kappa({c[3*t],c[3*t+1],c[3*t+2]});
    }
    std::ofstream o("estimate.json");
    o<<std::setprecision(17)<<"{\"samples\":"<<id<<",\"draws\":"<<draws
     <<",\"weight_ess\":"<<sw*sw/sw2<<",\"avg_sign\":";vec(o,sign);
    o<<",\"negative_counts\":";vec(o,neg);
    o<<",\"condition\":";vec(o,condition);
    o<<",\"worst_condition\":"<<largest_condition<<",\"worst_residual\":"<<largest_residual;
    const char* labels[]={"main","linear","fine","medium","coarse","plain","shift"};
    for(int k=0;k<nout;++k){
        o<<",\""<<labels[k]<<"\":{\"raw\":";vec(o,r.raw[k]);o<<",\"center\":";
        vec(o,r.center[k]);o<<",\"se\":";vec(o,r.se[k]);o<<'}';
    }
    o<<"}\n";o.close();require(bool(o));
    std::ofstream reps("jackknife.tsv");
    reps<<std::setprecision(17);
    for(auto &p:r.outer){for(R x:p[central])reps<<x<<'\t';reps<<'\n';}
    reps.close();require(bool(reps));
}
