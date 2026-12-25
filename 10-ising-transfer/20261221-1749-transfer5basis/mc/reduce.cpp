// All deletion replicas recompute the control coefficients and all GEVPs.
#include <algorithm>
#include <array>
#include <cstdint>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <string>
#include <sstream>
#include <stdexcept>
#include <vector>
using R=long double;
constexpr int B=64, width=128, D=4, T=10, P=79, K=5, columns=K+9*T;
constexpr R step=.012L;
template<int k> using Vec=std::array<R,k>;
using M=std::array<Vec<D>,D>;
using Row=Vec<P>; // 30 entries C, 30 energies/gaps and 19 closure entries
using Times=std::array<Vec<T>,3>;
using Stats=std::array<Vec<columns>,K>; // [1,z1,...,z4]^T (1,z1,...,z4,F)/omega
using Design=std::array<Vec<K>,K>;
static void require(bool ok){if(!ok)throw std::runtime_error("validation");}
static R sq(R x){return x*x;}
static Stats sub(Stats a,const Stats& b,R sign=-1){
    for(int i=0;i<K;++i)for(int j=0;j<columns;++j)a[i][j]+=sign*b[i][j];
    return a;
}
static R largest_residual=0,largest_condition=0,smallest_eigen=1e100L,control_condition=0;
static M unpack(const Row& row,int t){
    M a{};
    int q=t*T;
    for(int j=0;j<D;++j)for(int i=0;i<=j;++i)a[i][j]=a[j][i]=row[q++];
    return a;
}
static M transpose(const M& a){
    M b{};
    for(int i=0;i<D;++i)for(int j=0;j<D;++j)b[i][j]=a[j][i];
    return b;
}
static M multiply(const M& a,const M& b,int p){
    M c{};
    for(int i=0;i<p;++i)for(int j=0;j<p;++j)for(int k=0;k<p;++k)c[i][j]+=a[i][k]*b[k][j];
    return c;
}
// Symmetric Jacobi with explicit eigenpair and orthogonality checks.
struct Spectrum {Vec<D> val; M vec;};
static Spectrum diagonalize(const M& initial,int p){
    M a=initial,v{};
    for(int i=0;i<p;++i)v[i][i]=1;
    for(int n=0;;++n){
        int i=0,j=1;
        for(int k=0;k<p;++k)for(int l=0;l<k;++l)
            if(std::abs(a[k][l])>std::abs(a[i][j])){i=k;j=l;}
        if(std::abs(a[i][j])<1e-19L)break;
        require(n<100);
        R z=(a[j][j]-a[i][i])/(2*a[i][j]);
        R t=std::copysign(1.L,z)/(std::abs(z)+std::hypot(1.L,z));
        R c=1/std::sqrt(1+t*t),s=c*t;
        a[i][i]-=t*a[i][j];
        a[j][j]+=t*a[i][j];
        a[i][j]=a[j][i]=0;
        for(int k=0;k<p;++k){
            R u=v[k][i],w=v[k][j];
            v[k][i]=c*u-s*w;v[k][j]=s*u+c*w;
            if(k==i || k==j)continue;
            u=a[k][i];w=a[k][j];
            a[k][i]=a[i][k]=c*u-s*w;
            a[k][j]=a[j][k]=s*u+c*w;
        }
    }
    Spectrum r{};
    r.vec=v;
    for(int i=0;i<p;++i)r.val[i]=a[i][i];
    for(int i=0;i<p;++i)for(int j=0;j<i;++j)if(r.val[j]<r.val[i]){
        std::swap(r.val[j],r.val[i]);
        for(int k=0;k<p;++k)std::swap(r.vec[k][j],r.vec[k][i]);
    }
    auto av=multiply(initial,r.vec,p),orth=multiply(transpose(r.vec),r.vec,p);
    for(int i=0;i<p;++i)for(int j=0;j<p;++j){
        require(std::abs(av[i][j]-r.val[j]*r.vec[i][j])<1e-12L);
        require(std::abs(orth[i][j]-(i==j))<1e-12L);
    }
    return r;
}
static R kappa(const M& a,int p){
    auto d=diagonalize(a,p).val;
    R ratio=d[0]/d[p-1];
    require(d[p-1]>1e-8L && ratio<=1e8L);
    smallest_eigen=std::min(smallest_eigen,d[p-1]);
    largest_condition=std::max(largest_condition,ratio);
    return ratio;
}
// L^{-1} for a=L L^T.
static M whiten(const M& a,int p){
    M l{},w{};
    for(int i=0;i<p;++i)for(int j=0;j<=i;++j){
        R x=a[i][j];
        for(int k=0;k<j;++k)x-=l[i][k]*l[j][k];
        if(i==j)require(x>0);
        l[i][j]=i==j?std::sqrt(x):x/l[j][j];
    }
    for(int i=0;i<p;++i)for(int j=0;j<=i;++j){
        R x=(i==j);
        for(int k=j;k<i;++k)x-=l[i][k]*w[k][j];
        w[i][j]=x/l[i][i];
    }
    return w;
}
static Vec<D> energy(const M& a,const M& b,int p){
    auto w=whiten(a,p);
    auto whitened=multiply(multiply(w,b,p),transpose(w),p);
    for(int i=0;i<p;++i)for(int j=0;j<i;++j)
        whitened[i][j]=whitened[j][i]=(whitened[i][j]+whitened[j][i])/2;
    auto d=diagonalize(whitened,p);
    auto v=multiply(transpose(w),d.vec,p);
    auto av=multiply(a,v,p),bv=multiply(b,v,p);
    auto gram=multiply(transpose(v),av,p);
    Vec<D> levels{};
    for(int j=0;j<p;++j){
        require(d.val[j]>0 && (!j || d.val[j]<d.val[j-1]));
        R r=0;
        for(int i=0;i<p;++i){
            r+=sq(bv[i][j]-d.val[j]*av[i][j]);
            require(std::abs(gram[i][j]-(i==j))<1e-9L);
        }
        r=std::sqrt(r);
        require(r<1e-9L);
        largest_residual=std::max(largest_residual,r);
        levels[j]=-std::log(d.val[j])/step;
    }
    return levels;
}
static Row observables(const Times& t){
    Row row{};
    M c[3]{};
    for(int i=0;i<3;++i){
        std::copy(t[i].begin(),t[i].end(),row.begin()+T*i);
        c[i]=unpack(row,i);
    }
    int q=30,r=60;
    for(int p=2;p<=D;++p){
        for(auto& a:c)kappa(a,p);
        for(int i=0;i<2;++i){
            auto e=energy(c[i],c[i+1],p);
            for(int j=0;j<p;++j)row[q++]=e[j];
            for(int j=1;j<p;++j)row[q++]=e[j]-e[0];
        }
        // Each prefix has its own D=C2-C1 C0^{-1} C1.
        auto y=multiply(whiten(c[0],p),c[1],p);
        auto prod=multiply(transpose(y),y,p);
        for(int j=0;j<p;++j)for(int i=0;i<=j;++i)row[r++]=c[2][i][j]-prod[i][j];
    }
    require(q==60 && r==P);
    for(auto x:row)require(std::isfinite(x));
    return row;
}
enum {central,linear,fine,medium,coarse,plain,drift,nout};
using Pack=std::array<Row,nout>;
// First row of the inverse weighted Gram matrix from Cholesky.
// Other rows are used only for an infinity-norm condition diagnostic.
static Vec<K> intercept(const Stats& s){
    Design l{},inverse{};
    R norm=0,inorm=0;
    require(s[0][0]>0);
    for(int i=0;i<K;++i)for(int j=0;j<=i;++j){
        R x=s[i][j];
        for(int k=0;k<j;++k)x-=l[i][k]*l[j][k];
        if(i==j){
            require(x>1e-8L*s[0][0]);
            l[i][j]=std::sqrt(x);
        }else l[i][j]=x/l[j][j];
    }
    for(int r=0;r<K;++r){
        auto& b=inverse[r];
        b[r]=1;
        for(int i=0;i<K;++i){
            for(int j=0;j<i;++j)b[i]-=l[i][j]*b[j];
            b[i]/=l[i][i];
        }
        for(int i=K-1;i>=0;--i){
            for(int j=i+1;j<K;++j)b[i]-=l[j][i]*b[j];
            b[i]/=l[i][i];
        }
        R u=0,v=0;
        for(int j=0;j<K;++j){u+=std::abs(s[r][j]);v+=std::abs(b[j]);}
        norm=std::max(norm,u);
        inorm=std::max(inorm,v);
    }
    require(norm*inorm<=1e8L);
    control_condition=std::max(control_condition,norm*inorm);
    return inverse[0];
}
static Pack eval(const Stats& s){
    // Weighted least squares with known zero-mean Gaussian controls.
    auto weights=intercept(s);
    Times c[6]{};
    for(int i=0;i<3*T;++i){
        R y[3]{},z[3]{};
        for(int k=0;k<3;++k){
            int j=K+3*T*k+i;
            for(int r=0;r<K;++r)y[k]+=weights[r]*s[r][j];
            z[k]=s[0][j]/s[0][0];
            c[fine+k][i/T][i%T]=y[k];
        }
        c[central][i/T][i%T]=(8*y[0]-6*y[1]+y[2])/3;
        c[linear][i/T][i%T]=2*y[0]-y[1];
        c[plain][i/T][i%T]=(8*z[0]-6*z[1]+z[2])/3;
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
        auto& x=p[k];
        int q=30;
        for(int dim=2;dim<=D;++dim){
            for(int t=0;t<3;++t)kappa(unpack(x,t),dim);
            for(int t=0;t<2;++t){
                for(int i=1;i<dim;++i){
                    require(x[q+i]>x[q+i-1]);
                    require(x[q+dim+i-1]>0 && std::abs(x[q+i]-x[q]-x[q+dim+i-1])<1.e-10L);
                }
                q+=2*dim-1;
            }
        }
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
    for(auto& r:se)for(auto& x:r){
        x=std::sqrt(x);
        require(std::isfinite(x));
    }
    return {raw,center,se,reps};
}
static void accumulate(Stats& a,const Vec<columns>& v,R w){
    for(int i=0;i<K;++i)for(int j=0;j<columns;++j)a[i][j]+=v[i]*v[j]*w;
}
static void test(){
    // Lower triangular congruence keeps every prefix invariant, with
    // analytically known dense generalized eigensystems and zero closure.
    M g{};
    constexpr Vec<D> e={-.7L,.9L,1.6L,3.L};
    for(int i=0;i<D;++i)for(int j=0;j<=i;++j)
        g[i][j]=i==j?1.L-.04L*i:.07L*(i-2*j+1);
    std::array<Stats,B> b{};
    for(int i=0;i<B;++i)for(int j=0;j<7;++j){
        Vec<columns> x{};
        x[0]=1;x[1]=(i+2*j)%5-2;x[2]=(i*i+3*j)%7-3;
        x[3]=(3*i+2*j)%11-5;x[4]=(2*i*i+j*j)%13-6;
        int q=K;
        for(int k=0;k<3;++k)for(int t=0;t<3;++t){
            R time=.008L+t*step,l=1.L/(32>>k);
            R d=.003L*x[1]+.002L*x[2]-.0008L*x[3]+.001L*x[4]+.01L*l+.1L*l*l;
            for(int v=0;v<D;++v)for(int u=0;u<=v;++u){
                for(int z=0;z<D;++z)x[q]+=g[u][z]*g[v][z]*std::exp(-time*e[z]);
                x[q++]+=(u==v?d:0.);
            }
        }
        require(q==columns);
        accumulate(b[i],x,.5L+.03L*j);
    }
    auto res=jack(b);
    int q=30;
    for(int p=2;p<=D;++p)for(int t=0;t<2;++t){
        for(int i=0;i<p;++i)require(std::abs(res.center[0][q++]-e[i])<1e-10L);
        for(int i=1;i<p;++i)require(std::abs(res.center[0][q++]-(e[i]-e[0]))<1e-10L);
    }
    for(int i=30;i<P;++i)require(res.se[0][i]<1e-10L);
    for(int i=60;i<P;++i)require(std::abs(res.center[0][i])<1.e-12L);
}
template<class T>static void vec(std::ostream& o,const T& x){
    o<<'[';bool first=true;
    for(auto y:x){if(!first)o<<',';o<<y;first=false;}o<<']';
}
int main(int argc,char** argv){
    if(argc==2 && std::string(argv[1])=="--test"){test();return 0;}
    std::array<Stats,B> blocks{};
    long long draws=0;
    R sw=0,sw2=0,max_metric=0,max_imaginary=0;
    Vec<3> signed_f{},abs_f{},neg{};
    int id=0;
    for(int f=1;f<argc;++f){
        std::ifstream in(argv[f]);require(bool(in));
        std::string line;
        while(std::getline(in,line)){
            std::istringstream record(line);
            int n,tries;R omega;
            record>>n>>tries>>omega;
            require(bool(record) && id==n && n<B*width && tries>=1 && omega>=1 && omega<=2+1e-12L);
            draws+=tries;
            R w=1/omega;sw+=w;sw2+=w*w;
            Vec<columns> v{};v[0]=1;
            for(int i=1;i<columns;++i){record>>v[i];require(bool(record)&&std::isfinite(v[i]));}
            R expected=1;
            Vec<3> raw_d{};
            for(int t=0;t<3;++t){
                int p=K+T*t;
                R norm=std::sqrt(sq(v[p])+2*sq(v[p+1])+sq(v[p+2]));
                expected+=norm/(3*std::sqrt(2.L)*std::exp(5*3.16L*(.008L+step*t)));
            }
            require(std::abs(expected-omega)<1e-11L);
            for(int k=0;k<3;++k)for(int t=0;t<3;++t){
                R f=0;
                int q=K+(3*k+t)*T;
                for(int j=0;j<D;++j){
                    for(int i=0;i<=j;++i)f+=(i==j?1:2)*sq(v[q++]);
                    require(f<=(j+1)*std::exp(10*3.16L*(.008L+step*t))*(1+1e-9L));
                }
            }
            for(int j=0;j<2;++j)for(int t=0;t<3;++t){
                R y;record>>y;require(bool(record)&&std::isfinite(y));
                require(std::abs(y)<=std::exp(5*3.16L*(.008L+step*t))*(1+1e-9L));
                abs_f[t]+=w*std::abs(y);signed_f[t]+=w*y;neg[t]+=(y<0);
                raw_d[t]+=y/2;
            }
            for(int t=0;t<3;++t)require(std::abs(raw_d[t]-v[K+T*t])<1e-12L);
            R metric,imag;
            record>>metric>>imag;
            require(bool(record) && metric>=0 && metric<1e-10L && imag>=0 && imag<1e-10L);
            record>>std::ws;
            require(record.eof());
            max_metric=std::max(max_metric,metric);
            max_imaginary=std::max(max_imaginary,imag);
            accumulate(blocks[id/width],v,w);
            ++id;
        }
        require(in.eof());
    }
    require(id==B*width);
    auto r=jack(blocks);
    Vec<3> sign{};
    Vec<9> condition{};
    for(int p=2;p<=D;++p)for(int t=0;t<3;++t)
        condition[3*(p-2)+t]=kappa(unpack(r.center[0],t),p);
    for(int i=0;i<P;++i)require(r.se[central][i]>0 && std::isfinite(r.se[central][i]));
    for(int t=0;t<3;++t){
        require(abs_f[t]>0);
        sign[t]=signed_f[t]/abs_f[t];
    }
    std::ofstream o("estimate.json");
    o<<std::setprecision(21)<<"{\"samples\":"<<id<<",\"draws\":"<<draws
     <<",\"weight_ess\":"<<sw*sw/sw2<<",\"avg_sign\":";vec(o,sign);
    o<<",\"negative_counts\":";vec(o,neg);
    o<<",\"condition\":";vec(o,condition);
    o<<",\"worst_condition\":"<<largest_condition<<",\"worst_residual\":"<<largest_residual;
    o<<",\"min_gram_eigenvalue\":"<<smallest_eigen<<",\"control_condition\":"<<control_condition
     <<",\"max_metric_residual\":"<<max_metric<<",\"max_imaginary\":"<<max_imaginary
     <<",\"N\":5,\"Ne\":5,\"h\":3.16,\"V0\":9.5,\"V1\":2,\"times\":[0.008,0.020,0.032]"
     <<",\"seed\":\"0xd892e3a7c15b4000\",\"blocks\":64,\"width\":128";
    const char* labels[]={"main","linear","fine","medium","coarse","plain","shift"};
    for(int k=0;k<nout;++k){
        o<<",\""<<labels[k]<<"\":{\"raw\":";vec(o,r.raw[k]);o<<",\"center\":";
        vec(o,r.center[k]);o<<",\"se\":";vec(o,r.se[k]);o<<'}';
    }
    o<<"}\n";o.close();require(bool(o));
    std::ofstream reps("jackknife.tsv");
    reps<<std::setprecision(21);
    for(auto &p:r.outer){for(R x:p[central])reps<<x<<'\t';reps<<'\n';}
    reps.close();require(bool(reps));
}
