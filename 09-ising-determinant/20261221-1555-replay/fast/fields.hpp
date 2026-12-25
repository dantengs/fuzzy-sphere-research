template<int K> using Mat = std::array<std::array<Z,K>,N>;
using M = Mat<N>;
using Prop = std::array<Mat<2*N>,2>;
using Tensor = std::array<Z,N*N*N*N>;
static constexpr int paths=32768, levels=2, nt=2, fine_steps=48, blocks=64, width=paths/blocks;
static constexpr uint64_t seed = 0xc149e32b603f7a85ULL + uint64_t(N)*0x1000000ULL;
static constexpr double dt=1./240, h=3.16, v0=9.5, v1=2.;
static inline const double is2=1/std::sqrt(2.);
static void check(bool x) { if(!x) throw std::runtime_error("failed invariant"); }
static M ident() {
    M r{};
    for(int i=0;i<N;++i) r[i][i]=1.;
    return r;
}
template<std::size_t K>
static auto mul(const M& x, const std::array<std::array<Z,K>,N>& y) {
    std::array<std::array<Z,K>,N> r{};
    for(int i=0;i<N;++i) for(int k=0;k<N;++k) {
        Z a=x[i][k];
        if(a==Z{}) continue;
        for(std::size_t j=0;j<K;++j) r[i][j]+=a*y[k][j];
    }
    return r;
}
static M adj(const M& a) {
    M r{};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) r[i][j]=std::conj(a[j][i]);
    return r;
}
static M combine(const M& x,Z a,const M& y,Z b) {
    M r{};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) r[i][j]=a*x[i][j]+b*y[i][j];
    return r;
}
static Z dot(const M& a,const M& b) {
    Z r{};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) r+=std::conj(a[i][j])*b[i][j];
    return r;
}
static double norm(const M& a) { return std::sqrt(dot(a,a).real()); }

// T_ll proportional to L_+^l. Lower by the commutator and use Hermitian axes.
static auto harmonics() {
    std::array<std::vector<M>,N> out;
    M lp{}, t=ident();
    for(int i=0;i<N-1;++i) lp[i+1][i]=std::sqrt(double((i+1)*(N-1-i)));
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
static int id(int a,int b,int i,int j) {return ((N*a+b)*N+i)*N+j;}
static double pair_y(int i,int j, bool odd) {
    std::array<double,N> c{1}; for(int k=1;k<N;++k) c[k]=c[k-1]*(N-k)/k;
    return std::sqrt(c[i]*c[j])*(odd ? i-j : 1);
}
static double pair_norm2(int s,bool odd) {
    double n=0;
    for(int i=std::max(0,s-N+1);i<=std::min(N-1,s);++i) {
        double p=pair_y(i,s-i,odd);
        n+=p*p;
    }
    return n;
}
// Matrix exponential for small anti-Hermitian arguments only, tabulated once.
static M rotation(const M& f,double x) {
    check(std::abs(x)<2.);
    M r=ident();
    for(int k=32;k>=1;--k) r=combine(ident(),1.,mul(f,r),Z(0,x/k));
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
        Tensor target{}, symmetric{}, opposite{}, same{};
        for(int s=0;s<=2*N-2;++s) for(bool odd:{false,true}) {
            double n=pair_norm2(s,odd);
            if(n==0) continue;
            int lo=std::max(0,s-N+1), hi=std::min(N-1,s);
            for(int a=lo;a<=hi;++a) for(int i=lo;i<=hi;++i) {
                if(!odd) symmetric[id(a,s-a,i,s-i)]=pair_y(a,s-a,false)*pair_y(i,s-i,false)/n;
                target[id(a,s-a,i,s-i)]+=(odd?v1:v0)*pair_y(a,s-a,odd)*pair_y(i,s-i,odd)/n;
            }
        }
        auto F=harmonics();
        std::array<Tensor,N> product{};
        std::array<double,N> u{},c{},b{};
        double alpha=0;
        for(int l=0;l<N;++l) {
            auto& t=product[l];
            for(auto& f:F[l]) for(int a=0;a<N;++a) for(int d=0;d<N;++d)
                for(int i=0;i<N;++i) for(int j=0;j<N;++j)
                    t[id(a,d,i,j)]+=f[a][i]*f[d][j];
            Z utu{}, ptp{};
            for(int k=0;k<N*N*N*N;++k) {
                utu+=std::conj(t[k])*target[k];
                ptp+=std::conj(t[k])*symmetric[k];
            }
            check(std::abs(utu.imag())<1e-12 && ptp.real()>0);
            u[l]=utu.real()/(2*l+1);
            c[l]=ptp.real()/(2*l+1);
            double highest=(2.*N-1)/N;
            for(int d=1;d<=l;++d) highest*=double(N-d)/(N+d);
            double ratio=v0+v1*(2*N-3)/(2*N-1)*(1.-2.*l*(l+1)/(N-1));
            check(std::abs(c[l]-highest)<2e-12 && std::abs(u[l]-ratio*highest)<2e-12);
            alpha=std::max(alpha,std::abs(u[l])/c[l]);
        }
        if constexpr(N==5) {
            // Keep the frozen rank weights for this size without any retuning.
            b={0,119./80,691./400,0,1./10};
        } else {
            // a+b = alpha*P_(N-1) vanishes on antisymmetric pairs.
            // alpha is the minimal scale on this ray satisfying a,b >= 0.
            for(int l=0;l<N;++l) b[l]=std::max(0.,(alpha*c[l]-u[l])/2);
        }
        for(int l=0;l<N;++l) {
            const auto& t=product[l];
            if(b[l]<1e-13) b[l]=0;
            double a=std::max(0.,u[l]+b[l]);
            check(a>=0 && b[l]>=0);
            for(int k=0;k<N*N*N*N;++k) {
                opposite[k]+=(a-b[l])*t[k];
                same[k]+=(a+b[l])*t[k];
            }
            // Subtract one-body contractions and integrate C(I/sqrt(N))^2=N.
            scalar-=.5*(2*l+1)*(a+b[l]);
            if(l==0) scalar+=.5*N*a;
            for(auto& f:F[l]) for(bool spin:{false,true}) {
                double w=spin? b[l] : a;
                if(w==0 || (l==0 && !spin)) continue;
                Channel field{};
                field.spin=spin;
                for(int q=-6;q<=6;++q) field.rot[q+6]=rotation(f,q*std::sqrt(dt*w));
                fields.push_back(field);
            }
        }
        for(int k=0;k<N*N*N*N;++k) {
            int swapped=(k/(N*N))*(N*N)+(k%N)*N+(k/N)%N;
            check(std::abs(opposite[k]-target[k])<2e-12);
            check(std::abs(same[k]-same[swapped])<2e-12);
        }
        if constexpr(N==5) check(std::abs(scalar)<2e-12 && fields.size()==41);
        check(std::isfinite(scalar) && !fields.empty() && fields.size()<2*N*N);
    }
};
static Prop initial() {
    Prop p{};
    for(int i=0;i<N;++i) {
        p[0][i][i]=p[1][i][i]=p[0][i][i+N]=is2;
        p[1][i][i+N]=-is2;
    }
    return p;
}
static void transverse(Prop& p,double d) {
    double c=std::cosh(h*d),s=std::sinh(h*d);
    for(int i=0;i<N;++i) for(int j=0;j<2*N;++j) {
        Z u=p[0][i][j], v=p[1][i][j];
        p[0][i][j]=c*u+s*v;
        p[1][i][j]=s*u+c*v;
    }
}
using Draw=std::array<int,2*N*N>;
static void step(Prop& p,const Model& m,const Draw& draw,bool reversed,double d) {
    transverse(p,d/2);
    for(int i=0;i<int(m.fields.size());++i) {
        int k=reversed ? int(m.fields.size())-1-i : i;
        int q=draw[k];
        if(q==0) continue;
        const auto& f=m.fields[k];
        p[0]=mul(f.rot[6+q],p[0]);
        p[1]=mul(f.rot[6+(f.spin?-q:q)],p[1]);
    }
    transverse(p,d/2);
}

// Integer quadrature, probabilities (1,9,45,70,45,9,1)/180 at -3,...,3.
// Both x and (x0+x1)/sqrt(2) match the Gaussian through degree 7.
static int quantile(int u) {
    if(u<55) return -(1+(u<10)+(u<1));
    if(u<125) return 0;
    return 1+(u>=170)+(u>=179);
}
