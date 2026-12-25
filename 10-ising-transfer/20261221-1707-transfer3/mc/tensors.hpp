// Orthonormal orbital tensors reused from afdet/mc/fields.hpp.
template<int K> using Mat = std::array<std::array<Z,K>,N>;
using M = Mat<N>;
using Prop = std::array<Mat<2*N>,2>;

static constexpr double h=3.16, v0=9.5, v1=2.;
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
