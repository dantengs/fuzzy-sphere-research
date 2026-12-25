// Each lane carries a different pair of one-body propagators. Columns i and
// i+N become one orbital column R_i + z R_{i+N}. x is the independent formal
// bra variable after complex conjugation. Never divide by a sampled overlap.
static constexpr int np=N*(N-1)/2, nr=4*N-4;
using State=C[2][N][2*N];
struct Slater { State p{}; };
struct Removal {
    // For removed column pair I and interaction channel r, coefficients of z^0,1,2.
    C coeff[np][nr][3]{};
};
struct Prepared { Slater state; Removal removal; };
struct Bilinear { C v[2][2]; };
struct Poly { C v[3][3]; };
struct Indices {
    int a[np]{}, b[np]{}, label[N][N]{}, rest[np][N-2]{};
    int first[nr]{}, last[nr]{}, sum[nr]{};
    double wave[nr][N]{};
    Indices() {
        int t=0;
        for(int i=0;i<N;++i) for(int j=i+1;j<N;++j,++t) {
            a[t]=i; b[t]=j; label[i][j]=t;
            int d=0;
            for(int k=0;k<N;++k) if(k!=i && k!=j) rest[t][d++]=k;
        }
        int r=0;
        for(bool odd:{false,true}) for(int s=0;s<=2*N-2;++s) {
            double f=pair_norm2(s,odd);
            if(!f) continue;
            sum[r]=s; first[r]=std::max(0,s-N+1); last[r]=std::min(N-1,s);
            for(int i=first[r];i<=last[r];++i)
                wave[r][i]=std::sqrt((odd?v1:v0)/f)*pair_y(i,s-i,odd);
            ++r;
        }
        check(r==nr);
    }
};
static inline const Indices ix{};

static Slater pack(const Prop& p) {
    Slater s;
    for(int f=0;f<2;++f) for(int i=0;i<N;++i) for(int j=0;j<2*N;++j)
        s.p[f][i][j]={V{}+p[f][i][j].real(), V{}+p[f][i][j].imag()};
    return s;
}
static Slater rotate(const Slater& in,const M& r) {
    Slater out;
    for(int f=0;f<2;++f) for(int i=0;i<N;++i) for(int k=0;k<N;++k)
        for(int j=0;j<2*N;++j) out.p[f][i][j]+=in.p[f][k][j]*r[i][k];
    return out;
}
static void reverse_phase(Slater& in) {
    for(auto& f:in.p) for(auto& row:f) for(auto& q:row) q.i=-q.i;
}
static void reverse_phase(Prepared& in) {
    reverse_phase(in.state);
    for(auto& row:in.removal.coeff) for(auto& q:row) for(auto& p:q) p.i=-p.i;
}
static void prepare(Prepared& p) {
    const auto& u=p.state.p[0];
    const auto& d=p.state.p[1];
    for(int I=0;I<np;++I) for(int r=0;r<nr;++r) {
        auto& q=p.removal.coeff[I][r];
        q[0]=q[1]=q[2]=C{};
        for(int i=ix.first[r];i<=ix.last[r];++i) {
            int j=ix.sum[r]-i;
            for(int a=0;a<=1;++a) for(int b=0;b<=1;++b) {
                C t=u[i][ix.a[I]+a*N]*d[j][ix.b[I]+b*N]
                  - u[i][ix.b[I]+a*N]*d[j][ix.a[I]+b*N];
                q[a+b]+=t*ix.wave[r][i];
            }
        }
    }
}

// Truncated products in C[x,z]/(x^3,z^3); no lower degree term depends on
// discarded powers. The two-column wedge is a 2x2 overlap minor.
static void wedge(Poly& out,const Bilinear& a,const Bilinear& b,
                  const Bilinear& c,const Bilinear& d,double scale) {
    for(int i=0;i<=1;++i) for(int j=0;j<=1;++j)
        for(int k=0;k<=1;++k) for(int l=0;l<=1;++l)
            out.v[i+k][j+l]+=(a.v[i][j]*b.v[k][l]-c.v[i][j]*d.v[k][l])*scale;
}
template<class A,class B>
static void product(Poly& out,const A& a,const B& b,double weight) {
    constexpr int r=std::is_same_v<A,Bilinear>?2:3;
    constexpr int s=std::is_same_v<B,Bilinear>?2:3;
    for(int i=0;i<r;++i) for(int j=0;j<r;++j)
        for(int k=0;k<std::min(3-i,s);++k) for(int l=0;l<std::min(3-j,s);++l)
            out.v[i+k][j+l]+=(a.v[i][j]*weight)*b.v[k][l];
}
using Overlap=Bilinear[N][N];
using Wedge=Poly[np][np];
// The general fallback uses Faddeev-LeVerrier in the truncated polynomial ring,
// requiring only division by nonzero integers. No subset table or sector basis.
template<int D>
static Poly determinant(const Overlap& p,const int* a,const int* b) {
    using Matrix=std::array<std::array<Poly,D>,D>;
    Matrix last{};
    for(int i=0;i<D;++i) last[i][i].v[0][0].r=V{}+1.;
    for(int t=1;t<=D;++t) {
        Matrix next{};
        for(int i=0;i<D;++i) for(int j=0;j<D;++j) for(int k=0;k<D;++k)
            product(next[i][j],p[a[i]][b[k]],last[k][j],1.);
        Poly trace{};
        for(int i=0;i<D;++i) for(int u=0;u<=2;++u) for(int v=0;v<=2;++v)
            trace.v[u][v]+=next[i][i].v[u][v]*(1./t);
        if(t==D) return trace;
        for(int i=0;i<D;++i) for(int j=0;j<D;++j)
            for(int u=0;u<=2;++u) for(int v=0;v<=2;++v)
                last[i][j].v[u][v]=(i==j?trace.v[u][v]:C{})-next[i][j].v[u][v];
    }
    return {};
}
static Poly complementary(const Overlap& o,const Wedge& d,int I,int J) {
    const auto& a=ix.rest[I];
    const auto& b=ix.rest[J];
    Poly result{};
    if constexpr(N==5) {
        int r=ix.label[a[1]][a[2]];
        product(result,o[a[0]][b[0]],d[r][ix.label[b[1]][b[2]]], 1.);
        product(result,o[a[0]][b[1]],d[r][ix.label[b[0]][b[2]]],-1.);
        product(result,o[a[0]][b[2]],d[r][ix.label[b[0]][b[1]]], 1.);
    } else if constexpr(N==6) {
        int p=ix.label[a[0]][a[1]],q=ix.label[a[2]][a[3]];
        for(int i=0;i<4;++i) for(int j=i+1;j<4;++j) {
            int k=0,l=3;
            while(k==i || k==j) ++k;
            while(l==i || l==j) --l;
            product(result,d[p][ix.label[b[i]][b[j]]],d[q][ix.label[b[k]][b[l]]],
                    (i+j)%2?1.:-1.);
        }
    } else return determinant<N-2>(o,a,b);
    return result;
}

// Only the real parts of the four requested coefficients are retained.
static void extract(V* dest,const Poly& a,const Poly& b,double factor) {
    static const double norm[2]={1.,1./std::sqrt(double(np))};
    for(int i=0;i<=1;++i) for(int j=0;j<=1;++j) {
        V v{};
        for(int k=0;k<=2*i;++k) for(int l=0;l<=2*j;++l) {
            auto& x=a.v[k][l]; auto& y=b.v[2*i-k][2*j-l];
            v+=x.r*y.r-x.i*y.i;
        }
        dest[i*2+j]+=v*(factor*norm[i]*norm[j]);
    }
}

// Bra already conjugated. Exchange swaps the ket spin blocks. It multiplies
// each pair amplitude by -1 on symmetric orbitals and +1 on antisymmetric.
// Build both spin overlap matrices together: the other gives the transverse field.
static Result contract(const Prepared& bra,const Prepared& ket,bool parity) {
    Overlap s[2]{};
    for(int f=0;f<2;++f) for(int i=0;i<N;++i) for(int j=0;j<N;++j)
        for(int k=0;k<N;++k) for(int u=0;u<=1;++u) for(int v=0;v<=1;++v) {
            const auto& l=bra.state.p[f][k][i+u*N];
            s[0][i][j].v[u][v]+=l*ket.state.p[f][k][j+v*N];
            s[1][i][j].v[u][v]+=l*ket.state.p[1-f][k][j+v*N];
        }
    Result dest{};
    for(int e=0;e<=(parity?1:0);++e) {
        const auto& o=s[e];
        const auto& field=s[1-e];
        Wedge d{};
        for(int I=0;I<np;++I) for(int J=0;J<np;++J) {
            int i=ix.a[I], j=ix.b[I], k=ix.a[J], l=ix.b[J];
            wedge(d[I][J],o[i][k],o[j][l],o[i][l],o[j][k],1.);
        }
        for(int I=0;I<np;++I) for(int J=0;J<np;++J) {
            int i=ix.a[I], j=ix.b[I], k=ix.a[J], l=ix.b[J];
            const double sign=((i+j+k+l)%2?-1.:1.)*(parity?.5:1.);
            Poly minor=complementary(o,d,I,J);
            // Expanding by every row pair counts each determinant np times.
            // A chosen single transverse insertion occurs N-1 times.
            extract(dest.data(),minor,d[I][J],sign/np);
            Poly insertion{};
            wedge(insertion,field[i][k],o[j][l],field[i][l],o[j][k],-h/(N-1));
            wedge(insertion,o[i][k],field[j][l],o[i][l],field[j][k],-h/(N-1));
            for(int r=0;r<nr;++r) {
                double sx=(e && r<2*N-1)?-1.:1.;
                for(int u=0;u<3;++u) for(int v=0;v<3;++v)
                    insertion.v[u][v]+=(bra.removal.coeff[I][r][u]*sx)*ket.removal.coeff[J][r][v];
            }
            extract(dest.data()+4,minor,insertion,sign);
        }
    }
    return dest;
}

// P=integral dR R (1+X)/2. The orbital representation and Haar measure are
// closed under conjugation. Averaging the ket and its conjugate in a real
// bilinear also symmetrizes the bra. This preserves all cross-level terms.
static Result projected(const Prepared& bra,const Slater& ket,const Grid& grid) {
    Result accum{};
    for(const auto& g:grid) {
        Prepared rotated;
        rotated.state=rotate(ket,g.rot);
        prepare(rotated);
        add(accum,contract(bra,rotated,true),.5*g.weight);
        reverse_phase(rotated);
        add(accum,contract(bra,rotated,true),.5*g.weight);
    }
    return accum;
}
