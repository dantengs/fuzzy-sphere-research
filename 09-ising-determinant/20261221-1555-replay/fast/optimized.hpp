// Equivalent contraction in the same bivariate ring, retaining all powers
// needed by the trial states. These are indices within the overlap matrix,
// never lists of physical many-particle states.
static constexpr int bases=N==5?4:3;
struct Faces {
    int row[bases]{}, base[np]{}, outer[np]{}, inner[np]{}, sign[np]{};
    int triples[20][3]{}, face[np][4]{};
    Faces() {
        // Each N-2 row complement contains one of these two-row factors.
        row[0]=ix.label[0][1]; row[1]=ix.label[2][3];
        if constexpr(N==5) {
            row[2]=ix.label[2][4]; row[3]=ix.label[3][4];
        } else row[2]=ix.label[4][5];
        for(int I=0;I<np;++I) {
            bool available[N]{};
            for(int k:ix.rest[I]) available[k]=true;
            bool found=false;
            for(int t=0;t<bases && !found;++t) {
                int a=ix.a[row[t]],b=ix.b[row[t]];
                if(!available[a] || !available[b]) continue;
                // At N=6 choose as third row one from the next cyclic pair.
                // This needs just six distinct row triples.
                int c=2*((t+1)%3);
                if constexpr(N==6) {
                    if(!available[c]) ++c;
                    if(!available[c]) continue;
                    inner[I]=2*t+(c%2);
                }
                base[I]=t;
                int order[N-2]{};
                order[N-4]=a; order[N-3]=b;
                if constexpr(N==6) order[1]=c;
                for(int j:ix.rest[I])
                    if(j!=a && j!=b && (N==5 || j!=c)) outer[I]=order[0]=j;
                int inversions=0;
                for(int i=0;i<N-2;++i) for(int j=i+1;j<N-2;++j)
                    inversions+=order[i]>order[j];
                sign[I]=inversions%2?-1:1;
                found=true;
            }
            check(found);
        }
        if constexpr(N==6) {
            int label[N][N][N]{},k=0;
            for(int i=0;i<N;++i) for(int j=i+1;j<N;++j) for(int l=j+1;l<N;++l) {
                label[i][j][l]=k;
                triples[k][0]=i; triples[k][1]=j; triples[k][2]=l;
                ++k;
            }
            check(k==20);
            for(int J=0;J<np;++J) for(int v=0;v<4;++v) {
                auto& b=ix.rest[J];
                face[J][v]=label[b[v==0]][b[1+(v<2)]][b[2+(v<3)]];
            }
        }
    }
};
// Function-local static avoids any ordering dependence with ix.
static const Faces& faces() { static const Faces f; return f; }
struct Factors {
    Overlap o;
    Poly two[bases][np];
    Poly three[N==6?6:1][N==6?20:1];
};
// Multiplication by a bilinear needs at most four terms per coefficient.
// Use a fixed accumulation order; no inversion, SVD cut, or cancellation test.
template<int sign>
static inline void extend(Poly& out,const Bilinear& a,const Poly& b) {
    #pragma GCC unroll 3
    for(int i=0;i<3;++i) {
        #pragma GCC unroll 3
        for(int j=0;j<3;++j) {
            C v=a.v[0][0]*b.v[i][j];
            if(i) v+=a.v[1][0]*b.v[i-1][j];
            if(j) v+=a.v[0][1]*b.v[i][j-1];
            if(i && j) v+=a.v[1][1]*b.v[i-1][j-1];
            if constexpr(sign==0) out.v[i][j]=v;
            else if constexpr(sign>0) out.v[i][j]+=v;
            else out.v[i][j]=out.v[i][j]-v;
        }
    }
}
static inline void det3(Poly& d,const Bilinear* row,const Poly* two,const int* col) {
    extend<0>(d,row[col[0]],two[ix.label[col[1]][col[2]]]);
    extend<-1>(d,row[col[1]],two[ix.label[col[0]][col[2]]]);
    extend<1>(d,row[col[2]],two[ix.label[col[0]][col[1]]]);
}
static void factor(Factors& f,const Faces& plan) {
    for(int h=0;h<bases;++h) {
        int i=ix.a[plan.row[h]],j=ix.b[plan.row[h]];
        for(int J=0;J<np;++J) {
            int k=ix.a[J],l=ix.b[J];
            Poly d{};
            wedge(d,f.o[i][k],f.o[j][l],f.o[i][l],f.o[j][k],1.);
            f.two[h][J]=d;
        }
    }
    if constexpr(N==6) {
        for(int p=0;p<6;++p) for(int q=0;q<20;++q) {
            int k=2*((p/2+1)%3)+p%2;
            det3(f.three[p][q],f.o[k],f.two[p/2],plan.triples[q]);
        }
    }
}
static inline void fast_minor(Poly& d,const Factors& f,const Faces& plan,int I,int J) {
    const auto& row=f.o[plan.outer[I]];
    const auto& b=ix.rest[J];
    if constexpr(N==5) {
        det3(d,row,f.two[plan.base[I]],b);
    } else {
        const auto& three=f.three[plan.inner[I]];
        const auto& c=plan.face[J];
        extend<0>(d,row[b[0]],three[c[0]]);
        extend<-1>(d,row[b[1]],three[c[1]]);
        extend<1>(d,row[b[2]],three[c[2]]);
        extend<-1>(d,row[b[3]],three[c[3]]);
    }
    // Row-permutation sign is folded into the extraction weight below.
}

// Compute both the ordinary and the ket-conjugated dot products from
// the same four real dot products rr,ii,ir,ri.
struct Both {
    V rr{},ii{},ir{},ri{};
    inline void push(C a,C b) {
        rr+=a.r*b.r; ii+=a.i*b.i; ir+=a.i*b.r; ri+=a.r*b.i;
    }
    inline C ordinary() const { return {rr-ii,ir+ri}; }
    inline C reversed() const { return {rr+ii,ir-ri}; }
};
static void overlaps(Factors* f,const Slater& l,const Slater& r) {
    for(int i=0;i<N;++i) for(int j=0;j<N;++j)
        for(int x=0;x<2;++x) for(int z=0;z<2;++z) {
            Both s,t;
            for(int k=0;k<N;++k) {
                auto a=l.p[0][k][i+N*x],b=l.p[1][k][i+N*x];
                auto c=r.p[0][k][j+N*z],d=r.p[1][k][j+N*z];
                s.push(a,c); s.push(b,d);
                t.push(a,d); t.push(b,c);
            }
            f[0].o[i][j].v[x][z]=s.ordinary();
            f[1].o[i][j].v[x][z]=t.ordinary();
            f[2].o[i][j].v[x][z]=s.reversed();
            f[3].o[i][j].v[x][z]=t.reversed();
        }
}
static void vertex(Poly& q,Poly& conjugated,const Removal& l,const Removal& r,
                   int I,int J,int start,int end) {
    for(int x=0;x<3;++x) {
        Both u,v,w;
        for(int k=start;k<end;++k) {
            const auto& a=l.coeff[I][k][x];
            const auto& b=r.coeff[J][k];
            u.push(a,b[0]); v.push(a,b[1]); w.push(a,b[2]);
        }
        q.v[x][0]=u.ordinary(); q.v[x][1]=v.ordinary(); q.v[x][2]=w.ordinary();
        conjugated.v[x][0]=u.reversed();
        conjugated.v[x][1]=v.reversed();
        conjugated.v[x][2]=w.reversed();
    }
}
static inline void interaction(V* k,const Poly& direct,const Poly& exchanged,
                               const Poly& even,const Poly& odd,double weight) {
    // Exchanging up and down negates the even orbital pair vertex. It
    // leaves the odd orbital pair vertex invariant. The bra is unchanged.
    Poly sum,diff;
    for(int i=0;i<3;++i) for(int j=0;j<3;++j) {
        sum.v[i][j]=direct.v[i][j]+exchanged.v[i][j];
        diff.v[i][j]=direct.v[i][j]-exchanged.v[i][j];
    }
    extract(k,diff,even,weight);
    extract(k,sum,odd,weight);
}
static void kinetic(Result& out,const Factors* f,const Faces& plan,
                    const Poly* minor,int I,int J,double scale) {
    // One Laplace expansion suffices for G. For the directional derivative
    // along -h X choose one companion per row; differentiate each row once.
    int i=ix.a[I],j=ix.b[I],k=ix.a[J],l=ix.b[J];
    bool both=(i%2==0 && j==i+1);
    bool last=(N%2!=0 && i==N-2 && j==N-1);
    if(!both && !last) return;
    for(int e=0;e<4;++e) {
        if(I==plan.row[0]) extract(out.data(),minor[e],f[e].two[0][J],scale);
        const auto& o=f[e].o;
        const auto& x=f[e^1].o;
        Poly t{};
        if(both) wedge(t,x[i][k],o[j][l],x[i][l],o[j][k],1.);
        wedge(t,o[i][k],x[j][l],o[i][l],x[j][k],1.);
        extract(out.data()+4,minor[e],t,-h*scale);
    }
}
static Result fast_contract(const Prepared& l,const Prepared& r) {
    const auto& plan=faces();
    Factors f[4];
    overlaps(f,l.state,r.state);
    for(auto& a:f) factor(a,plan);
    Result out{};
    for(int I=0;I<np;++I) for(int J=0;J<np;++J) {
        int exponent=ix.a[I]+ix.b[I]+ix.a[J]+ix.b[J];
        double scale=(exponent%2?-.25:.25)*plan.sign[I]; // X and conjugation
        Poly m[4],even[2],odd[2];
        for(int e=0;e<4;++e) fast_minor(m[e],f[e],plan,I,J);
        kinetic(out,f,plan,m,I,J,scale);
        vertex(even[0],even[1],l.removal,r.removal,I,J,0,2*N-1);
        vertex(odd[0],odd[1],l.removal,r.removal,I,J,2*N-1,nr);
        interaction(out.data()+4,m[0],m[1],even[0],odd[0],scale);
        interaction(out.data()+4,m[2],m[3],even[1],odd[1],scale);
    }
    return out;
}
