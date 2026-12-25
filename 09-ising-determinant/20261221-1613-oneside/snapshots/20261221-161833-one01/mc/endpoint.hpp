// One-sided propagation. Let T convert one-particle (+,-) to (up,down).
// Histories store P_i=U_i T. The overlap blocks S=P_i^dag X^e P_j represent
// the full propagator in the x-spin basis. D(x) is the uniform spinor Slater.
// H acts on the external bra or the external ket, never on an intermediate state.
static_assert(N==5);

struct Endpoints { Result left{},right{}; };
static double pair_weight(int I,int J) {
    int i=ix.a[I],j=ix.b[I],a=ix.a[J],b=ix.b[J];
    if(i+j!=a+b) return 0.;
    // Ordered up/down projector, not a normalized exterior-pair projector.
    return v1*pair_y(i,j,true)*pair_y(a,b,true)/pair_norm2(i+j,true);
}
static Endpoints external(const Slater& bra,const Slater& ket,bool exchange,bool conjugate) {
    // bra is already conjugated. O(x,z)=S++ + x S-+ + z S+- + xz S--.
    Overlap o{};
    for(int i=0;i<N;++i) for(int j=0;j<N;++j)
        for(int x=0;x<2;++x) for(int z=0;z<2;++z)
            for(int f=0;f<2;++f) for(int k=0;k<N;++k) {
                C r=ket.p[f^int(exchange)][k][j+z*N];
                if(conjugate) r.i=-r.i;
                o[i][j].v[x][z]+=bra.p[f][k][i+x*N]*r;
            }
    Wedge d{};
    for(int I=0;I<np;++I) for(int J=0;J<np;++J) {
        int i=ix.a[I],j=ix.b[I],k=ix.a[J],l=ix.b[J];
        wedge(d[I][J],o[i][k],o[j][l],o[i][l],o[j][k],1.);
    }
    Endpoints out;
    for(int I=0;I<np;++I) for(int J=0;J<np;++J) {
        double sign=(ix.a[I]+ix.b[I]+ix.a[J]+ix.b[J])%2?-1.:1.;
        Poly m=complementary(o,d,I,J);
        if(I==0) extract(out.left.data(),m,d[I][J],sign);
        // A uniform spinor has zero singlet amplitude. In the odd orbital
        // channel the removed pair gives (1-x^2) on D(x) and an up/up
        // minus down/down wedge in the +/- basis on the propagated state.
        // These two wedges are exactly d[x^0] and d[x^2]. For the reversed
        // insertion interchange rows and columns and exchange x with z.
        Poly left{},right{};
        for(int p=0;p<np;++p) {
            double a=pair_weight(I,p),b=pair_weight(J,p);
            if(a!=0) for(int z=0;z<3;++z)
                left.v[0][z]+=(d[p][J].v[0][z]-d[p][J].v[2][z])*a;
            if(b!=0) for(int x=0;x<3;++x)
                right.v[x][0]+=(d[I][p].v[x][0]-d[I][p].v[x][2])*b;
        }
        for(int k=0;k<3;++k) {
            left.v[2][k]=left.v[0][k]*(-1.);
            right.v[k][2]=right.v[k][0]*(-1.);
        }
        extract(out.left.data()+4,m,left,sign);
        extract(out.right.data()+4,m,right,sign);
    }
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
        int k=2*i+j;
        out.right[k]=out.left[k];
        out.left[4+k]-=out.left[k]*(h*(N-4*i));
        out.right[4+k]-=out.right[k]*(h*(N-4*j));
    }
    return out;
}
static Result one_pair(const Slater& bra,const Slater& ket) {
    Result out{};
    // H is real. Averaging the ket and its conjugate then taking the real
    // part replaces both histories by their real parts on the Slater space.
    for(bool e:{false,true}) for(bool c:{false,true}) {
        auto m=external(bra,ket,e,c);
        add(out,m.left,.125);
        add(out,m.right,.125);
    }
    return out;
}
static Result endpoint_control(const Slater& ket) {
    // A_i=V^dag U_i V and C_i=V^dag U_i H V, both real-symmetrized.
    return external(pack(initial()),ket,false,false).right;
}

// Synthetic independent check: explicitly compose the two single-particle
// matrices in the original up/down basis, then use the frozen DFT+Wick test
// of the ordinary external bra insertion. Never called with physical paths.
static Prop compose_test(const Prop& l,const Prop& r,bool exchange,bool conjugate) {
    Prop y{};
    for(int i=0;i<N;++i) for(int j=0;j<2*N;++j) {
        Z u{},d{};
        for(int f=0;f<2;++f) for(int k=0;k<N;++k) {
            Z a=r[f^int(exchange)][k][j];
            if(conjugate) a=std::conj(a);
            u+=std::conj(l[f][k][i])*a;
            d+=std::conj(l[f][k][i+N])*a;
        }
        y[0][i][j]=is2*(u+d);
        y[1][i][j]=is2*(u-d);
    }
    return y;
}
static void external_test() {
    auto trial=pack(initial());
    agree(one_pair(trial,trial),analytic_trial());
    // Noncommuting manufactured propagators exercise both endpoint choices.
    auto a=synthetic(3),b=synthetic(9);
    auto l=pack(a),r=pack(b);
    reverse_phase(l);
    Flat mean{};
    for(bool e:{false,true}) for(bool c:{false,true}) {
        auto left=wick_test(initial(),compose_test(a,b,e,c));
        auto right=wick_test(initial(),compose_test(b,a,e,c));
        // In the conjugate case reversed gives the transpose, without an
        // adjoint. The real-part DFT comparison is the same in either case.
        std::swap(right[1],right[2]); std::swap(right[5],right[6]);
        auto m=external(l,r,e,c);
        agree(m.left,left,2e-9);
        agree(m.right,right,2e-9);
        for(int k=0;k<8;++k) mean[k]+=(left[k]+right[k])/8;
    }
    agree(one_pair(l,r),mean,2e-9);
    auto flipped=initial();
    flipped[1][0][0]*=-1.; flipped[1][1][1]*=-1.;
    auto test=external(trial,pack(flipped),false,false);
    for(int lane=0;lane<lanes;++lane) {
        check(std::abs(test.left[0][lane])<2e-12);
        check(std::abs(test.left[4][lane]+v1/2)<2e-12);
    }
    // Pure transverse propagation commutes with X. Check the exact finite
    // product against both sides of the analytic two-trial matrix directly.
    auto p=initial();
    transverse(p,dt);
    auto end=analytic_trial();
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
        int k=2*i+j;
        double a=std::exp(2*(N-4*i)*h*dt),b=std::exp(2*(N-4*j)*h*dt);
        end[k]*=a;
        end[k+4]*=.5*(a+b);
    }
    agree(one_pair(pack(p),pack(p)),end);
}
