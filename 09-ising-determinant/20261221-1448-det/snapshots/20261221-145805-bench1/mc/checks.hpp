// Analytic coherent-spin limit. The interaction kernel is
// V1(2N-3)/2 * (1-x^2)(1-z^2)(1+xz)^(N-2) between uniform spinors.
static Flat analytic_trial() {
    double e=.5*v1*(2*N-3);
    return {1.,0.,0.,1., e-N*h,-e/std::sqrt(np),-e/std::sqrt(np),
            e*(1.+binom(N-2,2))/np-(N-4)*h};
}
static Prop synthetic(int label) {
    auto p=initial();
    for(int f=0;f<2;++f) for(int i=0;i<N;++i) for(int j=0;j<2*N;++j) {
        double t=(1+label)*.27+(i+1)*(j+3)*.75+(f+1)*(j+1)*.19;
        p[f][i][j]+=.08*Z(std::sin(t),std::cos(t*(i+2)));
    }
    return p;
}

// Test only: recover trial coefficients on a circle via a DFT. Check K by
// Wick contractions using a nonsingular synthetic transition density. No
// sampled determinant is ever passed to this independent reference routine.
static Flat wick_test(const Prop& left,const Prop& right) {
    using Rect=std::array<std::array<Z,N>,2*N>;
    std::array<Z,8> accum{};
    const double radius=.42;
    for(int ax=0;ax<=N;++ax) for(int az=0;az<=N;++az) {
        const double angle=2*std::acos(-1.)/(N+1);
        Z x=std::polar(radius,ax*angle),z=std::polar(radius,az*angle);
        Rect l{},r{};
        for(int f=0;f<2;++f) for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
            l[2*i+f][j]=std::conj(left[f][i][j])+x*std::conj(left[f][i][j+N]);
            r[2*i+f][j]=right[f][i][j]+z*right[f][i][j+N];
        }
        M a{},inv=ident();
        for(int i=0;i<N;++i) for(int j=0;j<N;++j) for(int k=0;k<2*N;++k)
            a[i][j]+=l[k][i]*r[k][j];
        Z det=1.;
        for(int i=0;i<N;++i) {
            int p=i;
            for(int j=i+1;j<N;++j) if(std::abs(a[j][i])>std::abs(a[p][i])) p=j;
            if(p!=i) { std::swap(a[p],a[i]); std::swap(inv[p],inv[i]); det=-det; }
            Z pivot=a[i][i];
            check(std::abs(pivot)>1e-7);
            det*=pivot;
            for(int k=0;k<N;++k) { a[i][k]/=pivot; inv[i][k]/=pivot; }
            for(int j=0;j<N;++j) if(j!=i) {
                Z f=a[j][i];
                for(int k=0;k<N;++k) { a[j][k]-=f*a[i][k]; inv[j][k]-=f*inv[i][k]; }
            }
        }
        Z d[2*N][2*N]{};
        for(int i=0;i<2*N;++i) for(int j=0;j<2*N;++j)
            for(int k=0;k<N;++k) for(int t=0;t<N;++t)
                d[i][j]+=r[i][k]*inv[k][t]*l[j][t];
        Z e{};
        for(int i=0;i<N;++i) e-=h*(d[2*i+1][2*i]+d[2*i][2*i+1]);
        for(int u=0;u<N;++u) for(int v=0;v<N;++v) for(int i=0;i<N;++i) {
            int j=u+v-i;
            if(j<0 || j>=N) continue;
            for(bool odd:{false,true}) {
                double q=pair_norm2(u+v,odd);
                if(!q) continue;
                e+=(odd?v1:v0)*pair_y(u,v,odd)*pair_y(i,j,odd)/q
                   *(d[2*i][2*u]*d[2*j+1][2*v+1]-d[2*i][2*v+1]*d[2*j+1][2*u]);
            }
        }
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            Z f=det/((i?x*x*std::sqrt(np):Z(1))*(j?z*z*std::sqrt(np):Z(1)));
            accum[2*i+j]+=f; accum[4+2*i+j]+=f*e;
        }
    }
    Flat result{};
    for(int k=0;k<8;++k) result[k]=accum[k].real()/((N+1)*(N+1));
    return result;
}
static void agree(const Result& x,const Flat& expected,double tol=2e-10) {
    for(int i=0;i<8;++i) for(int l=0;l<lanes;++l)
        check(std::abs(x[i][l]-expected[i])<tol*(1+std::abs(expected[i])));
}
static void selftest(const Model& model,const Grid& grid) {
    constexpr int moments[8]={1,0,1,0,3,0,15,0};
    for(int p=0;p<=7;++p) {
        int sum=0;
        for(int x=0;x<180;++x) {
            int q=1; for(int i=0;i<p;++i) q*=quantile(x);
            sum+=q;
        }
        check(sum==180*moments[p]);
    }
    auto t=initial();
    Prepared trial{pack(t)};
    prepare(trial);
    agree(contract(trial,trial,false),analytic_trial());
    agree(projected(trial,trial.state,grid),analytic_trial());
    step(t,model,Draw{},false,dt);
    Prepared free{pack(t)};
    prepare(free);
    auto exact=analytic_trial();
    for(int k=0;k<8;++k) exact[k]*=std::exp((N-4*(k%2))*h*dt);
    agree(contract(trial,free,false),exact);
    const auto a=synthetic(1),b=synthetic(2);
    Prepared left{pack(a)},right{pack(b)};
    prepare(left); prepare(right);
    reverse_phase(left);
    agree(contract(left,right,false),wick_test(a,b));
    // Probe the nontrivial action of X and orbital rotations separately.
    auto p=projected(left,right.state,grid);
    auto reflected=right.state;
    std::swap(reflected.p[0],reflected.p[1]);
    agree(projected(left,reflected,grid),average(p,lanes));
    auto rotated=rotate(right.state,orbital(.467,.274,-1.15));
    agree(projected(left,rotated,grid),average(p,lanes));
    reverse_phase(right); reverse_phase(left);
    auto transposed=average(p,lanes);
    std::swap(transposed[1],transposed[2]); std::swap(transposed[5],transposed[6]);
    agree(projected(right,left.state,grid),transposed);
}
