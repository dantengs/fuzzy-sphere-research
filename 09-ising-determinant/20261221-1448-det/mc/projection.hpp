// For N particles in two copies of spin (N-1)/2, |M| <= floor(N^2/4)
// by filling the highest orbitals twice. Total spin is always integral.
// The two periodic sums isolate M=M'=0 exactly. d^J_00(theta) is P_J(cos theta).
static constexpr int lmax=N*N/4, period=lmax+1, ng=(period+1)/2;
struct Node { M rot{}; double weight=0; };
using Grid=std::vector<Node>;
static double binom(int a,int b) {
    if(b<0 || b>a) return 0.;
    double z=1;
    for(int k=0;k<b;++k) z*=double(a-k)/(k+1);
    return z;
}

static M orbital(double alpha,double t,double gamma) {
    // Spin-s is the normalized symmetric power of the 2x2 spinor rotation.
    // Ascending weight order: (low, high) transforms by [[c,s],[-s,c]].
    double c=std::sqrt((1+t)/2),sn=std::sqrt((1-t)/2);
    M r{};
    constexpr int d=N-1;
    for(int i=0;i<N;++i) for(int j=0;j<N;++j) {
        double v=0;
        for(int k=std::max(0,i-j);k<=std::min(i,d-j);++k) {
            // k raised from the d-j low spinors; i-k retained from j high.
            v+=binom(d-j,k)*binom(j,i-k)*std::pow(c,d-j-k+i-k)
                *std::pow(-sn,k)*std::pow(sn,j-i+k);
        }
        v*=std::sqrt(binom(d,j)/binom(d,i));
        r[i][j]=v*std::polar(1.,-alpha*(i-d*.5)-gamma*(j-d*.5));
    }
    check(norm(combine(mul(adj(r),r),1.,ident(),-1.))<5e-12);
    return r;
}
static Grid haar() {
    const double pi=std::acos(-1.);
    Grid grid;
    std::array<double,lmax+1> moments{};
    for(int g=0;g<ng;++g) {
        double x=std::cos(pi*(g+.75)/(ng+.5)), dp=0;
        for(int it=0;it<=20;++it) {
            double a=0,b=1;
            for(int k=1;k<=ng;++k) {
                double t=((2*k-1)*x*b-(k-1)*a)/k;
                a=b; b=t;
            }
            dp=ng*(a-x*b)/(1-x*x);
            if(std::abs(b)<1e-14) break;
            check(it<20);
            x-=b/dp;
        }
        // Gauss-Legendre weight for the normalized Haar measure dx/2.
        double w=1/((1-x*x)*dp*dp);
        for(int k=0;k<=lmax;++k) moments[k]+=w*std::pow(x,k);
        for(int i=0;i<period;++i) for(int j=0;j<period;++j)
            grid.push_back({orbital(2*pi*i/period,x,2*pi*j/period),w/(period*period)});
    }
    for(int k=0;k<=lmax;++k)
        check(std::abs(moments[k]-(k%2?0.:1./(k+1)))<5e-13);
    return grid;
}
