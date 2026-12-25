static constexpr int edges=blocks*(blocks-1)/2, batches=width/lanes;
// Fixed balanced pair design shared across times, levels and all deletions.
// The same inner product kernel acts on every pair of independent blocks.
static constexpr int matchings=4;
static_assert(width%lanes==0 && batches%matchings==0);
using History=std::array<std::array<Prop,levels>,nt>;
using Controls=std::array<std::array<Result,levels>,nt>;
using Edge=std::array<std::array<std::array<Flat,2>,4>,nt>; // [time,ff/fc/cf/cc,control/residual,entry]
static Slater gather(const History* first,int t,int level) {
    Slater s;
    for(int f=0;f<2;++f) for(int i=0;i<N;++i) for(int j=0;j<2*N;++j)
        for(int k=0;k<lanes;++k) {
            auto z=first[k][t][level][f][i][j];
            s.p[f][i][j].r[k]=z.real();
            s.p[f][i][j].i[k]=z.imag();
        }
    return s;
}
// V=[D,D2]. The trial projection is at the junction of the half paths.
// For A_i=Re(V^dag U_i V), C_i=Re(V^dag U_i H V) the exact control is
// G=A_i^t A_j, K=(C_i^t A_j + A_i^t C_j)/2. Its complete cross-block mean
// is available analytically, while only the residual uses the fixed shifts.
static Result control(const Result& l,const Result& r) {
    Result out{};
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) for(int a=0;a<2;++a) {
        int k=2*i+j,p=2*a+i,q=2*a+j;
        out[k]+=l[p]*r[q];
        out[4+k]+=.5*(l[p]*r[4+q]+l[4+p]*r[q]);
    }
    return out;
}
static Controls block_mean(const Controls* first) {
    Controls avg{};
    for(int t=0;t<nt;++t) for(int l=0;l<levels;++l) {
        Result sum{};
        for(int p=0;p<batches;++p) add(sum,first[p][t][l]);
        Flat mean=average(sum,width);
        for(int k=0;k<8;++k) avg[t][l][k]=V{}+mean[k];
    }
    return avg;
}
static void control_test() {
    History sample[lanes]{};
    for(int i=0;i<lanes;++i) sample[i][0][0]=synthetic(i+9);
    auto y=gather(sample,0,0);
    auto right=endpoint_control(y);
    auto left=endpoint_control(pack(initial()));
    auto both=control(left,right);
    for(int l=0;l<lanes;++l) {
        auto expected=wick_test(initial(),compose_test(sample[l][0][0],initial(),false,false));
        auto ht=analytic_trial();
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            int k=2*i+j;
            double overlap=expected[2*j+i], insertion=expected[4+2*j+i];
            check(std::abs(right[k][l]-overlap)<2e-9);
            check(std::abs(right[k+4][l]-insertion)<2e-9);
            double z=ht[4+2*i]*right[j][l]+ht[5+2*i]*right[2+j][l];
            check(std::abs(both[k][l]-overlap)<2e-9);
            check(std::abs(both[4+k][l]-.5*(z+insertion))<2e-9);
        }
    }
}
static Edge edge(int a,int b,const std::vector<History>& raw,
                 const std::vector<Controls>& cv,const std::vector<Controls>& means) {
    Edge out{};
    for(int t=0;t<nt;++t) {
        Result residual[4]{};
        for(int p=0;p<batches;++p) {
            int i=a*batches+p;
            Slater l[2];
            for(int u=0;u<2;++u) {
                l[u]=gather(&raw[i*lanes],t,u);
                reverse_phase(l[u]);
            }
            for(int d=0;d<matchings;++d) {
                int j=b*batches+(p+d*(batches/matchings))%batches;
                for(int v=0;v<2;++v) {
                    auto r=gather(&raw[j*lanes],t,v);
                    for(int u=0;u<2;++u) {
                        auto& sum=residual[2*u+v];
                        add(sum,one_pair(l[u],r));
                        add(sum,control(cv[i][t][u],cv[j][t][v]),-1.);
                    }
                }
            }
        }
        for(int k=0;k<4;++k) {
            out[t][k][0]=average(control(means[a][t][k/2],means[b][t][k%2]),lanes);
            out[t][k][1]=average(residual[k],width*matchings);
        }
    }
    return out;
}
static void benchmark(int team) {
    int reps=team*256;
    auto start=Clock::now();
    std::vector<Flat> outputs(reps);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<reps;++i) {
        auto l=pack(synthetic(i+3));
        reverse_phase(l);
        outputs[i]=average(one_pair(l,pack(synthetic(i+5))),lanes);
    }
    double sec=elapsed(start);
    for(const auto& row:outputs) for(auto v:row) check(std::isfinite(v));
    std::ofstream meta("bench.json");
    meta.exceptions(std::ios::badbit|std::ios::failbit);
    meta<<std::setprecision(17)<<"{\"threads\":"<<team<<",\"synthetic_pairs\":"<<reps*lanes
        <<",\"elapsed_s\":"<<sec<<",\"rotations_per_pair\":0"
        <<",\"production_pair_calls\":"<<int64_t(edges)*nt*4*width*matchings<<"}\n";
    meta.close();
}
#include "dispatch.hpp"
