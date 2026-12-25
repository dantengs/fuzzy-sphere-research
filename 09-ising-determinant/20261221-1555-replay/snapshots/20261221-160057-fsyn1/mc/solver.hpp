static constexpr int edges=blocks*(blocks-1)/2, batches=width/lanes;
// Fixed balanced pair design shared across times, levels and all deletions.
// The same inner product kernel acts on every pair of independent blocks.
static constexpr int matchings=4;
static_assert(width%lanes==0 && batches%matchings==0);
using History=std::array<std::array<Prop,levels>,nt>;
using Controls=std::array<std::array<Result,levels>,nt>;
using Edge=std::array<std::array<std::array<Flat,2>,4>,nt>; // [time,ff/fc/cf/cc,control/residual,entry]
static History simulate(int id,const Model& model) {
    std::mt19937_64 gen(seed+id);
    std::uniform_int_distribution<int> uniform(0,179);
    Prop fine=initial(),coarse=fine;
    History result{};
    for(int k=0;k<fine_steps;k+=2) {
        Draw a{},b{},c{};
        for(int j=0;j<int(model.fields.size());++j) {
            a[j]=quantile(uniform(gen));
            b[j]=quantile(uniform(gen));
            c[j]=a[j]+b[j];
        }
        bool rev=gen()&1;
        step(fine,model,a,rev,dt);
        step(fine,model,b,gen()&1,dt);
        step(coarse,model,c,rev,2*dt);
        if((k+2)%24==0) {
            int t=(k+2)/24-1;
            result[t]={fine,coarse};
            // Multiplication of all columns by exp(-c tau/N) gives exp(-c tau).
            double scale=std::exp(-model.scalar*(k+2)*dt/N);
            for(auto& level:result[t]) for(auto& spin:level)
                for(auto& row:spin) for(auto& v:row) v*=scale;
        }
    }
    return result;
}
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
// T=[D,D2], a=T^dag Y, u=T^dag H Y, h0=T^dag H T.
// G_cv=a_L^t a_R and K_cv=a_L^t u_R+u_L^t a_R-a_L^t h0 a_R.
// Subtracting these terms leaves exactly the (I-TT^dag) bilinear on both
// sides. No spectral data, variational completion or assumption of closure.
static Result control(const Result& l,const Result& r) {
    const auto ht=analytic_trial();
    Result out{};
    for(int i=0;i<2;++i) for(int j=0;j<2;++j) for(int a=0;a<2;++a) {
        int k=2*i+j,p=2*a+i,q=2*a+j;
        out[k]+=l[p]*r[q];
        out[4+k]+=l[p]*r[4+q]+l[4+p]*r[q];
        for(int b=0;b<2;++b) out[4+k]-=l[p]*ht[4+2*a+b]*r[2*b+j];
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
    // A trial at either end makes the projected residual zero. Verify gather
    // and both matrix products independently on distinct samples in each lane.
    History sample[lanes]{};
    for(int i=0;i<lanes;++i) sample[i][0][0]=synthetic(i+9);
    Prepared trial{pack(initial())}, y{gather(sample,0,0)};
    prepare(trial);
    prepare(y);
    const auto left=contract(trial,trial,false), right=contract(trial,y,false);
    auto cv=control(left,right);
    auto two=control(right,right);
    for(int l=0;l<lanes;++l) {
        auto expected=wick_test(initial(),sample[l][0][0]);
        for(int k=0;k<8;++k) check(std::abs(cv[k][l]-expected[k])<2e-9);
        double a[2][2]{},b[2][2]{},ht[2][2]{};
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            a[i][j]=right[2*i+j][l]; b[i][j]=right[4+2*i+j][l];
            ht[i][j]=left[4+2*i+j][l];
        }
        for(int i=0;i<2;++i) for(int j=0;j<2;++j) {
            double g=0,k=0;
            for(int m=0;m<2;++m) {
                g+=a[m][i]*a[m][j];
                k+=a[m][i]*(b[m][j]-ht[m][0]*a[0][j]-ht[m][1]*a[1][j])+b[m][i]*a[m][j];
            }
            check(std::abs(two[2*i+j][l]-g)<1e-10 && std::abs(two[4+2*i+j][l]-k)<1e-10);
        }
    }
}
static Edge edge(int a,int b,const Grid& grid,const std::vector<History>& raw,
                 const std::vector<Controls>& cv,const std::vector<Controls>& means) {
    Edge out{};
    for(int t=0;t<nt;++t) {
        Result residual[4]{};
        for(int p=0;p<batches;++p) {
            int i=a*batches+p;
            Prepared l[2];
            for(int u=0;u<2;++u) {
                l[u].state=gather(&raw[i*lanes],t,u);
                reverse_phase(l[u].state);
                prepare(l[u]);
            }
            for(int d=0;d<matchings;++d) {
                int j=b*batches+(p+d*(batches/matchings))%batches;
                for(int v=0;v<2;++v) {
                    auto r=gather(&raw[j*lanes],t,v);
                    for(int u=0;u<2;++u) {
                        auto& sum=residual[2*u+v];
                        add(sum,projected(l[u],r,grid));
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
static void benchmark(const Grid& grid,int team) {
    // Time only a fixed workload of deterministic, nonphysical test matrices.
    int reps=team*8;
    auto start=Clock::now();
    std::vector<Flat> outputs(reps);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<reps;++i) {
        Prepared l{pack(synthetic(i+3))};
        reverse_phase(l.state);
        prepare(l);
        outputs[i]=average(projected(l,pack(synthetic(i+5)),grid),lanes);
    }
    double seconds=elapsed(start);
    for(const auto& row:outputs) for(auto v:row) check(std::isfinite(v));
    std::ofstream meta("bench.json");
    meta.exceptions(std::ios::badbit|std::ios::failbit);
    meta<<std::setprecision(17)<<"{\"threads\":"<<team<<",\"synthetic_pairs\":"<<reps*lanes
        <<",\"elapsed_s\":"<<seconds<<",\"rotations_per_pair\":"<<grid.size()
        <<",\"production_pair_calls\":"<<int64_t(edges)*nt*4*width*matchings<<"}\n";
    meta.close();
}
#include "dispatch.hpp"
