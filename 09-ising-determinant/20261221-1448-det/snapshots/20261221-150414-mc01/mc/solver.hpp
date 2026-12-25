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
static bool progress(int done) {
    std::ofstream out(".progress.tmp");
    out<<done<<" "<<edges<<"\n";
    out.close();
    return out && std::rename(".progress.tmp","progress")==0;
}
static void run(const std::string& cmd) {
    auto begin=Clock::now();
    const Model model;
    const auto grid=haar();
    selftest(model,grid);
    control_test();
    if(cmd=="--check") return;
    int team=0;
    #pragma omp parallel
    {
        #pragma omp single
        team=omp_get_num_threads();
    }
    if(cmd=="--bench") { benchmark(grid,team); return; }
    check(cmd=="raw.bin");
    check(progress(0));
    std::vector<History> raw(paths);
    std::vector<Controls> cv(paths/lanes),means(blocks);
    Prepared trial{pack(initial())};
    prepare(trial);
    auto start=Clock::now();
    #pragma omp parallel for schedule(static)
    for(int i=0;i<paths;++i) raw[i]=simulate(i,model);
    auto propagated=Clock::now();
    static_assert(sizeof(History)==nt*levels*4*N*N*sizeof(Z));
    std::ofstream histories(cmd+".paths",std::ios::binary);
    histories.exceptions(std::ios::badbit|std::ios::failbit);
    histories.write(reinterpret_cast<const char*>(raw.data()),paths*sizeof(History));
    histories.close();
    for(const auto& y:raw) for(const auto& time:y) for(const auto& level:time)
        for(const auto& spin:level) for(const auto& row:spin) for(Z z:row)
            check(std::isfinite(z.real()) && std::isfinite(z.imag()));
    auto saved=Clock::now();
    #pragma omp parallel for schedule(static)
    for(int i=0;i<paths/lanes;++i) {
        for(int t=0;t<nt;++t) for(int l=0;l<levels;++l) {
            Prepared y{gather(&raw[i*lanes],t,l)};
            prepare(y);
            cv[i][t][l]=contract(trial,y,false);
        }
    }
    for(int i=0;i<blocks;++i) means[i]=block_mean(&cv[i*batches]);
    std::vector<std::pair<int,int>> pairs;
    for(int a=0;a<blocks;++a) for(int b=a+1;b<blocks;++b) pairs.emplace_back(a,b);
    check(pairs.size()==edges);
    static_assert(sizeof(Edge)==nt*4*2*8*sizeof(double));
    std::ofstream out(cmd,std::ios::binary);
    check(out.good());
    int done=0;
    bool intact=true;
    auto controls=Clock::now();
    #pragma omp parallel for schedule(dynamic,1)
    for(int q=0;q<edges;++q) {
        const auto [a,b]=pairs[q];
        Edge v=edge(a,b,grid,raw,cv,means);
        bool finite=true;
        for(const auto& time:v) for(const auto& level:time)
            for(const auto& part:level) for(double x:part) finite&=std::isfinite(x);
        #pragma omp critical
        {
            out.seekp(q*sizeof(Edge));
            out.write(reinterpret_cast<const char*>(&v),sizeof(v));
            out.flush();
            ++done;
            intact=finite && out.good() && intact;
            if(done%8==0 || done==edges) intact=progress(done) && intact;
        }
    }
    out.close();
    check(intact && done==edges && out.good());
    rusage r{};
    check(getrusage(RUSAGE_SELF,&r)==0);
    std::ofstream meta(cmd+".json");
    meta.exceptions(std::ios::badbit|std::ios::failbit);
    meta<<std::setprecision(17)<<"{\"N\":"<<N<<",\"Ne\":"<<N<<",\"h\":"<<h<<",\"V0\":"<<v0<<",\"V1\":"<<v1
        <<",\"paths\":"<<paths<<",\"blocks\":"<<blocks<<",\"width\":"<<width<<",\"seed\":"<<seed
        <<",\"threads\":"<<team<<",\"identity_scalar\":"<<model.scalar<<",\"dt\":"<<dt
        <<",\"rotations\":"<<grid.size()<<",\"channels\":"<<model.fields.size()
        <<",\"matchings\":"<<matchings<<",\"edges\":"<<done
        <<",\"setup_s\":"<<std::chrono::duration<double>(start-begin).count()
        <<",\"propagate_s\":"<<std::chrono::duration<double>(propagated-start).count()
        <<",\"save_histories_s\":"<<std::chrono::duration<double>(saved-propagated).count()
        <<",\"controls_s\":"<<std::chrono::duration<double>(controls-saved).count()
        <<",\"project_s\":"<<elapsed(controls)<<",\"solver_s\":"<<elapsed(begin)
        <<",\"maxrss_kib\":"<<r.ru_maxrss<<"}\n";
    meta.close();
}
