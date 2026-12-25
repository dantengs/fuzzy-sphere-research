static constexpr double value_tol=1e-10, speed_gate=1.05;
struct Difference {
    int64_t count=0,bits_changed=0;
    double largest=0,scaled=0;
    bool valid=true;
    void push(double x,double y) {
        ++count;
        bits_changed+=std::memcmp(&x,&y,sizeof(double))!=0;
        if(!std::isfinite(x) || !std::isfinite(y)) { valid=false; return; }
        double d=std::abs(x-y);
        largest=std::max(largest,d);
        scaled=std::max(scaled,d/std::max({1.,std::abs(x),std::abs(y)}));
    }
    void compare(const Result& a,const Result& b) {
        for(int i=0;i<8;++i) for(int l=0;l<lanes;++l) push(a[i][l],b[i][l]);
    }
    void compare(const Group& a,const Group& b) {
        for(std::size_t i=0;i<a.size();++i) compare(a[i],b[i]);
    }
    void compare(const Tile& a,const Tile& b) {
        for(int i=0;i<2;++i) for(int j=0;j<8;++j) push(a[i][j],b[i][j]);
    }
    bool pass() const { return valid && count>0 && scaled<=value_tol; }
    void write(std::ostream& out) const {
        out<<"{\"entries\":"<<count<<",\"bit_different\":"<<bits_changed
           <<",\"max_abs\":"<<largest<<",\"max_scaled\":"<<scaled
           <<",\"pass\":"<<(pass()?"true":"false")<<"}";
    }
};
static void synthetic_group(Work& w,int label) {
    History raw[lanes]{};
    for(int i=0;i<matchings;++i) {
        for(int l=0;l<lanes;++l) {
            int index=((label*matchings+i)*lanes+l)*2;
            raw[l][0][0]=synthetic(index+1);
            raw[l][0][1]=synthetic(index+2);
        }
        w.left[i].state=gather(raw,0,0);
        reverse_phase(w.left[i].state); prepare(w.left[i]);
        w.right[i]=gather(raw,0,1);
    }
}
static void equivalence(const Grid& grid) {
    Difference delta;
    Work w;
    synthetic_group(w,7);
    delta.compare(basic_group(w,grid),fast_group(w,grid));
    // Explicitly verify the reindexed complementary minors and all row signs.
    const auto& plan=faces();
    Factors f[4];
    overlaps(f,w.left[1].state,w.right[2]);
    for(auto& one:f) {
        factor(one,plan);
        for(int i=0;i<np;++i) for(int j=0;j<np;++j) {
            Poly m;
            fast_minor(m,one,plan,i,j);
            Poly ref=determinant<N-2>(one.o,ix.rest[i],ix.rest[j]);
            for(int x=0;x<3;++x) for(int z=0;z<3;++z) for(int b=0;b<lanes;++b) {
                delta.push(m.v[x][z].r[b]*plan.sign[i],ref.v[x][z].r[b]);
                delta.push(m.v[x][z].i[b]*plan.sign[i],ref.v[x][z].i[b]);
            }
        }
    }
    // Zero overlap with a nonzero pair insertion. Compare all entries,
    // including the conjugation and parity images, on a full rotation grid.
    Prepared trial{pack(initial())};
    prepare(trial);
    auto flipped=initial();
    flipped[1][0][0]*=-1.; flipped[1][1][1]*=-1.;
    auto flip=pack(flipped);
    Result r{};
    for(const auto& node:grid) {
        Prepared p{rotate(flip,node.rot)};
        prepare(p);
        add(r,fast_contract(trial,p),node.weight);
    }
    delta.compare(projected(trial,flip,grid),r);
    // Repeat the full matching and control loops on artificial path records.
    // The two-node synthetic grid only validates ordering and assembly here.
    const Grid small={{ident(),.37},{orbital(.93,-.46,.11),.63}};
    std::vector<History> raw(2*width);
    for(int i=0;i<2*width;++i) for(int t=0;t<nt;++t) for(int l=0;l<levels;++l)
        raw[i][t][l]=synthetic(3+4*i+2*t+l);
    std::vector<Controls> cv(2*batches),means(2);
    setup_controls(raw,cv,means);
    const Pairs pairs={{0,1}};
    for(int q=0;q<8;++q)
        delta.compare(compute(q,pairs,small,raw,cv,means),
                      fast_compute(q,pairs,small,raw,cv,means));
    check(delta.pass());
}

static void speed_test(const Grid& grid,int team) {
    // No field sampling. Every arm replays exactly the same manufactured
    // inputs using one whole matching group per thread and the full Haar grid.
    std::vector<Work> work(team);
    std::vector<Group> before(team),after(team);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<team;++i) synthetic_group(work[i],i+3);
    double timing[2][3]{};
    Difference delta;
    for(int trial=0;trial<3;++trial) {
        for(int arm=0;arm<2;++arm) {
            bool fast=(trial+arm)%2;
            auto start=Clock::now();
            #pragma omp parallel for schedule(static)
            for(int i=0;i<team;++i) {
                if(fast) after[i]=fast_group(work[i],grid);
                else before[i]=basic_group(work[i],grid);
            }
            timing[fast][trial]=elapsed(start);
        }
        for(int i=0;i<team;++i) delta.compare(before[i],after[i]);
    }
    auto meta=create("bench.json");
    meta<<"{\"N\":"<<N<<",\"threads\":"<<team<<",\"pairs_per_trial\":"<<team*16*lanes
        <<",\"rotations\":"<<grid.size()<<",\"baseline_s\":[";
    for(int a=0;a<2;++a) {
        if(a) meta<<"],\"optimized_s\":[";
        for(int b=0;b<3;++b) meta<<(b?",":"")<<timing[a][b];
        std::sort(timing[a],timing[a]+3);
    }
    double speed=timing[0][1]/timing[1][1];
    bool pass=delta.pass() && std::isfinite(speed) && speed>speed_gate;
    meta<<"],\"speedup\":"<<speed<<",\"synthetic\":";
    delta.write(meta);
    meta<<",\"pass\":"<<(pass?"true":"false")<<"}\n";
    meta.close();
    check(pass);
}

static void audit(const std::string& path) {
    const auto grid=haar();
    std::vector<History> raw(paths);
    auto hash=load_histories(raw,path);
    std::vector<Controls> cv(paths/lanes),means(blocks);
    setup_controls(raw,cv,means);
    auto pairs=block_pairs();
    constexpr int edge_id=173;
    Tile old[8]{},now[8]{};
    Group old_samples[8]{},now_samples[8]{};
    auto start=Clock::now();
    #pragma omp parallel for schedule(static)
    for(int t=0;t<8;++t) {
        int q=8*edge_id+t;
        Work work;
        inputs(work,q,0,pairs,raw);
        old_samples[t]=basic_group(work,grid);
        now_samples[t]=fast_group(work,grid);
        old[t]=compute(q,pairs,grid,raw,cv,means);
        now[t]=fast_compute(q,pairs,grid,raw,cv,means);
    }
    Difference group,tiles;
    for(int t=0;t<8;++t) {
        group.compare(old_samples[t],now_samples[t]);
        tiles.compare(old[t],now[t]);
    }
    auto meta=create("audit.json");
    meta<<"{\"N\":"<<N<<",\"histories_fnv64\":"<<hash<<",\"edge_id\":"<<edge_id
        <<",\"elapsed_s\":"<<elapsed(start)<<",\"path_group\":";
    group.write(meta);
    meta<<",\"tile\":";
    tiles.write(meta);
    const bool ok=group.pass() && tiles.pass();
    meta<<",\"pass\":"<<(ok?"true":"false")<<"}\n";
    meta.close();
    check(ok);
}
