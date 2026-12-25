// A tile is one existing block-pair/time/level-pair record. Each tile is
// reduced in its original p,d order on a single worker. Merge is byte copying.
using Tile=std::array<Flat,2>;
static constexpr int units=edges*nt*levels*levels;
static_assert(sizeof(History)==nt*levels*4*N*N*sizeof(Z));
static_assert(sizeof(Edge)==nt*levels*levels*sizeof(Tile));
static_assert(sizeof(Tile)==16*sizeof(double));
using Pairs=std::vector<std::pair<int,int>>;
static Pairs block_pairs() {
    Pairs p;
    for(int a=0;a<blocks;++a) for(int b=a+1;b<blocks;++b) p.emplace_back(a,b);
    check(p.size()==edges);
    return p;
}
static void setup_controls(const std::vector<History>& raw,
                           std::vector<Controls>& cv,std::vector<Controls>& means) {
    check(raw.size()==means.size()*width && cv.size()*lanes==raw.size());
    Prepared trial{pack(initial())};
    prepare(trial);
    #pragma omp parallel for schedule(static)
    for(int i=0;i<int(cv.size());++i) {
        for(int t=0;t<nt;++t) for(int l=0;l<levels;++l) {
            Prepared y{gather(&raw[i*lanes],t,l)};
            prepare(y);
            cv[i][t][l]=contract(trial,y,false);
        }
    }
    for(int i=0;i<int(means.size());++i) means[i]=block_mean(&cv[i*batches]);
}
static Tile compute(int q,const Pairs& pairs,const Grid& grid,const std::vector<History>& raw,
                    const std::vector<Controls>& cv,const std::vector<Controls>& means) {
    const auto [a,b]=pairs[q/(nt*levels*levels)];
    int t=(q/(levels*levels))%nt,u=(q/levels)%levels,v=q%levels;
    Result sum{};
    for(int p=0;p<batches;++p) {
        int i=a*batches+p;
        Prepared l;
        l.state=gather(&raw[i*lanes],t,u);
        reverse_phase(l.state);
        prepare(l);
        for(int d=0;d<matchings;++d) {
            int j=b*batches+(p+d*(batches/matchings))%batches;
            auto r=gather(&raw[j*lanes],t,v);
            add(sum,projected(l,r,grid));
            add(sum,control(cv[i][t][u],cv[j][t][v]),-1.);
        }
    }
    return {average(control(means[a][t][u],means[b][t][v]),lanes),
            average(sum,width*matchings)};
}
static bool finite(const Tile& x) {
    for(const auto& a:x) for(double z:a) if(!std::isfinite(z)) return false;
    return true;
}
static int team_size() {
    int team=0;
    #pragma omp parallel
    {
        #pragma omp single
        team=omp_get_num_threads();
    }
    return team;
}
static long rss() {
    rusage r{};
    check(getrusage(RUSAGE_SELF,&r)==0);
    return r.ru_maxrss;
}
// A cheap byte-integrity check for internal I/O, in addition to the external
// snapshot and attempt digests. Do not mix histories or partial attempts.
static uint64_t fingerprint(const void* data,std::size_t bytes) {
    auto p=static_cast<const unsigned char*>(data);
    uint64_t x=14695981039346656037ULL;
    for(std::size_t i=0;i<bytes;++i) x=(x^p[i])*1099511628211ULL;
    return x;
}
static uint64_t checked_histories(const std::vector<History>& raw) {
    check(raw.size()==paths);
    for(const auto& y:raw) for(const auto& time:y) for(const auto& level:time)
        for(const auto& spin:level) for(const auto& row:spin) for(Z z:row)
            check(std::isfinite(z.real()) && std::isfinite(z.imag()));
    return fingerprint(raw.data(),raw.size()*sizeof(History));
}
static uint64_t load_histories(std::vector<History>& raw) {
    std::ifstream in("raw.bin.paths",std::ios::binary);
    in.read(reinterpret_cast<char*>(raw.data()),raw.size()*sizeof(History));
    check(in.good() && in.peek()==std::char_traits<char>::eof() && !in.bad());
    return checked_histories(raw);
}
struct Span { int offset,threads,total,first,count; };
static Span span(int offset,int threads,int total,int n=units) {
    check(total>=1 && total<=n && offset>=0 && threads>0 && threads<=total-offset);
    int first=n*offset/total, limit=n*(offset+threads)/total;
    check(first<limit && limit<=n);
    return {offset,threads,total,first,limit-first};
}
// The all-zero reservation at the beginning of an unfinished file cannot be
// mistaken for a completed shard. Header integers are native little endian.
using Header=std::array<uint64_t,10>;
static Header header(Span s,uint64_t histories,uint64_t payload) {
    return {0x4146444554503031ULL,N,seed,uint64_t(s.offset),uint64_t(s.threads),
            uint64_t(s.total),uint64_t(s.first),uint64_t(s.count),histories,payload};
}
static void save_tile(std::ostream& out,int local,const Tile& tile) {
    out.seekp(sizeof(Header)+local*sizeof(Tile));
    out.write(reinterpret_cast<const char*>(&tile),sizeof(Tile));
}
static void finalize(std::ostream& out,Span s,uint64_t histories,const std::vector<Tile>& data) {
    check(int(data.size())==s.count);
    Header h=header(s,histories,fingerprint(data.data(),data.size()*sizeof(Tile)));
    out.seekp(0);
    out.write(reinterpret_cast<const char*>(h.data()),sizeof(h));
    check(out.good());
}
static void assemble(std::istream& in,Span s,uint64_t histories,std::vector<Tile>& data) {
    check(int(data.size())>=s.first+s.count);
    Header h{};
    in.read(reinterpret_cast<char*>(h.data()),sizeof(h));
    auto p=data.data()+s.first;
    in.read(reinterpret_cast<char*>(p),s.count*sizeof(Tile));
    check(in.good() && in.peek()==std::char_traits<char>::eof() && !in.bad());
    check(h==header(s,histories,fingerprint(p,s.count*sizeof(Tile))));
    for(int i=0;i<s.count;++i) check(finite(p[i]));
}
static void partition_test() {
    // All 8 time-level records of a synthetic edge, distinct SIMD lanes, same
    // 512 paths/block and 4 matchings. Two arbitrary rotations suffice to
    // compare schedules; exact/full Haar tests are run separately by selftest.
    const Grid grid={{ident(),.37},{orbital(.93,-.46,.11),.63}};
    std::vector<History> raw(2*width);
    for(int i=0;i<2*width;++i) for(int t=0;t<nt;++t) for(int l=0;l<levels;++l)
        raw[i][t][l]=synthetic(3+4*i+2*t+l);
    std::vector<Controls> cv(2*batches),means(2);
    setup_controls(raw,cv,means);
    const auto direct=edge(0,1,grid,raw,cv,means);
    const Pairs pairs={{0,1}};
    constexpr int n=nt*levels*levels;
    const uint64_t digest=fingerprint(raw.data(),raw.size()*sizeof(History));
    std::vector<Tile> joined(n);
    int offset=0;
    for(int size:{2,1,3}) {
        Span s=span(offset,size,6,n);
        std::vector<Tile> local(s.count);
        #pragma omp parallel for schedule(dynamic,1) num_threads(std::min(2,omp_get_max_threads()))
        for(int k=0;k<s.count;++k)
            local[k]=compute(s.first+k,pairs,grid,raw,cv,means);
        // Deliberately nonsequential completion; same offset writes as worker.
        std::stringstream buffer(std::string(sizeof(Header)+s.count*sizeof(Tile),'\0'),
                                 std::ios::in|std::ios::out|std::ios::binary);
        for(int k=s.count-1;k>=0;--k) save_tile(buffer,k,local[k]);
        finalize(buffer,s,digest,local);
        buffer.seekg(0);
        assemble(buffer,s,digest,joined);
        offset+=size;
    }
    check(offset==6 && std::memcmp(joined.data(),&direct,sizeof(Edge))==0);
    // Cover a full production-shaped task space with uneven teams as well.
    int first=0;
    offset=0;
    for(int size:{256,37,153,256,11}) {
        Span s=span(offset,size,713);
        check(s.first==first);
        first+=s.count;
        offset+=size;
    }
    check(first==units);
}

static std::string shard(int offset) {
    return "raw.bin.part."+std::to_string(offset);
}
static bool progress(Span s,int done) {
    const auto name="progress."+std::to_string(s.offset);
    const auto temp="."+name+".tmp";
    std::ofstream out(temp);
    out<<done<<" "<<s.count<<"\n";
    out.close();
    return out && std::rename(temp.c_str(),name.c_str())==0;
}
static std::ofstream create(const std::string& name) {
    check(!std::ifstream(name,std::ios::binary).good());
    std::ofstream out(name,std::ios::binary);
    out.exceptions(std::ios::badbit|std::ios::failbit);
    out<<std::setprecision(17);
    return out;
}
static void generate(const Model& model,int team,Clock::time_point begin) {
    std::vector<History> raw(paths);
    auto start=Clock::now();
    #pragma omp parallel for schedule(static)
    for(int i=0;i<paths;++i) raw[i]=simulate(i,model);
    auto propagated=Clock::now();
    static_assert(std::is_trivially_copyable_v<History>);
    auto histories=create("raw.bin.paths");
    histories.write(reinterpret_cast<const char*>(raw.data()),paths*sizeof(History));
    histories.close();
    auto hash=checked_histories(raw);
    auto meta=create("raw.bin.prepare.json");
    meta<<"{\"N\":"<<N<<",\"seed\":"<<seed<<",\"threads\":"<<team
        <<",\"histories_fnv64\":"<<hash<<",\"maxrss_kib\":"<<rss()
        <<",\"setup_s\":"<<std::chrono::duration<double>(start-begin).count()
        <<",\"propagate_s\":"<<std::chrono::duration<double>(propagated-start).count()
        <<",\"save_histories_s\":"<<elapsed(propagated)<<",\"prepare_s\":"<<elapsed(begin)<<"}\n";
    meta.close();
}
static void worker(Span s,const Grid& grid,Clock::time_point begin) {
    check(team_size()==s.threads);
    check(progress(s,0));
    std::vector<History> raw(paths);
    std::vector<Controls> cv(paths/lanes),means(blocks);
    auto load=Clock::now();
    auto hash=load_histories(raw);
    auto loaded=Clock::now();
    setup_controls(raw,cv,means);
    const auto pairs=block_pairs();
    std::vector<Tile> data(s.count);
    auto out=create(shard(s.offset));
    Header empty{};
    out.write(reinterpret_cast<const char*>(empty.data()),sizeof(empty));
    out.exceptions(std::ios::goodbit); // Do not unwind across an OpenMP region.
    int done=0;
    bool intact=true;
    auto controls=Clock::now();
    #pragma omp parallel for schedule(dynamic,1)
    for(int k=0;k<s.count;++k) {
        data[k]=compute(s.first+k,pairs,grid,raw,cv,means);
        #pragma omp critical
        {
            save_tile(out,k,data[k]);
            out.flush();
            ++done;
            intact=out.good() && finite(data[k]) && intact;
            if(done%16==0 || done==s.count) intact=progress(s,done) && intact;
        }
    }
    check(intact && done==s.count);
    finalize(out,s,hash,data);
    out.close();
    check(out.good());
    auto meta=create(shard(s.offset)+".json");
    meta<<"{\"N\":"<<N<<",\"seed\":"<<seed<<",\"offset\":"<<s.offset<<",\"threads\":"<<s.threads
        <<",\"total\":"<<s.total<<",\"first\":"<<s.first<<",\"count\":"<<s.count
        <<",\"histories_fnv64\":"<<hash<<",\"maxrss_kib\":"<<rss()
        <<",\"setup_s\":"<<std::chrono::duration<double>(load-begin).count()
        <<",\"load_s\":"<<std::chrono::duration<double>(loaded-load).count()
        <<",\"controls_s\":"<<std::chrono::duration<double>(controls-loaded).count()
        <<",\"project_s\":"<<elapsed(controls)<<",\"worker_s\":"<<elapsed(begin)<<"}\n";
    meta.close();
}
static void merge(const std::vector<int>& args,const Model& model,const Grid& grid,
                  Clock::time_point begin) {
    check(args.size()>=2 && args[1]==0 && args[0]>=1 && args[0]<=units);
    std::vector<History> raw(paths);
    auto hash=load_histories(raw);
    std::vector<Tile> data(units);
    int first=0;
    for(std::size_t i=1;i<args.size();++i) {
        int end=i+1==args.size()?args[0]:args[i+1];
        check(end>args[i] && end<=args[0]);
        Span s=span(args[i],end-args[i],args[0]);
        check(s.first==first);
        std::ifstream in(shard(s.offset),std::ios::binary);
        assemble(in,s,hash,data);
        first+=s.count;
    }
    check(first==units);
    auto out=create("raw.bin");
    out.write(reinterpret_cast<const char*>(data.data()),units*sizeof(Tile));
    out.close();
    auto meta=create("raw.bin.json");
    meta<<"{\"N\":"<<N<<",\"Ne\":"<<N<<",\"h\":"<<h<<",\"V0\":"<<v0<<",\"V1\":"<<v1
        <<",\"paths\":"<<paths<<",\"blocks\":"<<blocks<<",\"width\":"<<width<<",\"seed\":"<<seed
        <<",\"threads\":"<<args[0]<<",\"identity_scalar\":"<<model.scalar<<",\"dt\":"<<dt
        <<",\"rotations\":"<<grid.size()<<",\"channels\":"<<model.fields.size()
        <<",\"matchings\":"<<matchings<<",\"edges\":"<<edges
        <<",\"histories_fnv64\":"<<hash<<",\"units\":"<<units<<",\"offsets\":[";
    for(std::size_t i=1;i<args.size();++i) meta<<(i==1?"":",")<<args[i];
    meta<<"],\"merge_s\":"<<elapsed(begin)<<",\"merge_maxrss_kib\":"<<rss()<<"}\n";
    meta.close();
}
static void run(const std::string& command,const std::vector<int>& args) {
    auto begin=Clock::now();
    const Model model;
    const auto grid=haar();
    selftest(model,grid);
    control_test();
    if(command=="--check" && args.empty()) { partition_test(); return; }
    if(command=="--bench" && args.empty()) { benchmark(grid,team_size()); return; }
    if(command=="--prepare" && args.empty()) { generate(model,team_size(),begin); return; }
    if(command=="--worker" && args.size()==3) {
        worker(span(args[0],args[1],args[2]),grid,begin);
        return;
    }
    if(command=="--merge") { merge(args,model,grid,begin); return; }
    check(false);
}
