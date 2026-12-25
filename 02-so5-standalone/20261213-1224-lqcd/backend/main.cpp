#include "io.hpp"
#include "profile.hpp"
#include "sampler.hpp"
#include "observables.hpp"
#include "blas_lapack.hpp"
#include <cfenv>
#include <chrono>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <cstdlib>

namespace dqcp {
using Clock=std::chrono::steady_clock;
static double seconds(Clock::time_point since) {
    return std::chrono::duration<double>(Clock::now()-since).count();
}
struct Options {
    int stop, local=-1, collective=-1;
    std::string stage="full";
    Options(int argc,char** argv,const Config& c):stop(c.total()) {
        for(int k=6;k<argc;k+=2) {
            check(k+1<argc,"missing argument");
            std::string key=argv[k], val=argv[k+1];
            if(key=="--stage"){stage=val;continue;}
            check(!val.empty() && val.find_first_not_of("0123456789")==std::string::npos,"invalid sweep");
            int i=std::stoi(val);
            if(key=="--stop-after")stop=i;
            else if(key=="--force-local")local=i;
            else if(key=="--force-collective")collective=i;
            else throw std::runtime_error("unknown option "+key);
        }
        check(stop>0 && stop<=c.total() && local<c.total() && collective<c.total() &&
              (collective<0 || c.collective_step>0) &&
              (stage=="full"||stage=="green"||stage=="sampler"),"invalid runtime option");
    }
    std::string mode() const {
        return stage+"/"+std::to_string(local)+"/"+std::to_string(collective);
    }
};

// The sum has precisely the same addition order across restart boundaries.
template<class T> void add(Inputs& out,const std::string& key,std::vector<T> v,const Shape& dims) {
    auto it=out.arrays.find(key);
    if(it!=out.arrays.end()){
        auto& a=it->second;
        check(a.shape==dims && a.type==code<T>() && a.data.size()==v.size()*sizeof(T),"invalid block "+key);
        for(size_t i=0;i<v.size();++i) {
            T prev; std::memcpy(&prev,a.data.data()+i*sizeof(T),sizeof(T));
            v[i]=prev+v[i];
        }
    }
    out.put(key,v,dims);
}

static void accumulate(Inputs& out,const Config& c,int index,double w,const Measurement& m) {
    const size_t p=c.pairs.size(), r=c.relatives.size(), channels=c.n==2?6:8;
    std::set<int> cuts;
    for(auto [a,b]:c.pairs){cuts.insert(a);cuts.insert(b);}
    const auto block="B"+std::to_string(1+index/c.block_length)+"_";
    add<int32_t>(out,block+"count",{1},{1});
    add<double>(out,block+"weight",{w},{1});
    out.sample("weight",w);
    out.sample("energy",m.energy);out.sample("m2",m.m2);
    out.sample("refined",int32_t(m.refined));
    add<Z>(out,block+"energy",{w*m.energy},{1});
    add<Z>(out,block+"m2",{w*m.m2},{1});
    auto row=[&](std::string name,std::vector<Z> value,Shape shape){
        if(c.trace)out.append(name,value,shape);
        for(auto& z:value)z*=w;
        add(out,block+name,std::move(value),shape);
    };
    row("singlet_one",m.singlet_one,{cuts.size(),r});
    row("singlet_two",m.singlet_two,{p,r,r});
    row("spin",m.spin,{p,channels});
    row("spin_one",m.spin_one,{cuts.size(),channels});
    row("structure",m.structure,{size_t(std::min(3,c.n))});
    if(c.trace)out.append("components",m.components,{p,size_t(c.n==2?12:22)});
    const auto& mask=out.arrays.at("accepted").data;
    double mean=0;
    for(int j=0;j<c.measure_every;++j) {
        auto first=mask.end()-size_t(c.measure_every-j)*c.slices;
        mean+=std::accumulate(first,first+c.slices,0.)/c.slices;
    }
    out.sample("accept",mean/c.measure_every);
}

static int execute(int argc,char** argv) {
    auto start=Clock::now();
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    for(auto key:{"OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"})
        check(setenv(key,"1",1)==0,"single-thread setting");
    const std::string hash=hash_file(argv[1]);
    check(hash==argv[5],"input checksum mismatch");
    auto in=read_arrays(argv[1]);
    check(hash_file(argv[1])==hash,"input changed during load");
    const auto c=configuration(in);
    Options opt(argc,argv,c);
    transport::blas.init(argv[3]);
    Journal journal(argv[2],in,hash,argv[3],opt.mode(),argv[4]);
    Sampler s(c,in);
    s.force_local=opt.local;s.force_collective=opt.collective;
    Observables obs(c,in);
    const size_t L=c.slices, width=c.width, d=2*c.n;
    int measurements=0;
    Inputs data;
    if(auto prior=journal.load()) {
        data=std::move(*prior);
        auto state=data.get<int32_t>("_state",{4});
        s.sweeps=state[0]; s.near_replays=state[1]; s.reference_replays=state[2]; measurements=state[3];
        auto params=data.get<double>("_params",{4});
        s.step=params[0]; s.collective_step=params[1]; s.log_target=params[2]; s.reweight=params[3];
        s.fields=data.get<double>("fields",{L,width});
        auto v=data.get<uint64_t>("_rng",{4});
        s.restore({v[0],v[1],v[2],v[3]});
        check(s.sweeps<=opt.stop && measurements==std::max(0,s.sweeps-c.warmup)/c.measure_every &&
              data.arrays.at("accepted").shape==Shape{size_t(s.sweeps),L},"invalid checkpoint cursor");
    } else if(c.trace==2) {
        data.put("initial_fields",s.fields,{L,width});
        data.put("initial_layers",s.layers,{L,d,d});
    }
    int resumed=s.sweeps;
    SamplingProfile profile;
    double sampling=0, green_time=0, measuring=0, saving=0;
    while(s.sweeps<opt.stop) {
        auto mark=Clock::now();
        std::vector<uint8_t> mask;
        { SamplingScope scope(profile); mask=s.sweep(); }
        sampling+=seconds(mark);
        auto words=s.rng_state();
        data.append("accepted",mask,{L});
        data.append<uint64_t>("rng_words",{words.begin(),words.end()},{4});
        data.sample("target",s.log_target);data.sample("reweight",s.reweight);
        data.sample("slice_steps",s.step);data.sample("collective_step",s.collective_step);
        data.sample("collective_accept",uint8_t(s.collective_accepted));
        data.sample("weight_midpoint",uint8_t(s.weight_midpoint));
        const int j=s.sweeps-c.warmup;
        if(j>0 && j%c.measure_every==0) {
            data.append("field_sha256",field_digest(s.fields),{32});
            if(c.trace==2)data.append("layers",s.layers,{L,d,d});
            if(opt.stage!="sampler") try {
                mark=Clock::now();
                auto g=greens(c,s.layers);
                green_time+=seconds(mark);
                data.sample("dd",uint8_t(g.promoted));data.sample("condition",g.condition);
                data.sample("spread",g.spread);data.sample("qr_residual",g.qr_residual);
                data.sample("projector_residual",g.projector_residual);
                if(c.trace==2)data.append("greens",g.packed,{c.pairs.size(),4,d,d});
                if(opt.stage=="full") {
                    mark=Clock::now();
                    accumulate(data,c,measurements,s.reweight,obs.measure(g));
                    measuring+=seconds(mark);
                }
            } catch(const std::exception& error) {
                try {
                    Inputs fixed=in;
                    fixed.put("fields",s.fields,{L,width});
                    fixed.sample("collective_accept",uint8_t(s.collective_accepted));
                    fixed.sample("weight_midpoint",uint8_t(s.weight_midpoint));
                    fixed.sample("failed_sweep",int32_t(s.sweeps));
                    fixed.put<uint64_t>("failed_rng",{words.begin(),words.end()},{4});
                    journal.failed_measurement(fixed,s.sweeps,error.what());
                } catch(const std::exception& dump) {
                    std::cerr<<"could not record failed measurement: "<<dump.what()<<'\n';
                }
                throw;
            }
            ++measurements;
        }
        if(s.sweeps%c.checkpoint_every==0 || s.sweeps==opt.stop){
            mark=Clock::now();
            data.put("fields",s.fields,{L,width});
            data.put<int32_t>("_state",{s.sweeps,s.near_replays,s.reference_replays,measurements},{4});
            data.put<double>("_params",{s.step,s.collective_step,s.log_target,s.reweight},{4});
            data.put<uint64_t>("_rng",{words.begin(),words.end()},{4});
            journal.publish(data,s.sweeps,measurements);
            saving+=seconds(mark);
            std::cerr<<"committed sweep "<<s.sweeps<<" / "<<c.total()<<'\n';
        }
    }
    std::cout<<std::setprecision(12)<<"{\"stage\":\""<<opt.stage<<"\",\"resumed\":"<<resumed
             <<",\"sweeps\":"<<s.sweeps<<",\"measurements\":"<<measurements
             <<",\"near_replays\":"<<s.near_replays<<",\"reference_replays\":"<<s.reference_replays
             <<",\"sampling_s\":"<<sampling<<",\"green_s\":"<<green_time
             <<",\"measurement_s\":"<<measuring<<",\"checkpoint_s\":"<<saving
              <<",\"sampling_profile\":"<<profile.json()
             <<",\"elapsed_s\":"<<seconds(start)<<"}\n";
    return 0;
}
} // namespace dqcp

int main(int argc,char** argv) {
    if(argc<6) {
        std::cerr<<"dqcp_cpu INPUT.bin RUN_DIR OPENBLAS ATTEMPT SHA256 [--stop-after S]\n";
        return 2;
    }
    // Reject before any writes, including exception diagnostics.
    for (const char* marker:{"summary.json","summary.npz","COMPLETE"}) {
        std::error_code ec;
        if(std::filesystem::exists(std::filesystem::path(argv[2])/marker,ec) || ec) {
            std::cerr<<"chain stopped: analysis archive is read-only or inaccessible\n";
            return 1;
        }
    }
    try {return dqcp::execute(argc,argv);}
    catch(const std::exception& e) {
        std::cerr<<"chain stopped: "<<e.what()<<'\n';
        try {
            const auto dir=std::filesystem::path(argv[2])/"failure_dumps";
            std::filesystem::create_directories(dir);
            std::ofstream(dir/("failure-"+std::to_string(dqcp::Clock::now().time_since_epoch().count())+".txt"))
                <<argv[4]<<'\n'<<e.what()<<'\n';
        } catch(...){}
        return 1;
    }
}
