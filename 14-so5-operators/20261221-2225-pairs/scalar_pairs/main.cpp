// Standalone fixed-field / packed-Green replay. DQCP1 input and output.
#include "scalar_pairs.hpp"
#include "greens.hpp"
#include "io.hpp"
#include "blas_lapack.hpp"
#include <cfenv>
#include <chrono>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>

extern "C" int dqcp_v2_layer(int,int,const double*,size_t,const double*,const double*,
                              double,double,double*) noexcept;

namespace {
using namespace dqcp;
using Clock=std::chrono::steady_clock;

struct Job {
    int n{};
    std::vector<Z> packed;
    std::vector<int32_t> pairs;
    void stored(const Inputs& in,const char* record) {
        const auto& a=in.arrays.at("greens");
        const auto& shape=a.shape;
        const size_t off=record?1:0;
        check(shape.size()==4+off && a.type=="c16" && shape[off+1]==4 &&
              shape[off+2]==shape[off+3] && !(shape.back()%2) && shape.back()>=4 &&
              shape.back()<=32768,"expected [P,4,2n,2n] or [T,P,4,2n,2n] plus explicit record");
        n=int(shape.back()/2);
        size_t index=0;
        if(record) {
            std::string s(record);
            check(!s.empty() && s.find_first_not_of("0123456789")==std::string::npos,"bad record");
            index=std::stoull(s);
            check(index<shape.front(),"record index beyond file");
        }
        size_t p=shape[off],len=elements({p,4,shape.back(),shape.back()});
        packed.resize(len);
        std::memcpy(packed.data(),a.data.data()+index*len*sizeof(Z),len*sizeof(Z));
        if(in.arrays.count("pairs")) pairs=in.get<int32_t>("pairs",{p,2});
    }
    void field(const Inputs& in,const Inputs& fixed,const char* library) {
        const auto cfg=configuration(in);
        n=cfg.n;
        const size_t d=2*n,q=size_t(n)*(d-1),length=cfg.slices;
        auto x=fixed.get<double>("fields",{length,size_t(cfg.width)});
        auto u=in.get<Z>("u_hat",{q,size_t(n)});
        auto rho=in.get<double>("rho",{q});
        transport::blas.init(library);
        std::vector<Z> layers(elements({length,d,d}));
        check(!dqcp_v2_layer(n,cfg.slices,x.data(),cfg.width,
                 reinterpret_cast<const double*>(u.data()),rho.data(),cfg.g,cfg.dt,
                 reinterpret_cast<double*>(layers.data())),"layer generation failed");
        packed=greens(cfg,layers).packed;
        for(auto [a,b]:cfg.pairs) {pairs.push_back(a);pairs.push_back(b);}
    }
};

void save(const char* path,const Inputs& in) {
    // Never overwrite a reference input, old observation, or checkpoint.
    std::FILE* file=std::fopen(path,"wbx");
    check(file!=nullptr,"could not exclusively create output");
    bool ok=std::fprintf(file,"DQCP1\n")>0;
    for(const auto& [k,a]:in.arrays) {
        ok&=std::fprintf(file,"%s %s %zu",k.c_str(),a.type.c_str(),a.shape.size())>0;
        for(auto d:a.shape) ok&=std::fprintf(file," %zu",d)>0;
        ok&=std::fputc('\n',file)!=EOF;
        ok&=std::fwrite(a.data.data(),1,a.data.size(),file)==a.data.size();
    }
    ok&=std::fprintf(file,"END\n")>0;
    ok&=std::fclose(file)==0;
    check(ok,"failed to finish output");
}

void run(int argc,char** argv) {
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    for(auto k:{"OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"})
        check(!setenv(k,"1",1),"could not configure single-thread replay");
    Job job;
    const char* output;
    auto start=Clock::now();
    if((argc==4 || argc==5) && std::string(argv[1])=="greens") {
        job.stored(read_arrays(argv[2]),argc==5?argv[4]:nullptr);
        output=argv[3];
    } else if(argc==6 && std::string(argv[1])=="field") {
        job.field(read_arrays(argv[2]),read_arrays(argv[3]),argv[4]);
        output=argv[5];
    } else throw std::runtime_error("use greens PACKED.bin OUTPUT.bin [RECORD] or field INPUT.bin FIXED.bin OPENBLAS OUTPUT.bin");
    auto mark=Clock::now();
    scalar_pairs::Basis basis(job.n);
    auto built=Clock::now();
    std::vector<double> timings;
    auto m=basis.measure(job.packed,&timings);
    auto done=Clock::now();
    const size_t p=timings.size(),nc=basis.channels();
    std::vector<int32_t> channels; // 0 = V, 1 = D, second entry = relative k.
    for(int k=0;k<job.n;k+=2) {channels.push_back(0);channels.push_back(k);}
    for(int k=0;k<job.n;++k) {channels.push_back(1);channels.push_back(k);}
    Inputs result;
    result.put("channels",channels,{nc,2});
    if(!job.pairs.empty()) result.put("pairs",job.pairs,{p,2});
    result.put("one",m.one,{p,nc}); result.put("late",m.late,{p,nc});
    result.put("two",m.two,{p,nc,nc});
    save(output,result);
    auto us=[](auto a,auto b){return std::chrono::duration<double,std::micro>(b-a).count();};
    std::ifstream status("/proc/self/status");
    size_t rss=0;
    std::string line;
    while(std::getline(status,line)) if(line.rfind("VmHWM:",0)==0)
        std::istringstream(line.substr(6))>>rss;
    std::cout<<std::setprecision(12)<<"{\"input_us\":"<<us(start,mark)<<",\"basis_us\":"<<us(mark,built)
             <<",\"measure_us\":"<<us(built,done)<<",\"peak_kib\":"<<rss<<",\"pair_us\":[";
    for(size_t i=0;i<p;++i) std::cout<<(i?",":"")<<timings[i]*1.e6;
    std::cout<<"]}\n";
}
}

int main(int argc,char** argv) {
    try {run(argc,argv);return 0;}
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
