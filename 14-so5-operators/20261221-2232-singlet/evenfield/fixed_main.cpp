// Linked against the actual solver objects, replacing main only.
#include "blas_lapack.hpp"
#include "io.hpp"
#include "observables.hpp"
#include "sampler.hpp"
#include <cfenv>
#include <cstdio>
#include <iostream>

#if DQCP_OVERLAP_SCREEN==1
extern "C" int pqham_simd_enabled() noexcept;
#endif

namespace {
using namespace dqcp;

void dump(const char* file,const Inputs& result) {
    auto* out=std::fopen(file,"wbx");
    check(out!=nullptr,"cannot create fixed-field output");
    bool ok=std::fprintf(out,"DQCP1\n")>0;
    for(const auto& [key,a]:result.arrays) {
        ok&=std::fprintf(out,"%s %s %zu",key.c_str(),a.type.c_str(),a.shape.size())>0;
        for(auto d:a.shape)ok&=std::fprintf(out," %zu",d)>0;
        ok&=std::fputc('\n',out)!=EOF;
        ok&=std::fwrite(a.data.data(),1,a.data.size(),out)==a.data.size();
    }
    ok&=std::fprintf(out,"END\n")>0;
    ok&=std::fclose(out)==0;
    check(ok,"failed fixed-field write");
}

void run(char** argv) {
    check(std::fesetround(FE_TONEAREST)==0,"rounding mode");
    for(auto k:{"OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"})
        check(!setenv(k,"1",1),"thread count");
#if DQCP_OVERLAP_SCREEN==1
    check(pqham_simd_enabled()==1,"missing accelerated layer dispatch");
#endif
    auto data=read_arrays(argv[1]);
    const auto c=configuration(data);
    const size_t n=c.n,d=2*n,r=c.relatives.size();
    check((n==5 || n==7 || n==8) && c.g==1. && c.dt==.04 && c.slices==200 &&
          c.pairs.size()==12 && r==(n+1)/2 && c.max_condition==1e10 &&
          c.max_residual==1e-11 && c.dd_threshold==400,"configuration");
    for(size_t i=0;i<r;++i) check(c.relatives[i]==int(2*i),"incomplete basis");
    for(int i=0;i<12;++i) check(c.pairs[i]==std::make_pair(100-i,100+i),"cuts");
    transport::blas.init(argv[2]);
    Sampler initial(c,data);
    const auto rng=initial.rng_state();
    const auto g=greens(c,initial.layers);
    const auto m=Observables(c,data).measure(g);
    check(initial.sweeps==0 && rng==initial.rng_state(),"sampler advanced");
    data.put<uint64_t>("final_rng",{rng.begin(),rng.end()},{4});
    data.put("fields",initial.fields,{200,size_t(c.width)});
    data.put("layers",initial.layers,{200,d,d});
    data.sample("target",initial.log_target);
    data.sample("reweight",initial.reweight);
    data.put("greens",g.packed,{12,4,d,d});
    data.put("middle",g.middle,{d,d});
    data.sample("condition",g.condition);
    data.sample("spread",g.spread);
    data.sample("qr_residual",g.qr_residual);
    data.sample("projector_residual",g.projector_residual);
    data.sample("promoted",int32_t(g.promoted));
    data.sample("refined",int32_t(m.refined));
    data.put("singlet_one",m.singlet_one,{23,r});
    data.put("singlet_two",m.singlet_two,{12,r,r});
    data.put("components",m.components,{12,22});
    data.put("spin",m.spin,{12,8});
    data.put("spin_one",m.spin_one,{23,8});
    data.put("structure",m.structure,{3});
    data.sample("energy",m.energy);
    data.sample("m2",m.m2);
    dump(argv[3],data);
}
}

int main(int argc,char** argv) {
    if(argc!=4)return 2;
    try {run(argv);return 0;}
    catch(const std::exception& e) {std::cerr<<e.what()<<'\n';return 1;}
}
