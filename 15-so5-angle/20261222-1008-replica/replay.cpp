// Read-only adapter for the original DQCP single-particle, weight and Wick kernels.
// Include the sampler TU to use its private Branches evaluator unchanged.
#include "sampler.cpp"
#include "greens.hpp"
#include "scalar_pairs.hpp"
#include "io.hpp"
#include <memory>
#include <cstdio>

namespace {
using namespace dqcp;
struct Batch {
    Config cfg;
    std::vector<Z> u,rot;
    std::vector<double> rho;
    scalar_pairs::Basis basis;
    explicit Batch(const Inputs& x):cfg(configuration(x)),u(x.get<Z>("u_hat",{45,5})),
       rot(x.get<Z>("bridges",{2,10,10})),rho(x.get<double>("rho",{45})),basis(cfg.n){
        check(cfg.n==5 && cfg.g==1 && cfg.slices==200 && cfg.width==360 &&
              cfg.pairs.size()==12 && basis.channels()==8,"wrong problem");
        for(int i=0;i<12;i++) check(cfg.pairs[i]==std::make_pair(100-i,100+i),"geometry");
    }
};
std::unique_ptr<Batch> b;
std::string msg;
template<class F> int guarded(F f){
    try { f(); return 0; } catch(const std::exception& e) {msg=e.what(); return -1;}
}
}
extern "C" const char* last_error(){return msg.c_str();}
extern "C" int begin_case(const char* input,const char* blas){
    return guarded([&]{
        transport::blas.init(blas);
        b=std::make_unique<Batch>(read_arrays(input));
    });
}
extern "C" int old_layer(const double* x, Z* layers){
    return guarded([&]{
        check(!dqcp_v2_layer(5,200,x,360,reinterpret_cast<const double*>(b->u.data()),
              b->rho.data(),1.,b->cfg.dt,reinterpret_cast<double*>(layers)),"failed layer");
    });
}
// mode 0 contracts archived G, mode 1 reconstructs G and W, mode 2 uses supplied G but verifies W.
extern "C" int batch(int count,int mode,const Z* layers,const Z* stored,
                     double* weights,Z* one,Z* late,Z* two){
    return guarded([&]{
        const Branches branches(b->cfg,b->rot);
        for(int i=0;i<count;++i){
            std::vector<Z> g;
            if(mode){
                std::vector<Z> path(layers+20000*i,layers+20000*(i+1));
                auto w=branches.path_weight(path,true);
                weights[2*i]=w.target;
                weights[2*i+1]=w.fraction;
                if(mode==1) g=greens(b->cfg,path).packed;
            }
            if(mode!=1) g.assign(stored+4800*i,stored+4800*(i+1));
            auto r=b->basis.measure(g);
            std::copy(r.one.begin(),r.one.end(),one+96*i);
            std::copy(r.late.begin(),r.late.end(),late+96*i);
            std::copy(r.two.begin(),r.two.end(),two+768*i);
        }
    });
}
