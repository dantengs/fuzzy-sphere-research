// Closed-form checks on the unupdated trial Slater determinant in docs/physics.md.
#include "blas_lapack.hpp"
#include "io.hpp"
#include "observables.hpp"
#include "sampler.hpp"
#include <iomanip>
#include <iostream>
#include <limits>
#include <map>

// Only this test executable uses GNU ld --wrap. Perturb an actual finite
// propagation result before the sampler has a chance to evaluate its weight.
static int corrupt_call=0, calls=0;
extern "C" int __real_dqcp_v2_layer(int,int,const double*,size_t,const double*,
                                   const double*,double,double,double*) noexcept;
extern "C" int __wrap_dqcp_v2_layer(int n,int count,const double* x,size_t width,const double* u,
                                   const double* rho,double g,double dt,double* out) noexcept {
    const int rc=__real_dqcp_v2_layer(n,count,x,width,u,rho,g,dt,out);
    if(!rc && ++calls==corrupt_call) out[size_t(count-1)*8*n*n]+=10.;
    return rc;
}

namespace {
using namespace dqcp;
constexpr double tol = 64*std::numeric_limits<double>::epsilon();

struct Checks {
    std::map<std::string,double> errors;
    size_t count = 0;

    void near(const std::string& name, Z got, double expected) {
        const double error = std::abs(got-expected);
        if (!(error<=tol*std::max(1.,std::abs(expected)))) {
            std::cerr << std::setprecision(17) << name << " expected " << expected
                      << ", observed " << got << '\n';
            throw std::runtime_error("analytic value outside rounding tolerance");
        }
        errors[name] = std::max(errors[name],error);
        ++count;
    }

    void repeated(const std::string& name, const std::vector<Z>& v, size_t repeats,
                  std::initializer_list<double> expected) {
        check(v.size()==repeats*expected.size(),name+" shape mismatch");
        size_t p=0;
        for (size_t i=0;i<repeats;++i)
            for (double x:expected) near(name,v[p++],x);
    }

    void path(const Config& cfg, const Sampler& state, const Observables& obs, bool quad) {
        const auto f = greens(cfg,state.layers);
        check(f.promoted==quad,"unexpected Green precision branch");
        const std::string prefix = quad ? "quad_" : "double_";
        const size_t p=cfg.pairs.size();
        check(f.middle.size()==16 && f.packed.size()==p*64,"Green shape mismatch");
        for (int i=0;i<4;++i) for (int j=0;j<4;++j) {
            const int k=4*i+j;
            const double D = double(i==j && i%2==0);
            near(prefix+"middle",f.middle[k],D);
            for (size_t pair=0;pair<p;++pair)
                for (int b=0;b<4;++b)
                    near(prefix+"greens",f.packed[64*pair+16*b+k],b==2 ? double(i==j)-D : D);
        }

        auto y=obs.measure(f);
        // Only 03 is occupied. Each of the three normalized orbital pair modes
        // contributes 2-g to the normal-ordered energy. Phi_00 has eigenvalue 4.
        near(prefix+"energy",y.energy,3.);
        near(prefix+"m2",y.m2,4.);
        repeated(prefix+"structure",y.structure,1,{4.,0.});
        // O_0|T> = 3|T> plus three orthonormal 03 -> 12 pair replacements.
        repeated(prefix+"singlet_one",y.singlet_one,3,{3.});
        repeated(prefix+"singlet_two",y.singlet_two,p,{12.});
        // Each spin flip has norm squared ||Y_lm||_F^2. The fully flipped
        // N=2 tensor amplitude is tr(Y_lm), zero for every dipole.
        constexpr double v=2./3.;
        repeated(prefix+"spin_one",y.spin_one,3,{0.,0.,0.,4.,0.,0.});
        repeated(prefix+"spin",y.spin,p,{2.,v,v,16.,4.,0.});
        repeated(prefix+"components",y.components,p,{2.,v,v,v,v,v,v,16.,4.,0.,0.,0.});
    }
};

void invalid_layers(Config c,const Inputs& in) {
    c.warmup=1;
    Sampler s(c,in);
    const auto base=s;
    auto expect_failure=[&](auto operation) {
        try { operation(); }
        catch(const std::domain_error& e) {
            check(std::string(e.what())=="physical J-pseudo-unitarity failed at slice 1",
                  "wrong failure on corrupted physical layer");
            check(s.rng_state()==base.rng_state() && s.fields==base.fields && s.layers==base.layers &&
                  s.sweeps==0 && s.step==base.step && s.collective_step==base.collective_step &&
                  s.log_target==base.log_target && s.reweight==base.reweight &&
                  s.reference_replays==0 && s.near_replays==0 && !s.collective_accepted,
                  "failed layer advanced sampler state");
            return;
        }
        throw std::runtime_error("accepted finite layer violating J-pseudo-unitarity");
    };
    for(int i:{1,2}) {
        calls=0; corrupt_call=i;
        expect_failure([&]{s.sweep();});
        check(calls==i,"corrupt proposal retried or wrong branch");
    }
    calls=0; corrupt_call=1;
    expect_failure([&]{s.restore(base.rng_state());});
    calls=0;
    expect_failure([&]{Sampler initial(c,in);});
    corrupt_call=0;
    auto bad=base.layers;
    bad[16]+=10.;
    expect_failure([&]{greens(c,bad);});
    auto clean=base;
    check(s.sweep()==clean.sweep() && s.fields==clean.fields && s.layers==clean.layers &&
          s.rng_state()==clean.rng_state(),"normal sweep changed after layer fault");
}

void verify(const char* input, const char* blas) {
    transport::blas.init(blas);
    const auto in=read_arrays(input);
    auto c=configuration(in);
    check(c.n==2 && c.g==1 && c.slices==2 && c.zeros && c.bridge_weight==0 &&
          c.pairs.size()==6 && c.relatives==std::vector<int>{0},"wrong analytic fixture");
    const Sampler state(c,in);
    auto words=state.rng_state();
    auto initial=in.get<uint64_t>("rng_state",{4});
    check(state.sweeps==0 && std::equal(words.begin(),words.end(),initial.begin()),
          "zero-field initialization advanced the random stream");
    Checks test;
    for (double x:state.fields) check(x==0.,"nonzero field");
    check(state.layers.size()==32,"layer shape mismatch");
    for (size_t i=0;i<32;++i)
        test.near("layer",state.layers[i],double(i%16%5==0));
    test.near("log_target",state.log_target,0.);
    test.near("reweight",state.reweight,1.);
    const Observables obs(c,in);
    test.path(c,state,obs,false);
    c.dd_threshold=0.;
    test.path(c,state,obs,true);

    // For orbital_rotating the two bridge determinant magnitudes per
    // orbital are cos(theta) and |cos(theta)+i sin(theta)/sqrt(2)|.
    c.bridge_weight=.25;
    const Sampler bridged(c,in);
    const double t=c.bridge_theta0/std::sqrt(2.);
    const double a=std::cos(t)*std::cos(t), b=(1.+a)/2.;
    const double w=1.+c.bridge_weight*(a*a+b*b)/2.;
    test.near("bridge_log_target",bridged.log_target,std::log(w));
    test.near("bridge_reweight",bridged.reweight,1./w);

    invalid_layers(c,in);
    std::cout << std::setprecision(17) << "{\"rejected_bad_layers\":5,\"absolute_or_relative_tolerance\":" << tol
              << ",\"checks\":" << test.count << ",\"maximum_absolute_errors\":{";
    bool comma=false;
    for (auto& [key,value]:test.errors) {
        if (comma) std::cout << ',';
        std::cout << '"' << key << "\":" << value;
        comma=true;
    }
    std::cout << "}}\n";
}
} // namespace

int main(int argc,char** argv) {
    try {
        if (argc!=3) throw std::runtime_error("usage: physics INPUT.bin BLAS");
        verify(argv[1],argv[2]);
        return 0;
    } catch (const std::exception& e) {
        std::cerr << e.what() << '\n';
        return 1;
    }
}
