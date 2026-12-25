// Test-only linker wrapper. One process, one logical stream, identical BLAS.
#include "blas_lapack.hpp"
#include "io.hpp"
#include "observables.hpp"
#include "sampler.hpp"
#include <chrono>
#include <iostream>
#include <numeric>

extern "C" {
int pqham_reference_layer(int,int,const double*,std::size_t,const double*,const double*,
                          double,double,double*) noexcept;
decltype(pqham_reference_layer) __real_dqcp_v2_layer;
int pqham_simd_enabled() noexcept;
}

static bool original;
extern "C" int __wrap_dqcp_v2_layer(int n, int count, const double* x, std::size_t width,
        const double* u, const double* rho, double g, double dt, double* out) noexcept {
    return (original ? pqham_reference_layer : __real_dqcp_v2_layer)(n,count,x,width,u,rho,g,dt,out);
}

using namespace dqcp;
using Clock=std::chrono::steady_clock;

template<class T>
static void same(const T& a,const T& b, const char* name) {
    check(std::memcmp(&a,&b,sizeof(T))==0,name);
}
template<class T>
static void same(const std::vector<T>& a,const std::vector<T>& b,const char* name) {
    check(a.size()==b.size() && !a.empty() &&
          std::memcmp(a.data(),b.data(),sizeof(T)*a.size())==0,name);
}

#define COMPARE(member) same(a.member,b.member,#member)
static void compare(const Sampler& a, const Sampler& b) {
    COMPARE(fields); COMPARE(layers); COMPARE(rng_state()); COMPARE(sweeps);
    COMPARE(log_target); COMPARE(reweight); COMPARE(step); COMPARE(collective_step);
    COMPARE(collective_accepted); COMPARE(weight_midpoint); COMPARE(near_replays);
    COMPARE(reference_replays);
}
static void compare(const Greens& a, const Greens& b) {
    COMPARE(packed); COMPARE(middle); COMPARE(condition); COMPARE(spread);
    COMPARE(qr_residual); COMPARE(projector_residual); COMPARE(promoted);
}
static void compare(const Measurement& a, const Measurement& b) {
    COMPARE(singlet_one); COMPARE(singlet_two); COMPARE(components); COMPARE(spin);
    COMPARE(spin_one); COMPARE(structure); COMPARE(energy); COMPARE(m2); COMPARE(refined);
}
#undef COMPARE

static std::string digest(const Sampler& s) {
    std::ostringstream stream;
    for (auto b:field_digest(s.fields))
        stream<<std::hex<<std::setw(2)<<std::setfill('0')<<int(b);
    return stream.str();
}

constexpr int sweeps=3, rounds=7;
static void timed(int round,bool legacy, const Sampler& initial, const Sampler& final) {
    original=legacy;
    Sampler s=initial;
    SamplingProfile profile;
    auto start=Clock::now();
    {
        SamplingScope scope(profile);
        for (int i=0;i<sweeps;++i) s.sweep();
    }
    const double elapsed=std::chrono::duration<double>(Clock::now()-start).count();
    compare(s,final);
    std::cout<<"{\"round\":"<<round<<",\"legacy\":"<<legacy
             <<",\"total_s\":"<<std::setprecision(17)<<elapsed
             <<",\"profile\":"<<profile.json()<<"}"<<std::endl;
}

int main(int argc, char** argv) try {
    check(argc==4 && pqham_simd_enabled(),"need input, BLAS, initial field SHA and AVX-512");
    const auto in=read_arrays(argv[1]);
    const auto c=configuration(in);
    check(c.n==5 && c.g==1 && c.dt==.04 && c.slices==200 && c.width==360 &&
          c.pairs.size()==12 && c.warmup>sweeps,"wrong replay case");
    transport::blas.init(argv[2]);
    original=true;
    Sampler a(c,in);
    original=false;
    Sampler b(c,in);
    compare(a,b);
    check(digest(a)==argv[3],"NumPy and C++ initial field mismatch");
    const Sampler initial=b;
    const Observables ops(c,in);
    for (int i=0;i<=sweeps;++i) {
        if (i) {
            original=true;
            auto mask=a.sweep();
            original=false;
            same(mask,b.sweep(),"acceptance bits");
            compare(a,b);
        }
        const auto ga=greens(c,a.layers), gb=greens(c,b.layers);
        compare(ga,gb);
        compare(ops.measure(ga),ops.measure(gb));
        std::cout<<"{\"replay\":"<<i<<",\"bitwise\":true,\"field_hash\":\""<<digest(a)
                 <<"\",\"green_values\":"<<ga.packed.size()<<",\"promoted\":"<<ga.promoted
                 <<",\"reference_replays\":"<<a.reference_replays<<"}"<<std::endl;
    }
    for (int round=0;round<rounds;++round) {
        timed(round,round%2==0,initial,a);
        timed(round,round%2!=0,initial,a);
    }
    return 0;
} catch (const std::exception& e) {
    std::cerr<<"replay failed: "<<e.what()<<'\n';
    return 1;
}
