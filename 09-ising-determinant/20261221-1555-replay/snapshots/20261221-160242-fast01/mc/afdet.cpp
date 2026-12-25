// Spinor Slater histories, Haar projection and determinant-only measurement.
// All headers below belong to this translation unit. N is a compile-time
// shape parameter for the small inner contraction kernels.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <complex>
#include <charconv>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iomanip>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>
#include <omp.h>
#include <sys/resource.h>

namespace {
using Z=std::complex<double>;
using Clock=std::chrono::steady_clock;
constexpr int lanes=8;
using V=double __attribute__((vector_size(64)));
struct C {
    V r, i;
    C& operator+=(const C& b) { r+=b.r; i+=b.i; return *this; }
    friend C operator+(C a, C b) { return {a.r+b.r,a.i+b.i}; }
    friend C operator-(C a, C b) { return {a.r-b.r,a.i-b.i}; }
    friend C operator*(C a, C b) {
        return {a.r*b.r-a.i*b.i, a.i*b.r+a.r*b.i};
    }
    friend C operator*(C a, double b) { return {a.r*b,a.i*b}; }
    friend C operator*(C a, Z b) {
        return {a.r*b.real()-a.i*b.imag(), a.i*b.real()+a.r*b.imag()};
    }
};
// Orbitals are ordered by increasing m. A matrix of observables contains
// G00,G01,G10,G11 and K00,K01,K10,K11, with independent paths in SIMD lanes.
using Result=std::array<V,8>;
using Flat=std::array<double,8>;
static void add(Result& x,const Result& y,double weight=1.) {
    for(int k=0;k<8;++k) x[k]+=weight*y[k];
}
static Flat average(const Result& x,double divisor) {
    Flat r{};
    for(int k=0;k<8;++k) {
        for(int b=0;b<lanes;++b) r[k]+=x[k][b];
        r[k]/=divisor;
    }
    return r;
}
static double elapsed(Clock::time_point since) {
    return std::chrono::duration<double>(Clock::now()-since).count();
}

template<int N> struct Kernel {
    static_assert(N>=4);
    #include "fields.hpp"
    #include "projection.hpp"
    #include "contraction.hpp"
    #include "optimized.hpp"
    #include "checks.hpp"
    #include "solver.hpp"
};
} // namespace

int main(int argc,char** argv) {
    try {
        if(argc<3) return 1;
        const std::string command=argv[1], n=argv[2];
        if(command=="--audit" && argc==4) {
            if(n=="5") Kernel<5>::audit(argv[3]);
            else if(n=="6") Kernel<6>::audit(argv[3]);
            else return 1;
            return 0;
        }
        std::vector<int> args;
        for(int i=3;i<argc;++i) {
            int x=0;
            auto end=argv[i]+std::strlen(argv[i]);
            auto r=std::from_chars(argv[i],end,x);
            if(r.ec!=std::errc{} || r.ptr!=end || x<0) return 1;
            args.push_back(x);
        }
        if(n=="5") Kernel<5>::run(command,args);
        else if(n=="6") Kernel<6>::run(command,args);
        else return 1;
        return 0;
    } catch(...) { return 2; }
}
