#pragma once
#include "cuda_common.cuh"

namespace dqcuda {
// The observable can be representable even when its individual polynomial
// coefficients exceed DBL_MAX. Only value() narrows the exponent range.
struct Scaled {
    double m;
    int64_t e;

    __device__ static Scaled normalized(double mantissa, int64_t exponent = 0) {
        if (mantissa == 0.) return {0., 0};
        int shift = 0;
        double fraction = frexp(mantissa, &shift);
        return {fraction, exponent + shift};
    }
    __device__ Scaled operator*(Scaled b) const {
        return normalized(m * b.m, e + b.e);
    }
    __device__ void operator+=(Scaled b) {
        if (!b.m) return;
        if (!m) { *this = b; return; }
        if (e < b.e) {
            Scaled a = *this;
            *this = b;
            b = a;
        }
        int64_t gap = e - b.e;
        if (gap <= 54) *this = normalized(m + ldexp(b.m, -int(gap)), e);
    }
    __device__ double value() const {
        if (!isfinite(m)) return m;
        if (m == 0. || e < -1074) return copysign(0., m);
        if (e > 1024) return copysign(INFINITY, m);
        return ldexp(m, int(e));
    }
};

struct ScaledComplex {
    Scaled re, im;
    __device__ void add(ScaledComplex b) {
        re += b.re;
        im += b.im;
    }
    __device__ void add(Z a, Z b, Scaled weight) {
        re += Scaled::normalized(a.x) * Scaled::normalized(b.x) * weight;
        re += Scaled::normalized(-a.y) * Scaled::normalized(b.y) * weight;
        im += Scaled::normalized(a.x) * Scaled::normalized(b.y) * weight;
        im += Scaled::normalized(a.y) * Scaled::normalized(b.x) * weight;
    }
    __device__ void multiply(double factor) {
        Scaled f = Scaled::normalized(factor);
        re = re * f;
        im = im * f;
    }
    __device__ double component(int which) const { return (which ? im : re).value(); }
};
} // namespace dqcuda
