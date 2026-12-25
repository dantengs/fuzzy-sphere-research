#pragma once
#include "common.hpp"
#include "blas_lapack.hpp"

namespace dqcp::layer {
inline double sign(int i) { return i%2 ? -1. : 1.; }

inline double norm(const Z* x, size_t size) {
    double s = 0;
    for (size_t i=0; i<size; ++i) s += std::norm(x[i]);
    return std::sqrt(s);
}

// Row-major C = A B, or C = A^H B if A is physically k by m.
// Reversing operands lets Fortran BLAS write the row-major result directly.
template<class I>
void gemm(I m, I k, I n, const Z* a, const Z* b, Z* out, bool adjoint=false) {
    char no='N', op=adjoint?'C':'N';
    Z one=1., zero=0.;
    I lda=adjoint?m:k;
    transport::blas.call<0>(&no,&op,&n,&m,&k,&one,b,&n,a,&lda,&zero,out,&n,size_t(1),size_t(1));
}

// Only physical layers obey B^dagger J B = J. Never apply this gate to
// artificial bridge rotations. A defective layer invalidates both QR paths.
inline void verify(const Config& c,const std::vector<Z>& layers) {
    const size_t width=2u*c.n, dd=width*width;
    check(layers.size()==elements({size_t(c.slices),width,width}),"invalid physical layers");
    std::vector<Z> jb(dd),residual(dd);
    transport::blas.dispatch([&](auto tag) {
        const auto d=static_cast<decltype(tag)>(width);
        for(int s=0;s<c.slices;++s) {
            const Z* b=layers.data()+s*dd;
            for(size_t i=0;i<width;++i)
                for(size_t j=0;j<width;++j) jb[i*width+j]=sign(i)*b[i*width+j];
            gemm(d,d,d,b,jb.data(),residual.data(),true);
            for(size_t i=0;i<width;++i) residual[i*(width+1)]-=sign(i);
            const double scale=norm(b,dd), error=norm(residual.data(),dd);
            if (!std::isfinite(scale*scale) || !std::isfinite(error) ||
                error>c.max_residual*std::max(1.,scale*scale))
                throw std::domain_error("physical J-pseudo-unitarity failed at slice "+std::to_string(s));
        }
    });
}
} // namespace dqcp::layer
