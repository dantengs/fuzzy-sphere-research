// Bind a caller-specified OpenBLAS directly in the standalone process.
// The caller sets thread counts before dlopen and records the library hash.
#pragma once
#include "profile.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstring>
#include <limits>
#include <mutex>
#include <new>
#include <stdexcept>
#include <string>
#include <vector>

#ifdef _WIN32
#ifndef NOMINMAX
#define NOMINMAX
#endif
#include <windows.h>
#else
#include <dlfcn.h>
#endif

#ifdef __FAST_MATH__
#error "QR and Metropolis gates require IEEE floating-point semantics."
#endif

namespace transport {
using Z = std::complex<double>;
static_assert(std::numeric_limits<double>::is_iec559 && sizeof(Z) == 16,
              "IEEE binary64 complex required");

inline void require(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

// Python arrays are C contiguous. LAPACK scratch matrices are column-major.
struct Matrix {
    int rows, cols;
    std::vector<Z> a;
    Matrix(int m, int n) : rows(m), cols(n), a(size_t(m)*n) {}
    Z& operator()(int i, int j) { return a[size_t(j)*rows+i]; }
    Z* data() { return a.data(); }
    void read(const Z* src) {
        for (int j=0; j<cols; ++j)
            for (int i=0; i<rows; ++i) (*this)(i,j)=src[size_t(i)*cols+j];
    }
    void write(Z* dst) {
        for (int i=0; i<rows; ++i)
            for (int j=0; j<cols; ++j) dst[size_t(i)*cols+j]=(*this)(i,j);
    }
    void check() const {
        for (Z z : a)
            require(std::isfinite(z.real()) && std::isfinite(z.imag()), "nonfinite matrix");
    }
};

class OpenBLAS {
#ifdef _WIN32
    using Handle = HMODULE;
    static Handle open(const char* path) { return LoadLibraryA(path); }
    static void close(Handle h) { FreeLibrary(h); }
    static void* symbol(Handle h, const char* name) {
        return reinterpret_cast<void*>(GetProcAddress(h,name));
    }
#else
    using Handle = void*;
    static Handle open(const char* path) { return dlopen(path,RTLD_NOW | RTLD_LOCAL); }
    static void close(Handle h) { dlclose(h); }
    static void* symbol(Handle h, const char* name) { return dlsym(h,name); }
#endif
    Handle handle = nullptr;
    std::string path;
    std::once_flag once;
    bool ilp64 = false;
    std::array<void*,7> symbols{};

    void bind(Handle h) {
        // Never guess the LAPACK integer ABI from a filename. In particular
        // an unsuffixed ILP64 build is unsafe to call with 32-bit integers.
        for (const std::string prefix : {"scipy_", ""}) {
            for (bool wide : {true, false}) {
                std::string name = prefix + "openblas_get_config" + (wide ? "64_" : "");
                auto get_config = reinterpret_cast<const char*(*)()>(symbol(h,name.c_str()));
                if (!get_config) continue;
                const char* config = get_config();
                if (!config || (std::strstr(config,"USE64BITINT") != nullptr) != wide)
                    continue;
                const char* routines[] = {"zgemm","zgeqrf","zungqr","zgesdd","zgetrf","zgesv","ztrtrs"};
                for (size_t i=0; i<symbols.size(); ++i) {
                    auto fn = prefix + routines[i] + (wide ? "_64_" : "_");
                    symbols[i] = symbol(h,fn.c_str());
                    if (!symbols[i]) throw std::runtime_error("missing OpenBLAS symbol " + fn);
                }
                ilp64 = wide;
                return;
            }
        }
        throw std::runtime_error("cannot verify OpenBLAS integer ABI");
    }

public:
    void init(const char* file) {
        if (!file || !*file) throw std::invalid_argument("missing OpenBLAS path");
        std::call_once(once,[&] {
            Handle h = open(file);
            require(h != nullptr,"cannot open OpenBLAS");
            try {
                bind(h);
                path = file;
                handle = h;
            } catch (...) {
                close(h);
                throw;
            }
        });
        require(path == file,"OpenBLAS is already initialized from a different path");
    }
    template<class F> void dispatch(F f) const {
        require(handle != nullptr,"OpenBLAS not initialized");
        if (ilp64) f(int64_t{});
        else f(int32_t{});
    }
    template<size_t Index, class... Args> void call(Args... args) const {
        reinterpret_cast<void(*)(Args...)>(symbols[Index])(args...);
    }
};

inline OpenBLAS blas;

// One workspace per history or per sweep, reused for every slice and branch.
template<class I> class Lapack {
    I m, n, qr_work=0, svd_work=0;
    std::vector<I> indices;
    std::vector<Z> tau, work;
    std::vector<double> reals, sigma;
    Matrix scratch;
    static I work_length(double x) {
        require(std::isfinite(x) && x>=1 && x<=std::numeric_limits<int>::max(),
                "invalid LAPACK workspace query");
        return static_cast<I>(x);
    }
public:
    Lapack(int rows, int cols)
        : m(rows), n(cols), indices(8*size_t(n)), tau(n), reals(7*size_t(n)),
          sigma(n), scratch(n,n) {}

    void multiply(Matrix& out, const Matrix& a, const Matrix& b, bool adjoint=false) {
        char trans=adjoint ? 'C' : 'N', normal='N';
        I h=out.rows, w=out.cols, k=b.rows, lda=a.rows;
        Z one=1., zero=0.;
        blas.call<0>(&trans,&normal,&h,&w,&k,&one,a.a.data(),&lda,b.a.data(),&k,
                     &zero,out.data(),&h,size_t(1),size_t(1));
    }

    void reduced_qr(Matrix& q, Matrix& r) {
        if (dqcp::active_profile) ++dqcp::active_profile->qr_calls;
        q.check();
        I info=0;
        if (!qr_work) {
            I query=-1;
            Z a,b;
            blas.call<1>(&m,&n,q.data(),&m,tau.data(),&a,&query,&info);
            require(info==0,"zgeqrf workspace query");
            blas.call<2>(&m,&n,&n,q.data(),&m,tau.data(),&b,&query,&info);
            require(info==0,"zungqr workspace query");
            qr_work=work_length(std::max(a.real(),b.real()));
            work.resize(std::max(work.size(),size_t(qr_work)));
        }
        blas.call<1>(&m,&n,q.data(),&m,tau.data(),work.data(),&qr_work,&info);
        require(info==0,"zgeqrf failed");
        std::fill(r.a.begin(),r.a.end(),Z{});
        for (int j=0; j<n; ++j)
            for (int i=0; i<=j; ++i) r(i,j)=q(i,j);
        blas.call<2>(&m,&n,&n,q.data(),&m,tau.data(),work.data(),&qr_work,&info);
        require(info==0,"zungqr failed");
    }

    double condition(const Matrix& a, double floor, double limit) {
        a.check();
        scratch=a;
        I ld=1, info=0;
        Z dummy;
        char job='N';
        auto svd = [&](Z* w, I len) {
            blas.call<3>(&job,&n,&n,scratch.data(),&n,sigma.data(),&dummy,&ld,&dummy,&ld,
                         w,&len,reals.data(),indices.data(),&info,size_t(1));
            require(info==0,"zgesdd failed");
        };
        if (!svd_work) {
            Z optimal;
            svd(&optimal,-1);
            svd_work=work_length(optimal.real());
            work.resize(std::max(work.size(),size_t(svd_work)));
        }
        if (dqcp::active_profile) ++dqcp::active_profile->svd_calls;
        svd(work.data(),svd_work);
        for (double s : sigma) require(std::isfinite(s),"nonfinite singular value");
        require(sigma.back()>floor,"singular QR or unresolved overlap");
        double c=sigma.front()/sigma.back();
        require(std::isfinite(c) && c<=limit,"condition gate failed");
        return c;
    }

    double log_abs_det(Matrix& a) {
        if (dqcp::active_profile) ++dqcp::active_profile->lu_calls;
        I info=0;
        blas.call<4>(&n,&n,a.data(),&n,indices.data(),&info);
        require(info==0,"zgetrf failed");
        return diagonal_log_abs_det(a);
    }

    // Only for the upper triangle extracted by reduced_qr, after its gate.
    double sampling_log_abs_det(Matrix& r) {
        if constexpr (!DQCP_R_LOGDET) return log_abs_det(r);
        if (dqcp::active_profile) ++dqcp::active_profile->r_logdet_calls;
        return diagonal_log_abs_det(r);
    }

    // Column majorant for R^{-1}, using R^{-1} R = I. If y_i bounds
    // column i's 1-norm, y_j = (1 + sum_{i<j} |R_ij| y_i)/|R_jj|.
    // Thus kappa_2 <= n ||R||_1 max y_j. Reuse the SVD's sigma buffer.
    double triangular_bound(const Matrix& r) {
        constexpr double inf=std::numeric_limits<double>::infinity();
        if (n>16384) return inf;
        // Round to nearest. Each positive sum/product/division path in
        // one column has <= n+3 roundings. Inflate BOTH column bounds
        // before reuse, covering (1-u)^(-n-3), u=2^-53, and inflate
        // the final product too. The clamps keep all products normal.
        const double inflate=1.+8.*(n+3)*std::numeric_limits<double>::epsilon();
        double norm=0., inv=0.;
        for (int j=0;j<n;++j) {
            auto col=r.a.data()+size_t(j)*n;
            const double d=std::max(std::abs(col[j].real()),std::abs(col[j].imag()));
            if (!(d>=0x1p-450 && d<=0x1p450)) return inf;
            double sum=2*d, y=1.;
            for (int i=0;i<j;++i) {
                double a=std::abs(col[i].real())+std::abs(col[i].imag());
                if (!(a<=0x1p450)) return inf;
                a=std::max(a,0x1p-450);
                sum+=a;
                y+=a*sigma[i];
            }
            // Reject extreme columns before division can overflow.
            if (y>d*0x1p450) return inf;
            sigma[j]=inflate*(y/d);
            norm=std::max(norm,inflate*sum);
            inv=std::max(inv,sigma[j]);
        }
        return inflate*n*norm*inv;
    }

    void sampling_condition(const Matrix& r,double limit) {
        if constexpr (DQCP_R_SCREEN!=0) {
            r.check();
            // Stay far from both the decision boundary and ill-conditioned
            // regimes. Never return this majorant as a measured condition.
            double bound=triangular_bound(r);
            if (bound<std::min(limit/16.,1.e6)) {
                auto p=dqcp::active_profile;
                if (p) ++p->r_screen_pass;
                if constexpr (DQCP_R_SCREEN==2) {
                    if (p) ++p->r_shadow_checks;
                    try {
                        require(condition(r,0.,limit)<=bound,"R condition exceeds bound");
                    } catch (const std::runtime_error&) {
                        if (p) ++p->r_shadow_mismatches;
                        throw;
                    }
                }
                return;
            }
            if (dqcp::active_profile) ++dqcp::active_profile->r_screen_fallback;
        }
        condition(r,0.,limit);
    }

private:
    double diagonal_log_abs_det(Matrix& a) {
        double logdet=0.;
        for (int i=0; i<n; ++i) logdet+=std::log(std::abs(a(i,i)));
        require(std::isfinite(logdet),"nonfinite log determinant");
        return logdet;
    }
};
} // namespace transport
