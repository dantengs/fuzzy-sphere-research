#pragma once
#include <algorithm>
#include <array>
#include <cmath>
#include <cfenv>
#ifdef __FAST_MATH__
#error "Fast math invalidates the Banach certificate"
#endif
#include <complex>
#include <cstdint>
#include <dlfcn.h>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>
#include <utility>
namespace dq {
using Z = std::complex<double>;
static_assert(std::numeric_limits<double>::is_iec559 && std::numeric_limits<double>::digits == 53 &&
                  sizeof(Z) == 16,
              "IEEE binary64 complex required");
constexpr double eps = std::numeric_limits<double>::epsilon();
inline void need(bool ok, const char *msg) {
    if (!ok)
        throw std::runtime_error(msg);
}
struct Mat {
    int rows = 0, cols = 0;
    std::vector<Z> data;
    void zero() { std::fill(data.begin(), data.end(), Z{}); }
    void identity() {
        zero();
        for (int idx = 0; idx < rows; ++idx)
            (*this)(idx, idx) = 1.;
    }
    Mat() = default;
    Mat(int height, int width) : rows(height), cols(width), data(size_t(height) * width) {}
    Z &operator()(int row, int col) { return data[size_t(col) * rows + row]; }
    Z operator()(int row, int col) const { return data[size_t(col) * rows + row]; }
    Z *ptr() { return data.data(); }
    const Z *ptr() const { return data.data(); }
};
inline void finite(const Mat &mat) {
    for (auto val : mat.data)
        need(std::isfinite(val.real()) && std::isfinite(val.imag()), "nonfinite matrix");
}
inline double frob(const Mat &mat) {
    double sum = 0;
    for (auto val : mat.data)
        sum += std::norm(val);
    return std::sqrt(sum);
}
inline double one(const Mat &mat) {
    double best = 0;
    for (int col = 0; col < mat.cols; ++col) {
        double sum = 0;
        for (int row = 0; row < mat.rows; ++row)
            sum += std::abs(mat(row, col));
        best = std::max(best, sum);
    }
    return best;
}
inline double bound(const Mat &mat) {
    finite(mat);
    double inf = 0;
    for (int row = 0; row < mat.rows; ++row) {
        double sum = 0;
        for (int col = 0; col < mat.cols; ++col)
            sum += std::abs(mat(row, col));
        inf = std::max(inf, sum);
    }
    return std::min(frob(mat), std::sqrt(one(mat)) * std::sqrt(inf));
}
struct Backend {
    void *handle = nullptr;
    bool wide = false;
    std::string path;
    std::array<void *, 9> fn{};
    void init(const char *name) {
        need(std::fegetround() == FE_TONEAREST, "round-to-nearest required");
        if (handle) {
            need(path == name, "BLAS already initialized");
            return;
        }
        void *lib = dlopen(name, RTLD_NOW | RTLD_LOCAL);
        if (!lib)
            throw std::runtime_error(dlerror());
        try {
            wide = dlsym(lib, "scipy_zgemm_64_") != nullptr;
            const char *names[] = {"zgemm",  "zgeqrf", "zungqr", "zgesdd",
                                   "zgetrf", "zgetrs", "ztrsm",  "dgemm"};
            for (int idx = 0; idx < 8; ++idx) {
                auto sym = (wide ? "scipy_" + std::string(names[idx]) + "_64_"
                                 : std::string(names[idx]) + "_");
                fn[idx] = dlsym(lib, sym.c_str());
                if (!fn[idx])
                    throw std::runtime_error("missing " + sym);
            }
            // Required only by plans that request singular vectors.
            fn[8] = dlsym(lib, wide ? "scipy_zgesvd_64_" : "zgesvd_");
            auto set =
                dlsym(lib, wide ? "scipy_openblas_set_num_threads64_" : "openblas_set_num_threads");
            need(set, "missing thread control");
            reinterpret_cast<void (*)(int)>(set)(1);
            path = name;
            handle = lib;
        } catch (...) {
            dlclose(lib);
            throw;
        }
    }
    template <class F> decltype(auto) dispatch(F op) {
        need(handle, "initialize BLAS first");
        if (wide)
            return op(int64_t{});
        return op(int{});
    }
    template <class... Args> void call(int idx, Args... args) {
        reinterpret_cast<void (*)(Args...)>(fn[idx])(args...);
    }
};
inline Backend blas;
template <class I> struct LapackWork {
    std::vector<I> ints;
    std::vector<double> reals;
    std::vector<Z> tau, complex;
    I qr_rows = 0, qr_cols = 0, qr_work = 0, svd_dim = 0, svd_work = 0;
    I full_svd_dim = 0, full_svd_work = 0, qr_svd_work = 0;
};
template <class I> inline thread_local LapackWork<I> scratch;
inline void gemm(Mat &out, const Mat &lhs, const Mat &rhs, char ta = 'N', char tb = 'N',
                 Z alpha = 1., Z beta = 0.) {
    int inner = ta == 'N' ? lhs.cols : lhs.rows;
    need((ta == 'N' || ta == 'C' || ta == 'T') && (tb == 'N' || tb == 'C' || tb == 'T') &&
             inner == (tb == 'N' ? rhs.rows : rhs.cols) &&
             out.rows == (ta == 'N' ? lhs.rows : lhs.cols) &&
             out.cols == (tb == 'N' ? rhs.cols : rhs.rows) && &out != &lhs && &out != &rhs,
         "invalid gemm operands");
    blas.dispatch([&](auto tag) {
        using I = decltype(tag);
        I m = out.rows, n = out.cols, k = inner, lda = lhs.rows, ldb = rhs.rows;
        blas.call(0, &ta, &tb, &m, &n, &k, &alpha, lhs.ptr(), &lda, rhs.ptr(), &ldb, &beta,
                  out.ptr(), &m, size_t(1), size_t(1));
    });
}
inline void adjoint_into(Mat &out, const Mat &src) {
    need(out.rows == src.cols && out.cols == src.rows && &out != &src, "invalid adjoint buffers");
    for (int col = 0; col < src.cols; ++col)
        for (int row = 0; row < src.rows; ++row)
            out(col, row) = std::conj(src(row, col));
}
inline void qr_into(const Mat &src, Mat &full, Mat &upper) {
    need(src.rows >= src.cols && src.rows == full.rows && full.cols == full.rows &&
             upper.cols == src.cols && upper.rows == src.cols,
         "invalid complete QR buffers");
    finite(src);
    std::copy(src.data.begin(), src.data.end(), full.ptr());
    blas.dispatch([&](auto tag) {
        using I = decltype(tag);
        I m = src.rows, n = src.cols, info = 0;
        auto &ws = scratch<I>;
        auto &tau = ws.tau;
        auto &work = ws.complex;
        tau.resize(n);
        if (ws.qr_rows != m || ws.qr_cols != n) {
            I query = -1;
            Z first, second;
            blas.call(1, &m, &n, full.ptr(), &m, tau.data(), &first, &query, &info);
            need(info == 0, "zgeqrf workspace query");
            blas.call(2, &m, &m, &n, full.ptr(), &m, tau.data(), &second, &query, &info);
            need(info == 0, "zungqr workspace query");
            ws.qr_work = static_cast<I>(std::max(first.real(), second.real()));
            ws.qr_rows = m;
            ws.qr_cols = n;
        }
        I lwork = ws.qr_work;
        if (work.size() < size_t(lwork))
            work.resize(lwork);
        blas.call(1, &m, &n, full.ptr(), &m, tau.data(), work.data(), &lwork, &info);
        need(info == 0, "zgeqrf failed");
        upper.zero();
        for (int col = 0; col < n; ++col)
            for (int row = 0; row <= col; ++row)
                upper(row, col) = full(row, col);
        blas.call(2, &m, &m, &n, full.ptr(), &m, tau.data(), work.data(), &lwork, &info);
        need(info == 0, "zungqr failed");
    });
}
inline void triangular_into(const Mat &upper, Mat &rhs) {
    need(upper.rows == upper.cols && upper.rows == rhs.rows && &upper != &rhs,
         "invalid triangular solve");
    blas.dispatch([&](auto tag) {
        using I = decltype(tag);
        I m = rhs.rows, n = rhs.cols;
        char left = 'L', up = 'U', normal = 'N';
        Z alpha = 1;
        blas.call(6, &left, &up, &normal, &normal, &m, &n, &alpha, upper.ptr(), &m, rhs.ptr(), &m,
                  size_t(1), size_t(1), size_t(1), size_t(1));
    });
    finite(rhs);
}
inline double factor_solve(Mat &mat, Mat *rhs = nullptr) {
    need(mat.rows == mat.cols && (!rhs || (rhs != &mat && mat.rows == rhs->rows)),
         "invalid LU solve");
    finite(mat);
    return blas.dispatch([&](auto tag) -> double {
        using I = decltype(tag);
        I n = mat.rows, info = 0;
        auto &piv = scratch<I>.ints;
        if (piv.size() < size_t(n))
            piv.resize(n);
        blas.call(4, &n, &n, mat.ptr(), &n, piv.data(), &info);
        need(info >= 0, "zgetrf failed");
        if (info) {
            need(!rhs, "singular solve");
            return -INFINITY;
        }
        double logdet = 0;
        for (int idx = 0; idx < n; ++idx)
            logdet += std::log(std::abs(mat(idx, idx)));
        need(std::isfinite(logdet), "nonfinite logdet");
        if (rhs) {
            I nrhs = rhs->cols;
            char normal = 'N';
            blas.call(5, &normal, &n, &nrhs, mat.ptr(), &n, piv.data(), rhs->ptr(), &n, &info,
                      size_t(1));
            need(info == 0, "zgetrs failed");
            finite(*rhs);
        }
        return logdet;
    });
}
template <class I> inline void prepare_svd(Mat &mat, std::vector<double> &sigma, I n) {
    auto &ws = scratch<I>;
    I ld = 1, info = 0;
    Z dummy;
    char job = 'N';
    if (ws.ints.size() < size_t(8 * n))
        ws.ints.resize(8 * n);
    if (ws.reals.size() < size_t(7 * n))
        ws.reals.resize(7 * n);
    if (ws.svd_dim != n) {
        I query = -1;
        Z optimal;
        blas.call(3, &job, &n, &n, mat.ptr(), &n, sigma.data(), &dummy, &ld, &dummy, &ld, &optimal,
                  &query, ws.reals.data(), ws.ints.data(), &info, size_t(1));
        need(info == 0, "zgesdd workspace query");
        ws.svd_dim = n;
        ws.svd_work = static_cast<I>(optimal.real());
    }
    if (ws.complex.size() < size_t(ws.svd_work))
        ws.complex.resize(ws.svd_work);
}
inline void spectrum_into(Mat &mat, std::vector<double> &sigma) {
    finite(mat);
    need(int(sigma.size()) == mat.rows, "singular value workspace size");
    blas.dispatch([&](auto tag) {
        using I = decltype(tag);
        I n = mat.rows, ld = 1, info = 0;
        Z dummy;
        char job = 'N';
        prepare_svd(mat, sigma, n);
        auto &ws = scratch<I>;
        blas.call(3, &job, &n, &n, mat.ptr(), &n, sigma.data(), &dummy, &ld, &dummy, &ld,
                  ws.complex.data(), &ws.svd_work, ws.reals.data(), ws.ints.data(), &info,
                  size_t(1));
        need(info == 0, "zgesdd failed");
    });
    for (auto val : sigma)
        need(std::isfinite(val), "nonfinite singular value");
}
// Kept separate from the certificate's JOBZ='N' workspace and call path.
inline void prepare_full_svd_workspace(Mat &mat, std::vector<double> &sigma, Mat &u, Mat &vh) {
    need(mat.rows == mat.cols && u.rows == mat.rows && u.cols == mat.cols && vh.rows == mat.rows &&
             vh.cols == mat.cols && int(sigma.size()) == mat.rows,
         "invalid full SVD buffers");
    need(blas.fn[8], "spin-raising SVD requires LAPACK zgesvd");
    blas.dispatch([&](auto tag) {
        using I = decltype(tag);
        I n = mat.rows, info = 0;
        char job = 'A';
        auto &ws = scratch<I>;
        if (ws.ints.size() < size_t(8 * n))
            ws.ints.resize(8 * n);
        // Complex ZGESDD JOBZ=A, square matrix: 5*n*n + 7*n real workspace.
        size_t nr = size_t(5) * n * n + size_t(7) * n;
        if (ws.reals.size() < nr)
            ws.reals.resize(nr);
        if (ws.full_svd_dim != n) {
            I query = -1;
            Z optimal;
            blas.call(3, &job, &n, &n, mat.ptr(), &n, sigma.data(), u.ptr(), &n, vh.ptr(), &n,
                      &optimal, &query, ws.reals.data(), ws.ints.data(), &info, size_t(1));
            need(info == 0, "zgesdd full workspace query");
            ws.full_svd_work = static_cast<I>(optimal.real());
            // ZGESVD uses the same square buffers and at most 5*n real entries.
            blas.call(8, &job, &job, &n, &n, mat.ptr(), &n, sigma.data(), u.ptr(), &n, vh.ptr(),
                      &n, &optimal, &query, ws.reals.data(), &info, size_t(1), size_t(1));
            need(info == 0, "zgesvd full workspace query");
            ws.qr_svd_work = static_cast<I>(optimal.real());
            ws.full_svd_dim = n;
        }
        const size_t required = size_t(std::max(ws.full_svd_work, ws.qr_svd_work));
        if (ws.complex.size() < required)
            ws.complex.resize(required);
    });
}
inline void full_svd_into(const Mat &source, Mat &mat, std::vector<double> &sigma, Mat &u, Mat &vh) {
    finite(source);
    std::copy(source.data.begin(), source.data.end(), mat.ptr());
    blas.dispatch([&](auto tag) {
        using I = decltype(tag);
        I n = mat.rows, info = 0;
        char job = 'A';
        auto &ws = scratch<I>;
        need(ws.full_svd_dim == n, "full SVD workspace was not prepared");
        blas.call(3, &job, &n, &n, mat.ptr(), &n, sigma.data(), u.ptr(), &n, vh.ptr(), &n,
                  ws.complex.data(), &ws.full_svd_work, ws.reals.data(), ws.ints.data(), &info,
                  size_t(1));
        need(info >= 0, "zgesdd full invalid argument");
        // With vectors enabled, divide-and-conquer can return small singular
        // values with O(eps*||H||) absolute error, including a spurious plateau.
        // This threshold selects the QR driver; it never truncates a value.
        if (info > 0 || !std::isfinite(sigma.front()) || !std::isfinite(sigma.back()) ||
            (sigma.front() > 0 && sigma.back() <= (64 * eps * n) * sigma.front())) {
            std::copy(source.data.begin(), source.data.end(), mat.ptr());
            // Recompute both vector bases along with the singular values:
            // inserted operators depend on their relative phases and ordering.
            blas.call(8, &job, &job, &n, &n, mat.ptr(), &n, sigma.data(), u.ptr(), &n, vh.ptr(),
                      &n, ws.complex.data(), &ws.qr_svd_work, ws.reals.data(), &info,
                      size_t(1), size_t(1));
            need(info == 0, "zgesvd full fallback failed");
        }
    });
    finite(u);
    finite(vh);
    for (double s : sigma)
        need(std::isfinite(s) && s >= 0, "invalid singular value");
}
} // namespace dq
