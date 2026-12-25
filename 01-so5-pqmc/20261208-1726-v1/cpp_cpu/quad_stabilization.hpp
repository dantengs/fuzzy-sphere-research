#pragma once
#include "stabilization.hpp"
#include <quadmath.h>
namespace dq {
using Q = __float128;
static_assert(FLT128_MANT_DIG == 113 && sizeof(Q) == 16, "IEEE binary128 required");
// Exact 2^-112 without GNU Q literal suffix so strict -std=c++17 builds cleanly.
constexpr Q eps_q = Q(1.0) / (Q(1ULL << 56) * Q(1ULL << 56));
inline bool finite_q(Q val) noexcept { return finiteq(val) != 0; }
struct ZQ {
    Q re = Q(0.0), im = Q(0.0);
    ZQ() = default;
    ZQ(Q r, Q i = Q(0.0)) : re(r), im(i) {}
    explicit ZQ(Z z) : re(static_cast<Q>(z.real())), im(static_cast<Q>(z.imag())) {}
    ZQ &operator+=(ZQ rhs) noexcept {
        re += rhs.re;
        im += rhs.im;
        return *this;
    }
    ZQ &operator-=(ZQ rhs) noexcept {
        re -= rhs.re;
        im -= rhs.im;
        return *this;
    }
};
inline ZQ operator+(ZQ a, ZQ b) noexcept { return {a.re + b.re, a.im + b.im}; }
inline ZQ operator-(ZQ a, ZQ b) noexcept { return {a.re - b.re, a.im - b.im}; }
inline ZQ operator-(ZQ a) noexcept { return {-a.re, -a.im}; }
inline ZQ operator*(ZQ a, ZQ b) noexcept {
    return {a.re * b.re - a.im * b.im, a.re * b.im + a.im * b.re};
}
inline ZQ operator*(Q s, ZQ a) noexcept { return {s * a.re, s * a.im}; }
inline ZQ conj_q(ZQ a) noexcept { return {a.re, -a.im}; }
inline Q abs_q(ZQ a) noexcept { return hypotq(a.re, a.im); }
inline Q norm_q(ZQ a) noexcept { return a.re * a.re + a.im * a.im; }
inline bool finite_q(ZQ a) noexcept { return finite_q(a.re) && finite_q(a.im); }
inline ZQ operator/(ZQ a, ZQ b) noexcept {
    Q ar = fabsq(b.re), ai = fabsq(b.im);
    if (ar >= ai) {
        Q r = b.im / b.re, den = b.re + b.im * r;
        return {(a.re + a.im * r) / den, (a.im - a.re * r) / den};
    }
    Q r = b.re / b.im, den = b.im + b.re * r;
    return {(a.re * r + a.im) / den, (a.im * r - a.re) / den};
}
struct MatQ {
    int rows = 0, cols = 0;
    std::vector<ZQ> data;
    MatQ() = default;
    MatQ(int height, int width) : rows(height), cols(width), data(size_t(height) * width) {}
    void zero() { std::fill(data.begin(), data.end(), ZQ{}); }
    void identity() {
        zero();
        for (int idx = 0; idx < rows; ++idx)
            (*this)(idx, idx) = ZQ{Q(1.0), Q(0.0)};
    }
    void load_from(const Mat &src) {
        need(rows == src.rows && cols == src.cols, "invalid binary128 promotion shape");
        for (size_t idx = 0; idx < data.size(); ++idx)
            data[idx] = ZQ(src.data[idx]);
    }
    ZQ &operator()(int row, int col) { return data[size_t(col) * rows + row]; }
    ZQ operator()(int row, int col) const { return data[size_t(col) * rows + row]; }
};
inline void finite_q(const MatQ &mat) {
    for (auto val : mat.data)
        need(finite_q(val), "nonfinite binary128 matrix");
}
inline Q frob_q(const MatQ &mat) {
    Q scale = Q(0.0);
    for (auto val : mat.data) {
        Q a = abs_q(val);
        if (a > scale)
            scale = a;
    }
    if (scale == Q(0.0))
        return Q(0.0);
    Q sum = Q(0.0);
    for (auto val : mat.data) {
        Q r = val.re / scale, i = val.im / scale;
        sum += r * r + i * i;
    }
    return scale * sqrtq(sum);
}
inline Q one_q(const MatQ &mat) {
    Q best = Q(0.0);
    for (int col = 0; col < mat.cols; ++col) {
        Q sum = Q(0.0);
        for (int row = 0; row < mat.rows; ++row)
            sum += abs_q(mat(row, col));
        if (sum > best)
            best = sum;
    }
    return best;
}
inline Q bound_q(const MatQ &mat) {
    finite_q(mat);
    Q inf = Q(0.0);
    for (int row = 0; row < mat.rows; ++row) {
        Q sum = Q(0.0);
        for (int col = 0; col < mat.cols; ++col)
            sum += abs_q(mat(row, col));
        if (sum > inf)
            inf = sum;
    }
    Q fn = frob_q(mat), prod = sqrtq(one_q(mat)) * sqrtq(inf);
    return fn < prod ? fn : prod;
}
inline void gemm_q(MatQ &out, const MatQ &lhs, const MatQ &rhs, char ta = 'N', char tb = 'N') {
    int inner = ta == 'N' ? lhs.cols : lhs.rows;
    need((ta == 'N' || ta == 'C') && (tb == 'N' || tb == 'C') &&
             inner == (tb == 'N' ? rhs.rows : rhs.cols) &&
             out.rows == (ta == 'N' ? lhs.rows : lhs.cols) &&
             out.cols == (tb == 'N' ? rhs.cols : rhs.rows) && &out != &lhs && &out != &rhs,
         "invalid binary128 gemm operands");
    for (int col = 0; col < out.cols; ++col)
        for (int row = 0; row < out.rows; ++row) {
            ZQ sum{};
            for (int k = 0; k < inner; ++k) {
                ZQ a = ta == 'N' ? lhs(row, k) : conj_q(lhs(k, row));
                ZQ b = tb == 'N' ? rhs(k, col) : conj_q(rhs(col, k));
                sum += a * b;
            }
            out(row, col) = sum;
        }
}
inline void qr_into_q(const MatQ &src, MatQ &full, MatQ &upper, MatQ &work_a,
                      std::vector<ZQ> &hv) {
    int m = src.rows, n = src.cols;
    need(m >= n && full.rows == m && full.cols == m && upper.rows == n && upper.cols == n &&
             work_a.rows == m && work_a.cols == n && int(hv.size()) >= m,
         "invalid binary128 QR buffers");
    finite_q(src);
    std::copy(src.data.begin(), src.data.end(), work_a.data.begin());
    full.identity();
    upper.zero();
    for (int k = 0; k < n; ++k) {
        Q scale = Q(0.0);
        for (int row = k; row < m; ++row) {
            Q a = abs_q(work_a(row, k));
            if (a > scale)
                scale = a;
        }
        need(finite_q(scale) && scale > Q(0.0), "invalid binary128 QR pivots");
        Q ssq = Q(0.0);
        for (int row = k; row < m; ++row) {
            Q r = work_a(row, k).re / scale, i = work_a(row, k).im / scale;
            ssq += r * r + i * i;
        }
        Q col_norm = scale * sqrtq(ssq);
        ZQ alpha = work_a(k, k);
        Q alpha_abs = abs_q(alpha);
        ZQ beta = alpha_abs > Q(0.0)
                      ? ZQ{-(alpha.re / alpha_abs) * col_norm, -(alpha.im / alpha_abs) * col_norm}
                      : ZQ{-col_norm, Q(0.0)};
        hv[k] = alpha - beta;
        for (int row = k + 1; row < m; ++row)
            hv[row] = work_a(row, k);
        Q vscale = Q(0.0);
        for (int row = k; row < m; ++row) {
            Q a = abs_q(hv[row]);
            if (a > vscale)
                vscale = a;
        }
        need(finite_q(vscale) && vscale > Q(0.0), "invalid binary128 Householder reflector");
        Q vsq = Q(0.0);
        for (int row = k; row < m; ++row) {
            Q r = hv[row].re / vscale, i = hv[row].im / vscale;
            vsq += r * r + i * i;
        }
        Q inv_vnorm = Q(1.0) / (vscale * sqrtq(vsq));
        for (int row = k; row < m; ++row)
            hv[row] = inv_vnorm * hv[row];
        for (int col = k + 1; col < n; ++col) {
            ZQ dot{};
            for (int row = k; row < m; ++row)
                dot += conj_q(hv[row]) * work_a(row, col);
            ZQ factor = Q(2.0) * dot;
            for (int row = k; row < m; ++row)
                work_a(row, col) -= factor * hv[row];
        }
        work_a(k, k) = beta;
        for (int row = k + 1; row < m; ++row)
            work_a(row, k) = ZQ{};
        for (int row = 0; row < m; ++row) {
            ZQ dot{};
            for (int col = k; col < m; ++col)
                dot += full(row, col) * hv[col];
            ZQ factor = Q(2.0) * dot;
            for (int col = k; col < m; ++col)
                full(row, col) -= factor * conj_q(hv[col]);
        }
    }
    for (int col = 0; col < n; ++col)
        for (int row = 0; row <= col; ++row)
            upper(row, col) = work_a(row, col);
}
inline void triangular_into_q(const MatQ &upper, MatQ &inv) {
    int n = upper.rows;
    need(upper.cols == n && inv.rows == n && inv.cols == n && &upper != &inv,
         "invalid binary128 triangular solve");
    inv.zero();
    for (int col = 0; col < n; ++col)
        for (int row = col; row >= 0; --row) {
            ZQ rhs = row == col ? ZQ{Q(1.0), Q(0.0)} : ZQ{};
            for (int j = row + 1; j <= col; ++j)
                rhs -= upper(row, j) * inv(j, col);
            ZQ diag = upper(row, row);
            need(abs_q(diag) > Q(0.0), "singular binary128 triangular solve");
            inv(row, col) = rhs / diag;
        }
    finite_q(inv);
}
inline bool try_radius_q(Q a0, Q a2, Q &out) {
    const Q inf_q = Q(INFINITY);
    Q disc = nextafterq(Q(4.0) * a0 * a2, inf_q);
    Q inner = Q(1.0) - disc;
    Q rad = nextafterq((Q(2.0) * (Q(1.0) + Q(4.0) * eps_q)) * a0 /
                           (Q(1.0) + sqrtq(inner > Q(0.0) ? inner : Q(0.0))),
                       inf_q);
    bool ok = finite_q(a0) && finite_q(a2) && finite_q(disc) && finite_q(rad) && a0 >= Q(0.0) &&
              a2 >= Q(0.0) && disc < Q(1.0) && rad < Q(1.0e-5) && Q(2.0) * a2 * rad < Q(1.0);
    if (ok)
        out = rad;
    return ok;
}
struct QuadFrameWork {
    MatQ full, gram, occ, bv, transverse, upper, inv, k, d, tmp, layer, qr_a;
    std::vector<ZQ> hv;
    explicit QuadFrameWork(int n)
        : full(2 * n, 2 * n), gram(2 * n, 2 * n), occ(2 * n, n), bv(2 * n, n),
          transverse(2 * n, n), upper(n, n), inv(n, n), k(n, n), d(n, n), tmp(n, n),
          layer(2 * n, 2 * n), qr_a(2 * n, n), hv(2 * n) {}
};
struct QuadFrame {
    int n;
    MatQ q, v, p, s;
    Q slack, rad = Q(0.0), logvol = Q(0.0), pnorm = Q(0.0), snorm = Q(0.0), gain = Q(0.0),
             linear = Q(0.0), quadratic = Q(0.0);
    explicit QuadFrame(int dim_n)
        : n(dim_n), q(2 * dim_n, dim_n), v(2 * dim_n, dim_n), p(dim_n, dim_n), s(dim_n, dim_n),
          slack(Q(64.0) * Q(dim_n) * Q(dim_n) * eps_q) {
        need(slack < Q(1.0e-3), "invalid binary128 half frame");
    }
    void init_trial(QuadFrameWork &work, int valley = 0) {
        q.zero();
        v.zero();
        p.zero();
        s.zero();
        for (int idx = 0; idx < n; ++idx) {
            q(2 * idx + valley, idx) = ZQ{Q(1.0), Q(0.0)};
            v(2 * idx + (1 - valley), idx) = ZQ{Q(1.0), Q(0.0)};
        }
        rad = logvol = pnorm = snorm = gain = linear = quadratic = Q(0.0);
        check_current(work);
    }
    void check_basis(QuadFrameWork &work) const {
        gemm_q(work.gram, work.full, work.full, 'C', 'N');
        for (int idx = 0; idx < 2 * n; ++idx)
            work.gram(idx, idx) -= ZQ{Q(1.0), Q(0.0)};
        need(frob_q(work.gram) <= slack, "binary128 full-space frame lost orthogonality");
    }
    void check_current(QuadFrameWork &work) const {
        std::copy(q.data.begin(), q.data.end(), work.full.data.begin());
        std::copy(v.data.begin(), v.data.end(), work.full.data.begin() + q.data.size());
        check_basis(work);
    }
    void update(Q weight, Q lin, Q beta) {
        Q inflate = Q(1.0) + slack;
        pnorm = frob_q(p) * inflate;
        snorm = frob_q(s) * inflate;
        Q local = sqrtq(pnorm) * sqrtq(snorm) * inflate;
        need(weight > Q(0.0) && finite_q(local) && finite_q(lin) && finite_q(beta),
             "invalid binary128 graph bound");
        if (local > gain)
            gain = local;
        Q lr = lin / weight, qr = beta / weight;
        if (lr > linear)
            linear = lr;
        if (qr > quadratic)
            quadratic = qr;
        Q raw_denom = Q(1.0) - gain * linear * inflate;
        Q denom = raw_denom > Q(0.0) ? raw_denom : Q(0.0);
        need(denom > Q(0.0) &&
                 try_radius_q(gain * inflate / denom,
                              gain * quadratic * inflate * inflate / denom, rad),
             "no strict Banach contraction");
    }
    void rotate_from(const QuadFrame &src, const Mat &rot64, QuadFrameWork &work, char op) {
        n = src.n;
        std::copy(src.q.data.begin(), src.q.data.end(), q.data.begin());
        std::copy(src.v.data.begin(), src.v.data.end(), v.data.begin());
        std::copy(src.p.data.begin(), src.p.data.end(), p.data.begin());
        std::copy(src.s.data.begin(), src.s.data.end(), s.data.begin());
        slack = src.slack;
        rad = src.rad;
        logvol = src.logvol;
        pnorm = src.pnorm;
        snorm = src.snorm;
        gain = src.gain;
        linear = src.linear;
        quadratic = src.quadratic;
        advance(rot64, work, op);
    }
    void advance(const Mat &layer64, QuadFrameWork &work, char op = 'N') {
        auto &upper = work.upper;
        auto &inv = work.inv;
        auto &d = work.d;
        work.layer.load_from(layer64);
        gemm_q(work.occ, work.layer, q, op);
        qr_into_q(work.occ, work.full, upper, work.qr_a, work.hv);
        check_basis(work);
        std::copy_n(work.full.data.begin(), q.data.size(), q.data.begin());
        Q scale = Q(0.0);
        for (int idx = 0; idx < n; ++idx)
            scale += logq(abs_q(upper(idx, idx)));
        need(finite_q(scale), "invalid binary128 QR pivots");
        logvol += scale;
        triangular_into_q(upper, inv);
        gemm_q(work.bv, work.layer, v, op);
        gemm_q(work.transverse, work.full, work.bv, 'C', 'N');
        for (int col = 0; col < n; ++col) {
            std::copy_n(work.transverse.data.begin() + 2 * n * col, n,
                        work.k.data.begin() + n * col);
            std::copy_n(work.transverse.data.begin() + 2 * n * col + n, n,
                        d.data.begin() + n * col);
        }
        std::copy_n(work.full.data.begin() + q.data.size(), q.data.size(), v.data.begin());
        gemm_q(work.bv, q, upper);
        for (size_t idx = 0; idx < q.data.size(); ++idx)
            work.occ.data[idx] -= work.bv.data[idx];
        gemm_q(work.tmp, upper, inv);
        for (int idx = 0; idx < n; ++idx)
            work.tmp(idx, idx) -= ZQ{Q(1.0), Q(0.0)};
        Q guard = Q(1.0) + Q(8.0) * slack, bn = frob_q(work.layer) * guard,
          an = frob_q(upper) * guard, xn = bound_q(inv) * guard;
        Q mul_a = Q(32.0) * Q(n) * eps_q * bn;
        Q mul_b = Q(1.5) * sqrtq(Q(n)) * eps_q * (Q(2 * n + 1) * bn + Q(n + 1) * an);
        Q mul = mul_a > mul_b ? mul_a : mul_b;
        Q col = (frob_q(work.occ) + mul) * guard, eta = col * xn, trans = Q(4.0) * slack * bn;
        Q res = (frob_q(work.tmp) + Q(4.0) * Q(n + 1) * eps_q * an * sqrtq(Q(n)) * xn) * guard;
        Q lin = eta + trans * xn + res, beta = (frob_q(work.k) * guard + trans) * xn;
        Q pad = Q(16.0) * Q(n + 1) * eps_q;
        Q wp = eta * (Q(1.0) + slack) + pad * (bn * bn) * pnorm;
        Q ws = eta * (Q(1.0) + slack) + pad * Q(n) * (xn * xn) * snorm;
        gemm_q(work.tmp, d, p);
        gemm_q(p, work.tmp, d, 'N', 'C');
        gemm_q(work.tmp, inv, s, 'C', 'N');
        gemm_q(s, work.tmp, inv);
        for (int idx = 0; idx < n; ++idx) {
            p(idx, idx) += ZQ{wp, Q(0.0)};
            s(idx, idx) += ZQ{ws, Q(0.0)};
        }
        update(eta, lin, beta);
    }
    static void export_upper(Mat &dst, const QuadFrameWork &work) {
        need(dst.rows == work.upper.rows && dst.cols == work.upper.cols,
             "invalid binary128 upper target");
        for (size_t idx = 0; idx < dst.data.size(); ++idx) {
            double re64 = static_cast<double>(work.upper.data[idx].re);
            double im64 = static_cast<double>(work.upper.data[idx].im);
            need(std::isfinite(re64) && std::isfinite(im64), "nonfinite binary128 upper");
            dst.data[idx] = Z{re64, im64};
        }
    }
    void export_cut(Cut &dst, double slack64, FrameWork &fw64) const {
        need(dst.q.rows == 2 * n && dst.q.cols == n, "invalid binary128 cut target");
        Q dsq = Q(0.0);
        for (size_t idx = 0; idx < q.data.size(); ++idx) {
            double re64 = static_cast<double>(q.data[idx].re);
            double im64 = static_cast<double>(q.data[idx].im);
            need(std::isfinite(re64) && std::isfinite(im64), "nonfinite binary128 rounded frame");
            dst.q.data[idx] = Z{re64, im64};
            Q dr = Q(re64) - q.data[idx].re, di = Q(im64) - q.data[idx].im;
            dsq += dr * dr + di * di;
        }
        gemm(fw64.upper, dst.q, dst.q, 'C', 'N');
        for (int idx = 0; idx < n; ++idx)
            fw64.upper(idx, idx) -= 1.;
        need(frob(fw64.upper) <= slack64, "binary128-rounded frame lost orthogonality");
        Q delta_q = sqrtq(dsq);
        Q denom_sq = Q(1.0) - slack - delta_q * delta_q;
        need(finite_q(delta_q) && denom_sq > Q(0.0), "no strict Banach contraction");
        Q rad_round = delta_q / sqrtq(denom_sq) * (Q(1.0) + Q(8.0) * eps_q);
        need(rad * rad_round < Q(1.0), "no strict Banach contraction");
        Q rad_tot = (rad + rad_round) / (Q(1.0) - rad * rad_round) * (Q(1.0) + Q(8.0) * eps_q);
        double rad64 = std::nextafter(static_cast<double>(rad_tot) * (1. + 8. * eps), INFINITY);
        need(std::isfinite(rad64) && rad64 >= 0. && rad64 < 1e-5, "no strict Banach contraction");
        dst.rad = rad64;
        dst.logvol = static_cast<double>(logvol);
        need(std::isfinite(dst.logvol), "invalid binary128 logvol");
    }
};
}
