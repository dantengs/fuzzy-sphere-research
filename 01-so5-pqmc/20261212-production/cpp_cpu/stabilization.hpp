#pragma once
#include "blas_lapack.hpp"
namespace dq {
inline bool try_radius(double a0, double a2, double &out) {
    double disc = std::nextafter(4. * a0 * a2, INFINITY),
           rad = std::nextafter(
               (2. * (1. + 4. * eps)) * a0 / (1. + std::sqrt(std::max(0., 1. - disc))), INFINITY);
    bool ok = a0 >= 0 && a2 >= 0 && disc < 1 && rad < 1e-5 && 2. * a2 * rad < 1;
    if (ok)
        out = rad;
    return ok;
}
inline double radius(double a0, double a2) {
    double rad = 0;
    need(try_radius(a0, a2, rad), "no strict Banach contraction");
    return rad;
}
inline double overlap_error(int n, double scale, double left, double right) {
    double delta = (32. * n * eps + left + right + left * right) * scale;
    need(left >= 0 && right >= 0 && scale >= 0 && std::isfinite(delta), "invalid overlap error");
    return delta;
}
struct JoinWork {
    Mat ov, factor, rhs;
    std::vector<double> sigma;
    explicit JoinWork(int n) : ov(n, n), factor(n, n), rhs(n, 2 * n), sigma(n) {
        blas.dispatch([&](auto tag) { prepare_svd(factor, sigma, static_cast<decltype(tag)>(n)); });
    }
    void check(const Mat &mat, double scale, double left, double right) {
        factor = mat;
        spectrum_into(factor, sigma);
        need(sigma.back() > overlap_error(mat.rows, scale, left, right),
             "unresolved occupied overlap");
    }
};
inline int signj(int idx) { return idx % 2 ? -1 : 1; }
inline void metric_into(Mat &out, const Mat &src, bool conjugate = false) {
    for (int col = 0; col < out.cols; ++col)
        for (int row = 0; row < out.rows; ++row)
            out(row, col) = double(signj(row) * signj(col)) *
                            (conjugate ? std::conj(src(col, row)) : src(row, col));
}
struct FrameWork {
    Mat full, gram, occ, bv, transverse, upper, inv, k, d, tmp;
    explicit FrameWork(int n)
        : full(2 * n, 2 * n), gram(2 * n, 2 * n), occ(2 * n, n), bv(2 * n, n), transverse(2 * n, n),
          upper(n, n), inv(n, n), k(n, n), d(n, n), tmp(n, n) {}
};
inline void check_layer(const Mat &layer, FrameWork &work) {
    auto &weighted = work.full;
    auto &gram = work.gram;
    for (int col = 0; col < layer.cols; ++col)
        for (int row = 0; row < layer.rows; ++row)
            weighted(row, col) = layer(row, col) * double(signj(row));
    gemm(gram, layer, weighted, 'C', 'N');
    for (int idx = 0; idx < gram.rows; ++idx)
        gram(idx, idx) -= signj(idx);
    double scale = 0;
    for (auto val : layer.data)
        scale += std::norm(val);
    need(bound(gram) <= 64. * layer.rows * eps * scale, "layer violates J identity");
}
struct Cut {
    Mat q;
    double rad = 0, logvol = 0;
};
struct Frame : Cut {
    int n;
    Mat v, p, s;
    double slack, pnorm = 0, snorm = 0, gain = 0, linear = 0, quadratic = 0;
    Frame(const Mat &initial, FrameWork &work)
        : Cut{initial}, n(initial.cols), v(2 * n, n), p(n, n), s(n, n), slack(64. * n * n * eps) {
        need(initial.rows == 2 * n && slack < 1e-3, "invalid half frame");
        qr_into(initial, work.full, work.upper);
        std::copy_n(work.full.ptr() + q.data.size(), q.data.size(), v.ptr());
        check_current(work);
    }
    void check_basis(FrameWork &work) const {
        gemm(work.gram, work.full, work.full, 'C', 'N');
        for (int idx = 0; idx < 2 * n; ++idx)
            work.gram(idx, idx) -= 1.;
        need(frob(work.gram) <= slack, "full-space frame lost orthogonality");
    }
    void check_current(FrameWork &work) const {
        std::copy(q.data.begin(), q.data.end(), work.full.ptr());
        std::copy(v.data.begin(), v.data.end(), work.full.ptr() + q.data.size());
        check_basis(work);
    }
    bool try_update(double weight, double lin, double beta) {
        double inflate = 1. + slack;
        pnorm = frob(p) * inflate;
        snorm = frob(s) * inflate;
        double local = std::sqrt(pnorm) * std::sqrt(snorm) * inflate;
        need(weight > 0 && std::isfinite(local) && std::isfinite(lin) && std::isfinite(beta),
             "invalid graph bound");
        gain = std::max(gain, local);
        linear = std::max(linear, lin / weight);
        quadratic = std::max(quadratic, beta / weight);
        double denom = std::max(0., 1. - gain * linear * inflate);
        return try_radius(gain * inflate / denom, gain * quadratic * inflate * inflate / denom,
                          rad);
    }
    void update(double weight, double lin, double beta) {
        need(try_update(weight, lin, beta), "no strict Banach contraction");
    }
    bool try_rotate_from(const Frame &src, const Mat &rot, FrameWork &work, char op) {
        n = src.n;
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
        gemm(q, rot, src.q, op);
        gemm(v, rot, src.v, op);
        check_current(work);
        double err = 4. * (2 * n + 1) * eps * frob(rot) * std::sqrt(2 * n) * (1. + 8. * slack);
        for (int idx = 0; idx < n; ++idx) {
            p(idx, idx) += err * (1. + slack) + slack * pnorm;
            s(idx, idx) += err * (1. + slack) + slack * snorm;
        }
        return try_update(err, 2. * err, err);
    }
    void rotate_from(const Frame &src, const Mat &rot, FrameWork &work, char op) {
        need(try_rotate_from(src, rot, work, op), "no strict Banach contraction");
    }
    bool try_advance(const Mat &layer, FrameWork &work, char op = 'N') {
        auto &upper = work.upper;
        auto &inv = work.inv;
        auto &d = work.d;
        gemm(work.occ, layer, q, op);
        qr_into(work.occ, work.full, upper);
        check_basis(work);
        std::copy_n(work.full.ptr(), q.data.size(), q.ptr());
        double scale = 0;
        for (int idx = 0; idx < n; ++idx)
            scale += std::log(std::abs(upper(idx, idx)));
        need(std::isfinite(scale), "invalid QR pivots");
        logvol += scale;
        inv.identity();
        triangular_into(upper, inv);
        gemm(work.bv, layer, v, op);
        gemm(work.transverse, work.full, work.bv, 'C', 'N');
        for (int col = 0; col < n; ++col) {
            std::copy_n(work.transverse.ptr() + 2 * n * col, n, work.k.ptr() + n * col);
            std::copy_n(work.transverse.ptr() + 2 * n * col + n, n, d.ptr() + n * col);
        }
        std::copy_n(work.full.ptr() + q.data.size(), q.data.size(), v.ptr());
        gemm(work.bv, q, upper);
        for (size_t idx = 0; idx < q.data.size(); ++idx)
            work.occ.data[idx] -= work.bv.data[idx];
        gemm(work.tmp, upper, inv);
        for (int idx = 0; idx < n; ++idx)
            work.tmp(idx, idx) -= 1.;
        double guard = 1. + 8. * slack, bn = frob(layer) * guard, an = frob(upper) * guard,
               xn = bound(inv) * guard;
        double mul = std::max(32. * n * eps * bn,
                              1.5 * std::sqrt(n) * eps * ((2 * n + 1) * bn + (n + 1) * an));
        double col = (frob(work.occ) + mul) * guard, eta = col * xn, trans = 4. * slack * bn,
               res = (frob(work.tmp) + 4. * (n + 1) * eps * an * std::sqrt(n) * xn) * guard;
        double lin = eta + trans * xn + res, beta = (frob(work.k) * guard + trans) * xn,
               pad = 16. * (n + 1) * eps;
        double wp = eta * (1. + slack) + pad * (bn * bn) * pnorm,
               ws = eta * (1. + slack) + pad * n * (xn * xn) * snorm;
        gemm(work.tmp, d, p);
        gemm(p, work.tmp, d, 'N', 'C');
        gemm(work.tmp, inv, s, 'C', 'N');
        gemm(s, work.tmp, inv);
        for (int idx = 0; idx < n; ++idx) {
            p(idx, idx) += wp;
            s(idx, idx) += ws;
        }
        return try_update(eta, lin, beta);
    }
    void advance(const Mat &layer, FrameWork &work, char op = 'N') {
        need(try_advance(layer, work, op), "no strict Banach contraction");
    }
};
inline Mat trial(int n, int valley = 0) {
    Mat out(2 * n, n);
    for (int idx = 0; idx < n; ++idx)
        out(2 * idx + valley, idx) = 1;
    return out;
}
inline void join(const Cut &left, const Cut &right, JoinWork &work) {
    gemm(work.ov, left.q, right.q, 'C', 'N');
    work.check(work.ov, 1., left.rad, right.rad);
}
inline void coordinates(const Cut &left, const Cut &right, JoinWork &work, Mat &out, bool certify) {
    if (certify)
        join(left, right, work);
    else
        gemm(work.ov, left.q, right.q, 'C', 'N');
    adjoint_into(out, left.q);
    factor_solve(work.ov, &out);
}
}
