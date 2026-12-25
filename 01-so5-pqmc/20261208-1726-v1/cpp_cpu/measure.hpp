#pragma once
#include "stabilization.hpp"
namespace dq {
inline Z trace(const Mat &mat) {
    Z sum = 0;
    for (int idx = 0; idx < mat.rows; ++idx)
        sum += mat(idx, idx);
    return sum;
}
inline Z trace2(const Mat &lhs, const Mat &rhs) {
    Z sum = 0;
    for (int col = 0; col < lhs.cols; ++col)
        for (int row = 0; row < lhs.rows; ++row)
            sum += lhs(row, col) * rhs(col, row);
    return sum;
}
struct MeasureWork {
    Mat rho, down, mu, md, gu, gd, diffop, ug, dg, ur, dr;
    explicit MeasureWork(int dim)
        : rho(dim, dim), down(dim, dim), mu(dim, dim), md(dim, dim), gu(dim, dim), gd(dim, dim),
          diffop(dim, dim), ug(dim, dim), dg(dim, dim), ur(dim, dim), dr(dim, dim) {}
};
struct Tables {
    int n, modes;
    double coupling;
    const double *harm, *pair, *stress, *cw;
    const int *partner, *group, *quart;
    int quartets;
    bool avg;
    void band(Mat &out, const Mat &mat, int ell, int diff, bool transpose) const {
        auto vec = harm + (3 * ell + diff) * n;
        int skipped = 2 * diff, active = 2 * (n - diff);
        for (int col = 0; col < mat.cols; ++col) {
            auto column = out.ptr() + size_t(col) * mat.rows;
            std::fill_n(column + (transpose ? active : 0), skipped, Z{});
            auto target = column + (transpose ? 0 : skipped);
            auto source = mat.ptr() + size_t(col) * mat.rows + (transpose ? skipped : 0);
            for (int row = 0; row < active; ++row)
                target[row] = vec[row / 2] * source[row];
        }
    }
    Z band_trace(const Mat &mat, int ell, int diff, bool transpose) const {
        Z sum = 0;
        const double *vec = harm + (3 * ell + diff) * n;
        for (int orb = 0; orb < n - diff; ++orb)
            for (int spin = 0; spin < 2; ++spin) {
                int lo = 2 * orb + spin, hi = lo + 2 * diff;
                sum += vec[orb] * (transpose ? mat(hi, lo) : mat(lo, hi));
            }
        return sum;
    }
    template <class F> void each(int ell, F visit) const {
        for (int diff = 0; diff <= (avg ? std::min(n - 1, ell) : 0); ++diff)
            for (int trans = 0; trans <= (diff != 0); ++trans)
                visit(diff, bool(trans));
    }
    double divisor(int ell) const { return avg ? 2 * ell + 1 : 1; }
    void midpoint(const Mat &up, double *out, MeasureWork &work) const {
        auto &down = work.down;
        auto &mu = work.mu;
        auto &md = work.md;
        auto &gu = work.gu;
        auto &gd = work.gd;
        auto &diffop = work.diffop;
        for (int col = 0; col < up.cols; ++col)
            for (int row = 0; row < up.rows; ++row) {
                double id = row == col ? 1. : 0., jr = signj(row), sign = jr * signj(col);
                down(row, col) = id - sign * std::conj(up(col, row));
                mu(row, col) = jr * up(row, col);
                md(row, col) = jr * down(row, col);
                diffop(row, col) = mu(row, col) - md(row, col);
                gu(row, col) = sign * (id - up(row, col));
                gd(row, col) = sign * (id - down(row, col));
            }
        Z energy = 0;
        auto charge = [&](int row, int col) {
            return up(2 * row, 2 * col) + up(2 * row + 1, 2 * col + 1) + down(2 * row, 2 * col) +
                   down(2 * row + 1, 2 * col + 1);
        };
        for (int idx = 0; idx < quartets; ++idx) {
            const int *ids = quart + 4 * idx;
            int a = ids[0], b = ids[1], c = ids[2], d = ids[3];
            Z density = charge(c, a) * charge(d, b), pairing = 0;
            for (int vr = 0; vr < 2; ++vr)
                for (int vc = 0; vc < 2; ++vc) {
                    density -= up(2 * d + vr, 2 * a + vc) * up(2 * c + vc, 2 * b + vr) +
                               down(2 * d + vr, 2 * a + vc) * down(2 * c + vc, 2 * b + vr);
                    pairing += up(2 * c + vr, 2 * a + vc) * down(2 * d + 1 - vr, 2 * b + 1 - vc);
                }
            energy += cw[idx] * (density - coupling * pairing);
        }
        Z mean = trace(diffop);
        out[0] = energy.real();
        out[1] = (mean * mean + double(2 * n) - trace2(mu, mu) - trace2(md, md)).real() / (n * n);
        auto &ug = work.ug;
        auto &dg = work.dg;
        auto &ur = work.ur;
        auto &dr = work.dr;
        for (int ell = 0; ell < 3; ++ell) {
            double para = 0., perp = 0.;
            each(ell, [&](int diff, bool trans) {
                band(ug, gu, ell, diff, !trans);
                band(dg, gd, ell, diff, !trans);
                band(ur, up, ell, diff, trans);
                band(dr, down, ell, diff, trans);
                para +=
                    (band_trace(diffop, ell, diff, trans) * band_trace(diffop, ell, diff, !trans) +
                     trace2(ug, ur) + trace2(dg, dr))
                        .real();
                perp += (trace2(dg, ur) + trace2(ug, dr)).real();
            });
            out[2 + ell] = para / divisor(ell) / (n * n);
            out[5 + ell] = perp / divisor(ell) / (n * n);
        }
        for (int idx = 0; idx < 8; ++idx)
            need(std::isfinite(out[idx]), "invalid midpoint observable");
    }
};
}
