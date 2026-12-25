#pragma once
#include "blas_lapack.hpp"
namespace dq {
struct BandWork {
    std::vector<double> rhs, proj;
    BandWork(int n, int channels) : rhs(4 * n * channels), proj(rhs.size()) {}
};
struct Channels {
    int n, count;
    const double *bands;
    const Z *pauli;
    double generator_norm;
    int size() const { return n * n * count; }
    void assemble(const double *fields, Mat &out, BandWork &work) const {
        out.zero();
        auto &scaled = work.rhs;
        auto &proj = work.proj;
        int offset = 0;
        for (int diff = 0; diff < n; ++diff) {
            int width = n - diff, parts = diff ? 2 : 1, lanes = parts * count;
            double norm = diff ? 1. / std::sqrt(2.) : 1.;
            for (int idx = 0; idx < width * lanes; ++idx)
                scaled[idx] = norm * fields[offset + idx];
            blas.dispatch([&](auto tag) {
                using I = decltype(tag);
                I m = lanes, k = width, ld = n;
                char normal = 'N', trans = 'T';
                double alpha = 1., beta = 0.;
                blas.call(7, &normal, &trans, &m, &k, &k, &alpha, scaled.data(), &m,
                          bands + diff * n * n, &ld, &beta, proj.data(), &m, size_t(1), size_t(1));
            });
            for (int orb = 0; orb < width; ++orb)
                for (int channel = 0; channel < count; ++channel) {
                    int pos = orb * lanes + channel;
                    Z coeff(proj[pos], diff ? proj[pos + count] : 0.);
                    for (int vr = 0; vr < 2; ++vr)
                        for (int vc = 0; vc < 2; ++vc) {
                            Z pg = pauli[channel * 4 + 2 * vr + vc];
                            out(2 * (orb + diff) + vr, 2 * orb + vc) += coeff * pg;
                            if (diff)
                                out(2 * orb + vr, 2 * (orb + diff) + vc) += std::conj(coeff) * pg;
                        }
                }
            offset += width * lanes;
        }
    }
    void traces(const Mat &kernel, std::vector<Z> &out, BandWork &work) const {
        auto &rhs = work.rhs;
        auto &proj = work.proj;
        int offset = 0;
        for (int diff = 0; diff < n; ++diff) {
            int width = n - diff, parts = diff ? 2 : 1, lanes = parts * count;
            double norm = diff ? 1. / std::sqrt(2.) : 1.;
            for (int orb = 0; orb < width; ++orb)
                for (int channel = 0; channel < count; ++channel) {
                    Z fwd = 0, bwd = 0;
                    for (int vr = 0; vr < 2; ++vr)
                        for (int vc = 0; vc < 2; ++vc) {
                            Z pg = pauli[channel * 4 + 2 * vr + vc];
                            fwd += pg * kernel(2 * orb + vc, 2 * (orb + diff) + vr);
                            if (diff)
                                bwd += pg * kernel(2 * (orb + diff) + vc, 2 * orb + vr);
                        }
                    int pos = 2 * (orb * lanes + channel);
                    Z cosv = norm * (fwd + bwd);
                    rhs[pos] = cosv.real();
                    rhs[pos + 1] = cosv.imag();
                    if (diff) {
                        Z sinv = Z(0, norm) * (fwd - bwd);
                        rhs[pos + 2 * count] = sinv.real();
                        rhs[pos + 2 * count + 1] = sinv.imag();
                    }
                }
            blas.dispatch([&](auto tag) {
                using I = decltype(tag);
                I m = 2 * lanes, k = width, ld = n;
                char normal = 'N';
                double alpha = 1., beta = 0.;
                blas.call(7, &normal, &normal, &m, &k, &k, &alpha, rhs.data(), &m,
                          bands + diff * n * n, &ld, &beta, proj.data(), &m, size_t(1), size_t(1));
            });
            for (int idx = 0; idx < lanes * width; ++idx)
                out[offset + idx] = {proj[2 * idx], proj[2 * idx + 1]};
            offset += lanes * width;
        }
    }
};
}
