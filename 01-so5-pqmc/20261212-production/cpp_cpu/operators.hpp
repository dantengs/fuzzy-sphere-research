#pragma once
#include "correlators.hpp"
#include "engine.h"
#include <map>
#include <memory>

namespace dq {
// Binary-scaled arithmetic never forms s*s or a product of elementary
// symmetric coefficients in binary64. Exponents are independent of the host
// long-double exponent range; only the final observable is rounded to double.
struct Scaled {
    long double m = 0;
    int64_t e = 0;
    Scaled() = default;
    explicit Scaled(long double x) : m(x) { normalize(); }
    void normalize() {
        if (!m) {
            e = 0;
            return;
        }
        int shift = 0;
        m = std::frexp(m, &shift);
        e += shift;
    }
    Scaled &operator+=(const Scaled &b) {
        if (!b.m)
            return *this;
        if (!m) {
            *this = b;
            return *this;
        }
        if (e < b.e) {
            int64_t gap = b.e - e;
            m = b.m + (gap > 16400 ? 0.L : std::ldexp(m, -int(gap)));
            e = b.e;
        } else {
            int64_t gap = e - b.e;
            if (gap <= 16400)
                m += std::ldexp(b.m, -int(gap));
        }
        normalize();
        return *this;
    }
    friend Scaled operator*(const Scaled &a, const Scaled &b) {
        Scaled r;
        r.m = a.m * b.m;
        r.e = a.e + b.e;
        r.normalize();
        return r;
    }
    double value() const {
        if (!m)
            return 0;
        need(e <= 1024, "operator result exceeds binary64 range");
        if (e == 1024)
            need(
                std::abs(m) <=
                    std::ldexp(static_cast<long double>(std::numeric_limits<double>::max()), -1024),
                "operator result exceeds binary64 range");
        if (e < -1075)
            return std::copysign(0., double(m));
        double result = double(std::ldexp(m, int(e)));
        need(std::isfinite(result), "operator result exceeds binary64 range");
        return result;
    }
};
struct ScaledComplex {
    Scaled re, im;
    void add(Z a, Z b, const Scaled &weight) {
        // Scale each factor independently: this also works on platforms where
        // long double has the same exponent range as double.
        re += Scaled(a.real()) * Scaled(b.real()) * weight;
        re += Scaled(-a.imag()) * Scaled(b.imag()) * weight;
        im += Scaled(a.real()) * Scaled(b.imag()) * weight;
        im += Scaled(a.imag()) * Scaled(b.real()) * weight;
    }
    void add(const ScaledComplex &b) {
        re += b.re;
        im += b.im;
    }
    void multiply(long double factor) {
        re = re * Scaled(factor);
        im = im * Scaled(factor);
    }
    double component(int which) const { return (which ? im : re).value(); }
};

// Positive recurrence, including all degrees 0..R, with no Newton subtraction,
// no division by singular values and no tangent-polynomial subtraction.
struct ExclusionDP {
    int d, rank;
    std::vector<Scaled> singular, lambda, all, single, pairwise, prefix, suffix;
    std::vector<double> d_singular, d_lambda, d_single, d_pairwise, d_prefix, d_suffix;
    std::vector<unsigned char> degrees;
    bool exclusions_ready = false, fast_exclusions_ready = false, fast_double = false,
         with_exclusions;
    int largest_exclusion = -1, exp_scale = 0;
    ExclusionDP(int dimension, int max_rank, bool exclusions)
        : d(dimension), rank(max_rank), singular(d), lambda(d), all(rank + 1),
          single(exclusions ? size_t(d) * (rank + 1) : 0),
          pairwise(exclusions ? size_t(d) * d * (rank + 1) : 0),
          prefix(exclusions ? size_t(d + 1) * (rank + 1) : 0), suffix(prefix.size()),
          d_singular(d), d_lambda(d), d_single(exclusions ? size_t(d) * (rank + 1) : 0),
          d_pairwise(exclusions ? size_t(rank + 1) * d * d : 0),
          d_prefix(exclusions ? size_t(d + 1) * (rank + 1) : 0), d_suffix(d_prefix.size()),
          degrees(rank + 1), with_exclusions(exclusions) {}
    void request_insertion_rank(int r) {
        need(with_exclusions && r >= 1 && r <= rank, "invalid compiled insertion degree");
        degrees[r - 1] = 1;
        if (r > 1)
            degrees[r - 2] = 1;
        largest_exclusion = std::max(largest_exclusion, r - 1);
    }
    Scaled &at(std::vector<Scaled> &v, int block, int k) {
        return v[size_t(block) * (rank + 1) + k];
    }
    double &dat(std::vector<double> &v, int block, int k) {
        return v[size_t(block) * (rank + 1) + k];
    }
    const Scaled &one(int i, int k) const { return single[size_t(i) * (rank + 1) + k]; }
    const Scaled &two(int i, int j, int k) const {
        return pairwise[(size_t(i) * d + j) * (rank + 1) + k];
    }
    double done(int i, int k) const { return d_single[size_t(i) * (rank + 1) + k]; }
    double &dtwo(int k, int i, int j) { return d_pairwise[(size_t(k) * d + i) * d + j]; }
    const double *dtwo_row(int k, int i) const {
        return d_pairwise.data() + (size_t(k) * d + i) * d;
    }
    void build(const std::vector<double> &s) {
        exclusions_ready = false;
        fast_exclusions_ready = false;
        double smax = 0., smin_pos = std::numeric_limits<double>::infinity();
        for (int i = 0; i < d; ++i) {
            singular[i] = Scaled(s[i]);
            lambda[i] = singular[i] * singular[i];
            if (s[i] > smax)
                smax = s[i];
            if (s[i] > 0. && s[i] < smin_pos)
                smin_pos = s[i];
        }
        std::fill(all.begin(), all.end(), Scaled{});
        all[0] = Scaled(1);
        for (int i = 0; i < d; ++i)
            for (int k = std::min(rank, i + 1); k > 0; --k)
                all[k] += lambda[i] * all[k - 1];
        if (smax == 0.) {
            fast_double = true;
            exp_scale = 0;
            std::fill(d_singular.begin(), d_singular.end(), 0.);
            std::fill(d_lambda.begin(), d_lambda.end(), 0.);
        } else {
            int e0 = 0, emin = 0;
            std::frexp(smax, &e0);
            std::frexp(smin_pos, &emin);
            const int64_t span = int64_t(e0) - int64_t(emin);
            const int eff_rank = largest_exclusion >= 0 ? largest_exclusion + 1 : rank;
            const double binom_bits = double(eff_rank) * std::log2(double(std::max(2, d)));
            fast_double = (2 * int64_t(eff_rank) * (span + 1) <= 840) && (binom_bits <= 250.);
            exp_scale = e0;
            if (fast_double) {
                for (int i = 0; i < d; ++i) {
                    const double sv = std::ldexp(s[i], -e0);
                    d_singular[i] = sv;
                    d_lambda[i] = sv * sv;
                }
            }
        }
    }
    void prepare_fast_exclusions() {
        if (fast_exclusions_ready)
            return;
        need(with_exclusions && largest_exclusion >= 0 && fast_double,
             "fast exclusion requested without safe scaled workspace");
        const int maxk = largest_exclusion;
        for (int excluded = 0; excluded < d; ++excluded) {
            std::fill(d_prefix.begin(), d_prefix.end(), 0.);
            std::fill(d_suffix.begin(), d_suffix.end(), 0.);
            dat(d_prefix, 0, 0) = dat(d_suffix, d, 0) = 1.;
            for (int i = 0; i < d; ++i) {
                const double *prev = &dat(d_prefix, i, 0);
                double *cur = &dat(d_prefix, i + 1, 0);
                cur[0] = prev[0];
                if (i == excluded) {
                    for (int k = 1; k <= maxk; ++k)
                        cur[k] = prev[k];
                } else {
                    const double lam = d_lambda[i];
                    for (int k = 1; k <= maxk; ++k)
                        cur[k] = prev[k] + lam * prev[k - 1];
                }
            }
            for (int i = d - 1; i >= 0; --i) {
                const double *next = &dat(d_suffix, i + 1, 0);
                double *cur = &dat(d_suffix, i, 0);
                cur[0] = next[0];
                if (i == excluded) {
                    for (int k = 1; k <= maxk; ++k)
                        cur[k] = next[k];
                } else {
                    const double lam = d_lambda[i];
                    for (int k = 1; k <= maxk; ++k)
                        cur[k] = next[k] + lam * next[k - 1];
                }
            }
            for (int k = 0; k <= maxk; ++k)
                dat(d_single, excluded, k) = dat(d_prefix, d, k);
            for (int j = excluded + 1; j < d; ++j) {
                const double *pre = &dat(d_prefix, j, 0);
                const double *suf = &dat(d_suffix, j + 1, 0);
                for (int k = 0; k <= maxk; ++k)
                    if (degrees[k]) {
                        double result = 0.;
                        for (int p = 0; p <= k; ++p)
                            result += pre[p] * suf[k - p];
                        dtwo(k, excluded, j) = result;
                        dtwo(k, j, excluded) = result;
                    }
            }
        }
        fast_exclusions_ready = true;
    }
    void prepare_exclusions() {
        if (exclusions_ready)
            return;
        need(with_exclusions && largest_exclusion >= 0,
             "insertion requested without compiled exclusion workspace");
        for (int excluded = 0; excluded < d; ++excluded) {
            std::fill(prefix.begin(), prefix.end(), Scaled{});
            std::fill(suffix.begin(), suffix.end(), Scaled{});
            at(prefix, 0, 0) = at(suffix, d, 0) = Scaled(1);
            for (int i = 0; i < d; ++i)
                for (int k = 0; k <= largest_exclusion; ++k) {
                    at(prefix, i + 1, k) = at(prefix, i, k);
                    if (i != excluded && k)
                        at(prefix, i + 1, k) += lambda[i] * at(prefix, i, k - 1);
                }
            for (int i = d - 1; i >= 0; --i)
                for (int k = 0; k <= largest_exclusion; ++k) {
                    at(suffix, i, k) = at(suffix, i + 1, k);
                    if (i != excluded && k)
                        at(suffix, i, k) += lambda[i] * at(suffix, i + 1, k - 1);
                }
            for (int k = 0; k <= largest_exclusion; ++k)
                at(single, excluded, k) = at(prefix, d, k);
            for (int j = excluded + 1; j < d; ++j)
                for (int k = 0; k <= largest_exclusion; ++k)
                    if (degrees[k]) {
                        Scaled result;
                        for (int p = 0; p <= k; ++p)
                            result += at(prefix, j, p) * at(suffix, j + 1, k - p);
                        at(pairwise, excluded * d + j, k) = result;
                        at(pairwise, j * d + excluded, k) = result;
                    }
        }
        exclusions_ready = true;
    }
};

struct SpinSVD {
    Mat work, u, vh, v, scratch, weighted;
    std::vector<double> sigma;
    ExclusionDP polynomial;
    std::vector<Mat> left, right;
    std::vector<unsigned char> left_valid, right_valid;
    std::vector<double> left_max, right_max;
    bool ready = false;
    SpinSVD(int d, int rank, int matrices, bool exclusions)
        : work(d, d), u(d, d), vh(d, d), v(d, d), scratch(d, d), weighted(d, d), sigma(d),
          polynomial(d, rank, exclusions), left(matrices, Mat(d, d)), right(left),
          left_valid(matrices), right_valid(matrices), left_max(matrices, 0.),
          right_max(matrices, 0.) {
        // Query and reserve before the sweep allocation audit starts.
        prepare_full_svd_workspace(work, sigma, u, vh);
    }
    void reset() {
        ready = false;
        std::fill(left_valid.begin(), left_valid.end(), 0);
        std::fill(right_valid.begin(), right_valid.end(), 0);
    }
    void prepare(const Mat &hole) {
        if (ready)
            return;
        full_svd_into(hole, work, sigma, u, vh);
        adjoint_into(v, vh);
        polynomial.build(sigma);
        ready = true;
    }
    const Mat &transform(int id, const Mat &a, bool is_left) {
        auto &valid = is_left ? left_valid : right_valid;
        auto &out = is_left ? left[id] : right[id];
        auto &amax = is_left ? left_max[id] : right_max[id];
        if (valid[id])
            return out;
        int d = a.rows;
        if (is_left) {
            // B = V^dag A_L^dag J V.
            for (int col = 0; col < d; ++col)
                for (int row = 0; row < d; ++row)
                    weighted(row, col) = std::conj(a(col, row)) * double(signj(col));
            gemm(scratch, weighted, v);
            gemm(out, v, scratch, 'C');
        } else {
            // C = U^dag J A_R U.
            for (int col = 0; col < d; ++col)
                for (int row = 0; row < d; ++row)
                    weighted(row, col) = double(signj(row)) * a(row, col);
            gemm(scratch, weighted, u);
            gemm(out, u, scratch, 'C');
        }
        double peak = 0.;
        for (const auto &val : out.data) {
            peak = std::max(peak, std::abs(val.real()));
            peak = std::max(peak, std::abs(val.imag()));
        }
        amax = peak;
        valid[id] = 1;
        return out;
    }
    static bool well_scaled(double peak) {
        return peak == 0. || (peak >= 1e-20 && peak <= 1e20);
    }
    ScaledComplex inserted(int r, const Mat &b, const Mat &c, double bmax = -1.,
                           double cmax = -1.) {
        auto &p = polynomial;
        need(r >= 1 && r <= p.rank, "rank outside compiled exclusion workspace");
        if (bmax < 0.) {
            bmax = 0.;
            for (const auto &val : b.data)
                bmax = std::max(bmax, std::max(std::abs(val.real()), std::abs(val.imag())));
        }
        if (cmax < 0.) {
            cmax = 0.;
            for (const auto &val : c.data)
                cmax = std::max(cmax, std::max(std::abs(val.real()), std::abs(val.imag())));
        }
        if (p.fast_double && well_scaled(bmax) && well_scaled(cmax)) {
            if (bmax == 0. || cmax == 0.)
                return ScaledComplex{};
            p.prepare_fast_exclusions();
            const int d = p.d;
            const double *sig = p.d_singular.data();
            const double *lam = p.d_lambda.data();
            double re = 0., im = 0.;
            if (r == 1) {
                for (int i = 0; i < d; ++i) {
                    const double si = sig[i];
                    const Z *ci_col = c.ptr() + size_t(i) * d;
                    for (int j = 0; j < d; ++j) {
                        const double w = si * sig[j];
                        const Z prod = b(i, j) * ci_col[j];
                        re += prod.real() * w;
                        im += prod.imag() * w;
                    }
                }
            } else {
                for (int i = 0; i < d; ++i) {
                    const double si = sig[i], li = lam[i];
                    const Z bii = b(i, i);
                    const Z diag_prod = bii * c(i, i);
                    const double w0 = li * p.done(i, r - 1);
                    re += diag_prod.real() * w0;
                    im += diag_prod.imag() * w0;
                    const double *row1 = p.dtwo_row(r - 1, i);
                    const double *row2 = p.dtwo_row(r - 2, i);
                    const Z *ci_col = c.ptr() + size_t(i) * d;
                    auto accum = [&](int lo, int hi) {
                        for (int j = lo; j < hi; ++j) {
                            const double w1 = si * sig[j] * row1[j];
                            const Z prod1 = b(i, j) * ci_col[j];
                            re += prod1.real() * w1;
                            im += prod1.imag() * w1;
                            const double w2 = li * lam[j] * row2[j];
                            const Z prod2 = bii * c(j, j);
                            re += prod2.real() * w2;
                            im += prod2.imag() * w2;
                        }
                    };
                    accum(0, i);
                    accum(i + 1, d);
                }
            }
            ScaledComplex sum;
            const int64_t shift = 2 * int64_t(r) * p.exp_scale;
            if (re) {
                sum.re = Scaled(re);
                sum.re.e += shift;
            }
            if (im) {
                sum.im = Scaled(im);
                sum.im.e += shift;
            }
            return sum;
        }
        p.prepare_exclusions();
        ScaledComplex sum;
        for (int i = 0; i < p.d; ++i) {
            sum.add(b(i, i), c(i, i), p.lambda[i] * p.one(i, r - 1));
            for (int j = 0; j < p.d; ++j)
                if (i != j) {
                    sum.add(b(i, j), c(j, i), p.singular[i] * p.singular[j] * p.two(i, j, r - 1));
                    if (r > 1)
                        sum.add(b(i, i), c(j, j), p.lambda[i] * p.lambda[j] * p.two(i, j, r - 2));
                }
        }
        return sum;
    }
};

// One instance per estimator: matrix products, decompositions and transformed
// insertion matrices are shared by every operator for this time pair.
struct PairContext {
    const Tables &tables;
    const TimeSlots &times;
    const std::vector<Mat> &matrices;
    const std::array<Mat, 8> *greens = nullptr;
    int start = 0, end = 0;
    std::array<std::unique_ptr<SpinSVD>, 2> spins;
    std::unique_ptr<CorrelatorEstimator> legacy;
    std::array<Mat, 2> metric, base;
    std::array<unsigned char, 2> metric_valid{}, base_valid{};
    bool bubbles_valid = false;
    unsigned legacy_ready = 0;
    Mat a, b, c, e;
    size_t svd_calls = 0;
    PairContext(const Tables &t, const TimeSlots &slots, const std::vector<Mat> &m, int max_rank,
                bool exclusions)
        : tables(t), times(slots), matrices(m), a(2 * t.n, 2 * t.n), b(a), c(a), e(a) {
        if (max_rank)
            for (auto &s : spins)
                s = std::make_unique<SpinSVD>(2 * t.n, max_rank, int(m.size()), exclusions);
    }
    CorrelatorEstimator &prepare_legacy() {
        if (!legacy)
            legacy = std::make_unique<CorrelatorEstimator>(tables, times);
        return *legacy;
    }
    void prepare_metric() {
        for (auto &m : metric)
            if (!m.rows)
                m = Mat(2 * tables.n, 2 * tables.n);
        for (auto &m : base)
            if (!m.rows)
                m = Mat(2 * tables.n, 2 * tables.n);
    }
    void begin(int t1, int t2, const std::array<Mat, 8> &g) {
        start = t1;
        end = t2;
        greens = &g;
        for (auto &spin : spins)
            if (spin)
                spin->reset();
        metric_valid.fill(0);
        base_valid.fill(0);
        bubbles_valid = false;
        legacy_ready = 0;
    }
    SpinSVD &svd(int spin) {
        need(spin >= 0 && spin < 2 && bool(spins[spin]), "SVD not requested by compiled plan");
        auto &s = *spins[spin];
        if (!s.ready) {
            s.prepare((*greens)[spin ? 4 : 5]);
            ++svd_calls;
        }
        return s;
    }
    const Mat &insertion(int spin, int id, bool left) {
        need(id >= 0 && id < int(matrices.size()), "invalid insertion matrix ID");
        return svd(spin).transform(id, matrices[id], left);
    }
    const Mat &metric_green(int spin) {
        need(spin >= 0 && spin < 2 && greens, "invalid metric request");
        if (legacy_ready & 3)
            return spin ? legacy->zd : legacy->zu;
        prepare_metric();
        if (!metric_valid[spin]) {
            metric_into(metric[spin], (*greens)[spin ? 7 : 6]);
            metric_valid[spin] = 1;
        }
        return metric[spin];
    }
    const Mat &base_product(int spin) {
        need(spin >= 0 && spin < 2 && greens, "invalid base-product request");
        if (legacy_ready & 2)
            return spin ? legacy->base_d : legacy->base_u;
        const Mat &g = metric_green(spin);
        if (!base_valid[spin]) {
            gemm(base[spin], g, (*greens)[spin ? 4 : 5]);
            base_valid[spin] = 1;
        }
        return base[spin];
    }
    const std::vector<Effective> &endpoint(bool late) {
        need(greens, "endpoint requested before pair initialization");
        return prepare_legacy().effective(late ? end : start, (*greens)[late ? 2 : 0],
                                          (*greens)[late ? 3 : 1]);
    }
    const Mat &bubble(bool greater) {
        need(greens, "bubble requested before pair initialization");
        auto &work = prepare_legacy();
        if (!bubbles_valid && !(legacy_ready & 4)) {
            work.bubble(work.gt, (*greens)[6], (*greens)[7]);
            work.bubble(work.lt, (*greens)[4], (*greens)[5]);
            bubbles_valid = true;
        }
        return greater ? work.gt : work.lt;
    }
};

// Register additional compiled evaluator families before creating a plan.
// Plugins see the same lazy PairContext; adding an opcode needs no engine or
// measurement-loop modification. Factories own descriptor-specific validation.
struct OperatorPlugin {
    virtual ~OperatorPlugin() = default;
    virtual int width() const = 0;
    virtual int max_rank() const { return 0; }
    virtual void prepare_workspace(PairContext &) {}
    virtual void evaluate(PairContext &, double *two, double *t2, double *t1) = 0;
};
using OperatorFactory = std::unique_ptr<OperatorPlugin> (*)(const dq_channel_desc &,
                                                            const Tables &);
inline std::map<int, OperatorFactory> &operator_registry() {
    static std::map<int, OperatorFactory> registry;
    return registry;
}
inline void register_operator(int opcode, OperatorFactory factory) {
    need(opcode >= 1000 && factory && !operator_registry().count(opcode),
         "invalid or duplicate plugin opcode");
    operator_registry().emplace(opcode, factory);
}

// P_q^dag P_p coefficients in the existing real, symmetric pair basis.
struct PairTensorTerm { int q, p; double weight; };
struct PairStressGEVPEvaluator {
    int count, first_m, last_m, component;
    const Tables &tbl;
    std::vector<std::vector<PairTensorTerm>> terms;
    std::vector<Effective> early, late;
    Mat a, b, c, d;
    PairStressGEVPEvaluator(const Tables &t, const dq_channel_desc &s,
                           const std::vector<Mat> &matrices)
        : count(1 + (t.n >= 4)), first_m(s.avg_spatial ? -2 : s.ell-2),
          last_m(s.avg_spatial ? 2 : s.ell-2), component(s.component), tbl(t),
          terms(5*count), early(5*count, Effective(2*t.n)), late(early),
          a(2*t.n,2*t.n), b(a), c(a), d(a) {
        need(t.n >= 2 && first_m >= -2 && last_m <= 2 && s.scale == 1. &&
                 s.legacy_slot == -1 && s.left_matrix >= 0 && s.right_matrix == -1 &&
                 s.left_matrix <= int(matrices.size())-count*(last_m-first_m+1),
             "invalid pair stress GEVP descriptor");
        for (int k=0; k<count; ++k) {
            int J=t.n-1-2*k, offset=k ? 2*t.n-1 : 0;
            for (int M=first_m; M<=last_m; ++M) {
                const auto &tensor=matrices[s.left_matrix+k*(last_m-first_m+1)+M-first_m];
                need(tensor.rows == 2*t.n && tensor.cols == 2*t.n,
                     "invalid pair tensor matrix dimensions");
                long double norm2=0;
                for (int q=0; q<tensor.rows; ++q)
                    for (int p=0; p<tensor.cols; ++p) {
                        Z w=tensor(q,p);
                        need(w.imag() == 0. && std::isfinite(w.real()),
                             "pair tensor coefficients must be finite real numbers");
                        if (q>2*J || p>2*J || q-p != M) {
                            need(w == Z(0.), "pair tensor has invalid magnetic support");
                            continue;
                        }
                        norm2+=static_cast<long double>(w.real())*w.real();
                        if (w.real())
                            terms[5*k+M+2].push_back({offset+q,offset+p,w.real()});
                    }
                need(std::abs(norm2-1.L) < 1e-12L,
                     "pair tensor coefficients must have unit norm");
                if (!M)
                    need(tensor(2*J,2*J).real() > 0.,
                         "pair tensor M=0 must use the positive quadrupole convention");
            }
        }
    }
    void effective(Effective &out, const std::vector<PairTensorTerm> &tensor,
                   const Mat &up, const Mat &dn, bool adjoint) {
        out.vev=0.; out.up.zero(); out.dn.zero();
        int n=tbl.n;
        for (const auto &term : tensor) {
            // Adjoint the operator, not its transition expectation value:
            // HS endpoint densities need not be Hermitian.
            int q=adjoint ? term.p : term.q, p=adjoint ? term.q : term.p;
            const double *cq=tbl.pair+q*n, *cp=tbl.pair+p*n;
            const int *iq=tbl.partner+q*n, *ip=tbl.partner+p*n;
            for (int x=0; x<n; ++x) {
                if (!cq[x]) continue;
                for (int y=0; y<n; ++y) {
                    if (!cp[y]) continue;
                    double w=term.weight*cq[x]*cp[y];
                    for (int v=0; v<2; ++v) for (int z=0; z<2; ++z) {
                        int cu=2*x+v, cd=2*iq[x]+1-v;
                        int au=2*y+z, ad=2*ip[y]+1-z;
                        Z u=up(au,cu), h=dn(ad,cd);
                        out.vev+=w*u*h;
                        out.up(cu,au)+=w*h;
                        out.dn(cd,ad)+=w*u;
                    }
                }
            }
        }
    }
    void evaluate(PairContext &ctx, double *two) {
        const auto &g=*ctx.greens;
        const Mat &gt=ctx.bubble(true), &lt=ctx.bubble(false);
        for (int M=first_m; M<=last_m; ++M) {
            for (int k=0; k<count; ++k) {
                int idx=5*k+M+2;
                effective(early[idx],terms[idx],g[0],g[1],false);
                effective(late[idx],terms[idx],g[2],g[3],true);
            }
            for (int i=0; i<count; ++i) {
                int ii=5*i+M+2;
                gemm(a,late[ii].up,g[6]); gemm(b,late[ii].dn,g[7]);
                for (int j=0; j<count; ++j) {
                    int jj=5*j+M+2;
                    gemm(c,early[jj].up,g[4]); gemm(d,early[jj].dn,g[5]);
                    Z value=late[ii].vev*early[jj].vev+trace2(a,c)+trace2(b,d);
                    for (const auto &l : terms[ii]) for (const auto &r : terms[jj])
                        value+=l.weight*r.weight*gt(l.q,r.q)*lt(r.p,l.p);
                    two[i*count+j]+=(component ? value.imag() : value.real())/
                                       double(last_m-first_m+1);
                }
            }
        }
    }
};

struct PlanEntry {
    dq_channel_desc desc{};
    int offset = 0, width = 1;
    std::vector<int> left, right;
    std::unique_ptr<OperatorPlugin> plugin;
    std::unique_ptr<PairStressGEVPEvaluator> stress_gevp;
};
struct PlanEstimator {
    const Tables &tbl;
    int width, max_rank = 0;
    std::vector<Mat> matrices;
    std::vector<PlanEntry> entries;
    std::unique_ptr<PairContext> context;
    std::array<double, 60> old{};
    unsigned legacy_families = 0;
    bool needs_exclusions = false;
    PlanEstimator(const Tables &t, const TimeSlots &times, const dq_operator_plan &plan)
        : tbl(t), width(plan.width) {
        need(plan.count > 0 && plan.width > 0 && plan.channels && plan.lmax >= 0 &&
                 plan.lmax < std::numeric_limits<int>::max() / 2 &&
                 plan.width <= std::numeric_limits<int>::max() / 3 && plan.nmatrices >= 0 &&
                 (!plan.nmatrices || plan.matrices) && t.n > 0 &&
                 t.n <= std::numeric_limits<int>::max() / 2,
             "invalid operator plan");
        const int d = 2 * t.n;
        need(size_t(d) <= std::numeric_limits<size_t>::max() / size_t(d) / sizeof(Z) &&
                 size_t(plan.nmatrices) <=
                     std::numeric_limits<size_t>::max() / size_t(d) / size_t(d) / sizeof(Z),
             "operator matrix storage size overflow");
        const Z *input = static_cast<const Z *>(plan.matrices);
        for (int i = 0; i < plan.nmatrices; ++i) {
            matrices.emplace_back(d, d);
            for (int row = 0; row < d; ++row)
                for (int col = 0; col < d; ++col)
                    matrices.back()(row, col) = input[(size_t(i) * d + row) * d + col];
            finite(matrices.back());
        }
        int offset = 0;
        for (int k = 0; k < plan.count; ++k) {
            PlanEntry entry;
            entry.desc = plan.channels[k];
            entry.offset = offset;
            const auto &s = entry.desc;
            need(std::isfinite(s.scale) && (s.component == 0 || s.component == 1) &&
                     (s.avg_spatial == 0 || s.avg_spatial == 1) && s.left_matrix >= -1 &&
                     s.left_matrix < plan.nmatrices && s.right_matrix >= -1 &&
                     s.right_matrix < plan.nmatrices && s.legacy_slot >= -1,
                 "invalid operator descriptor");
            if (s.opcode == OP_PAIR_SINGLET_BLOCK) {
                int count = 1 + (t.n >= 3) + (t.n >= 5);
                entry.width = count * count;
            } else if (s.opcode == OP_PAIR_STRESS_GEVP) {
                entry.stress_gevp=std::make_unique<PairStressGEVPEvaluator>(t,s,matrices);
                entry.width=entry.stress_gevp->count*entry.stress_gevp->count;
            } else if (s.opcode >= 1000) {
                auto found = operator_registry().find(s.opcode);
                need(found != operator_registry().end(), "unregistered operator plugin");
                entry.plugin = found->second(s, t);
                need(bool(entry.plugin) && entry.plugin->width() > 0, "invalid operator plugin");
                need(entry.plugin->max_rank() >= 0 && entry.plugin->max_rank() <= d,
                     "invalid plugin maximum rank");
                entry.width = entry.plugin->width();
                max_rank = std::max(max_rank, entry.plugin->max_rank());
                needs_exclusions |= entry.plugin->max_rank() > 0;
            } else
                need(s.opcode >= OP_SPIN_FLIP_1BODY && s.opcode <= OP_SPIN_RAISING_CUSTOM_MATRIX,
                     "unknown operator opcode");
            if (s.legacy_slot >= 0) {
                int slot = s.legacy_slot;
                bool valid = false;
                if (slot <= 4)
                    valid = s.opcode == OP_SPIN_FLIP_1BODY &&
                            s.ell == (slot <= 2 ? slot : slot - 2) &&
                            s.valley_sign == (slot <= 2 ? -1 : 1) && s.scale == 1. &&
                            s.avg_spatial == int(t.avg);
                else if (slot <= 7)
                    valid = s.opcode == OP_DIAG_1BODY && s.ell == slot - 5 &&
                            s.valley_sign == (slot == 7 ? 1 : -1) &&
                            s.spin_sign == (slot == 7 ? 1 : -1) && s.scale == 1. && !s.avg_spatial;
                else if (slot == 8)
                    valid = s.opcode == OP_SPIN_RAISING_PURE && s.rank == 2 && s.scale == 2.;
                else if (slot == 9)
                    valid = s.opcode == OP_SPIN_RAISING_INSERTED && s.rank == 2 && s.ell == 1 &&
                            s.valley_sign == -1 && s.scale == 1. && s.avg_spatial == int(t.avg);
                else if (slot == 10)
                    valid = s.opcode == OP_PAIR_SINGLET_BLOCK && s.scale == 1.;
                else if (slot == 19)
                    valid = s.opcode == OP_PAIR_STRESS && s.scale == 1.;
                need(valid && !s.component && s.left_matrix == -1 && s.right_matrix == -1,
                     "legacy slot does not match operator descriptor");
                legacy_families |= s.legacy_slot < 8 ? 1 : (s.legacy_slot < 10 ? 2 : 4);
            } else if (s.opcode == OP_PAIR_SINGLET_BLOCK || s.opcode == OP_PAIR_STRESS) {
                need(s.component == 0, "pair-family imaginary output is not implemented");
                legacy_families |= 4;
            } else if (s.opcode == OP_SPIN_RAISING_PURE || s.opcode == OP_SPIN_RAISING_INSERTED ||
                       s.opcode == OP_SPIN_RAISING_CUSTOM_MATRIX) {
                need(s.rank >= 1 && s.rank <= d, "operator rank must lie in 1..2N");
                max_rank = std::max(max_rank, s.rank);
                needs_exclusions |= s.opcode != OP_SPIN_RAISING_PURE;
            }
            if (!entry.plugin && s.legacy_slot < 0 && s.opcode != OP_SPIN_RAISING_PURE &&
                s.opcode != OP_PAIR_SINGLET_BLOCK && s.opcode != OP_PAIR_STRESS &&
                s.opcode != OP_PAIR_STRESS_GEVP) {
                need(s.ell >= 0 && s.ell <= plan.lmax,
                     "angular degree outside plan or orbital space");
                int count = s.avg_spatial ? 2 * s.ell + 1 : 1;
                auto load_matrices = [&](int first, std::vector<int> &ids) {
                    if (first >= 0) {
                        need(first <= plan.nmatrices - count,
                             "matrix component range outside plan");
                        for (int c = 0; c < count; ++c)
                            ids.push_back(first + c);
                        return;
                    }
                    need(plan.bands && (s.valley_sign == -1 || s.valley_sign == 1),
                         "missing angular bands or invalid valley sign");
                    for (int diff = 0; diff <= (s.avg_spatial ? s.ell : 0); ++diff)
                        for (int trans = 0; trans <= (diff != 0); ++trans) {
                            Mat mat(d, d);
                            const double *band =
                                plan.bands + (size_t(s.ell) * (plan.lmax + 1) + diff) * t.n;
                            for (int orb = 0; orb < t.n - diff; ++orb)
                                for (int valley = 0; valley < 2; ++valley) {
                                    int lo = 2 * orb + valley, hi = lo + 2 * diff;
                                    mat(trans ? lo : hi, trans ? hi : lo) =
                                        band[orb] * (valley ? s.valley_sign : 1);
                                }
                            int id = 0;
                            for (; id < int(matrices.size()); ++id)
                                if (matrices[id].data == mat.data)
                                    break;
                            if (id == int(matrices.size()))
                                matrices.push_back(std::move(mat));
                            ids.push_back(id);
                        }
                };
                load_matrices(s.left_matrix, entry.left);
                load_matrices(s.right_matrix, entry.right);
            }
            need(entry.width == s.width, "operator channel width mismatch");
            need(entry.width <= width - offset, "operator plan output width overflow");
            offset += entry.width;
            entries.push_back(std::move(entry));
        }
        need(offset == width && max_rank <= d, "operator plan output width mismatch");
        context = std::make_unique<PairContext>(t, times, matrices, max_rank, needs_exclusions);
        for (const auto &entry : entries) {
            const auto &s = entry.desc;
            if (entry.plugin) {
                for (int r = 1; r <= entry.plugin->max_rank(); ++r)
                    for (auto &spin : context->spins)
                        spin->polynomial.request_insertion_rank(r);
            } else if (s.legacy_slot < 0 && (s.opcode == OP_SPIN_RAISING_INSERTED ||
                                             s.opcode == OP_SPIN_RAISING_CUSTOM_MATRIX))
                for (auto &spin : context->spins)
                    spin->polynomial.request_insertion_rank(s.rank);
        }
        if (legacy_families)
            context->prepare_legacy();
        for (auto &entry : entries)
            if (entry.stress_gevp)
                context->prepare_legacy();
            else if (entry.plugin)
                entry.plugin->prepare_workspace(*context);
    }
    bool requires_svd() const { return max_rank > 0; }
    void reset() {
        if (context->legacy)
            context->legacy->reset();
    }
    static double part(Z z, int component) { return component ? z.imag() : z.real(); }
    void pair(int start, int end, const std::array<Mat, 8> &g, double *out) {
        std::fill_n(out, size_t(3) * width, 0.);
        context->begin(start, end, g);
        if (legacy_families) {
            context->legacy->pair(start, end, g, old.data(), legacy_families);
            context->legacy_ready = legacy_families;
        }
        for (auto &entry : entries) {
            const auto &s = entry.desc;
            double *two = out + entry.offset, *t2 = two + width, *t1 = t2 + width;
            if (entry.stress_gevp) {
                entry.stress_gevp->evaluate(*context,two);
                continue;
            }
            if (entry.plugin) {
                entry.plugin->evaluate(*context, two, t2, t1);
                continue;
            }
            if (s.legacy_slot >= 0 || s.opcode == OP_PAIR_SINGLET_BLOCK ||
                s.opcode == OP_PAIR_STRESS) {
                double amp = s.legacy_slot >= 0 ? 1. : s.scale;
                if (s.opcode == OP_PAIR_SINGLET_BLOCK) {
                    int count = 1 + (tbl.n >= 3) + (tbl.n >= 5);
                    for (int i = 0; i < count; ++i) {
                        t2[i] = amp * old[30 + i];
                        t1[i] = amp * old[50 + i];
                        for (int j = 0; j < count; ++j)
                            two[i * count + j] = amp * amp * old[10 + 3 * i + j];
                    }
                } else {
                    int slot = s.legacy_slot >= 0 ? s.legacy_slot : 19;
                    two[0] = amp * amp * old[slot];
                    t2[0] = amp * old[20 + slot];
                    t1[0] = amp * old[40 + slot];
                }
                if (s.component) {
                    std::fill_n(two, entry.width, 0.);
                    std::fill_n(t2, entry.width, 0.);
                    std::fill_n(t1, entry.width, 0.);
                }
                continue;
            }
            if (s.opcode == OP_SPIN_RAISING_PURE || s.opcode == OP_SPIN_RAISING_INSERTED ||
                s.opcode == OP_SPIN_RAISING_CUSTOM_MATRIX) {
                ScaledComplex value;
                for (int spin = 0; spin < 2; ++spin) {
                    auto &svd = context->svd(spin);
                    if (s.opcode == OP_SPIN_RAISING_PURE)
                        value.re += svd.polynomial.all[s.rank];
                    else
                        for (size_t c = 0; c < entry.left.size(); ++c) {
                            const int lid = entry.left[c], rid = entry.right[c];
                            const Mat &bm = context->insertion(spin, lid, true);
                            const Mat &cm = context->insertion(spin, rid, false);
                            value.add(svd.inserted(s.rank, bm, cm, svd.left_max[lid],
                                                   svd.right_max[rid]));
                        }
                }
                value.multiply(s.scale);
                value.multiply(s.scale);
                value.multiply(.5L / (s.avg_spatial ? 2 * s.ell + 1 : 1));
                two[0] = value.component(s.component);
            } else if (s.opcode == OP_SPIN_FLIP_1BODY) {
                Z value = 0;
                for (size_t c = 0; c < entry.left.size(); ++c)
                    for (int spin = 0; spin < 2; ++spin) {
                        gemm(context->a, matrices[entry.left[c]], g[spin ? 7 : 6], 'C');
                        gemm(context->b, matrices[entry.right[c]], g[spin ? 4 : 5]);
                        value += trace2(context->a, context->b);
                    }
                two[0] = part(value, s.component) * s.scale * s.scale /
                         (s.avg_spatial ? 2 * s.ell + 1 : 1);
            } else if (s.opcode == OP_DIAG_1BODY) {
                need(s.spin_sign == -1 || s.spin_sign == 1, "invalid diagonal spin sign");
                Z value = 0, one2 = 0, one1 = 0;
                for (size_t c = 0; c < entry.left.size(); ++c) {
                    const auto &al = matrices[entry.left[c]], &ar = matrices[entry.right[c]];
                    adjoint_into(context->e, al);
                    Z o2 =
                        trace2(context->e, g[2]) + double(s.spin_sign) * trace2(context->e, g[3]);
                    Z o1 = trace2(ar, g[0]) + double(s.spin_sign) * trace2(ar, g[1]);
                    value += o2 * o1;
                    for (int spin = 0; spin < 2; ++spin) {
                        gemm(context->a, context->e, g[spin ? 7 : 6]);
                        gemm(context->b, ar, g[spin ? 5 : 4]);
                        value += trace2(context->a, context->b);
                    }
                    // Endpoint means refer to M=0 (the first component).
                    if (!c) {
                        one2 = o2;
                        one1 = o1;
                    }
                }
                two[0] = part(value, s.component) * s.scale * s.scale /
                         (s.avg_spatial ? 2 * s.ell + 1 : 1);
                t2[0] = part(one2, s.component) * s.scale;
                t1[0] = part(one1, s.component) * s.scale;
            }
        }
        for (int k = 0; k < 3 * width; ++k)
            need(std::isfinite(out[k]), "nonfinite planned operator");
    }
};
} // namespace dq
