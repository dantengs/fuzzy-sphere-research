#pragma once
#include "operators.hpp"
#include <complex>

namespace dq {

struct TripleWorkspaceRequest {
    std::array<int, 3> ranks{};
    std::array<int, 4> max_singlet_rank{};
    std::array<std::vector<int>, 3> exclusions;
    bool onebody = false, singlet = false, legacy = false;
    void require(int pair, int rank, int insertion_rank = 0) {
        ranks[pair] = std::max(ranks[pair], rank);
        if (insertion_rank)
            exclusions[pair].push_back(insertion_rank);
    }
};

// Ordered slots, rather than numerical time inequalities, set the Wick signs.
// Thus the same formulas also apply when two or all three cuts coincide.
struct TripleContext {
    // A BLAS block carries an exact binary exponent. Very heterogeneous
    // blocks retain separately scaled entries instead of dropping small
    // components during global normalization (they may meet large partners).
    struct SingletBlock {
        Mat value;
        std::vector<ScaledComplex> entries;
        int64_t exponent = 0;
        bool wide = false;
        SingletBlock() = default;
        explicit SingletBlock(int n) : value(n, n), entries(size_t(n) * n) {}
        ScaledComplex &at(int i, int j) { return entries[size_t(j) * value.rows + i]; }
        void zero() { std::fill(entries.begin(), entries.end(), ScaledComplex{}); }
        static void product_add(ScaledComplex &out, const ScaledComplex &a,
                                const ScaledComplex &b, long double sign = 1) {
            out.re += a.re * b.re * Scaled(sign);
            out.re += a.im * b.im * Scaled(-sign);
            out.im += a.re * b.im * Scaled(sign);
            out.im += a.im * b.re * Scaled(sign);
        }
        ScaledComplex get(int i, int j, char trans = 'N') const {
            if (trans != 'N')
                std::swap(i, j);
            ScaledComplex out;
            if (wide)
                out = entries[size_t(j) * value.rows + i];
            else {
                out.re = Scaled(value(i, j).real());
                out.im = Scaled(value(i, j).imag());
                out.re.e += exponent;
                out.im.e += exponent;
            }
            if (trans == 'C')
                out.im.m = -out.im.m;
            return out;
        }
        void finish() {
            int64_t hi = std::numeric_limits<int64_t>::min(),
                    lo = std::numeric_limits<int64_t>::max();
            for (const auto &z : entries)
                for (const auto &x : {z.re, z.im})
                    if (x.m) {
                        hi = std::max(hi, x.e);
                        lo = std::min(lo, x.e);
                    }
            wide = lo <= hi && hi - lo > 450;
            if (wide)
                return;
            exponent = lo <= hi ? hi : 0;
            for (size_t k = 0; k < entries.size(); ++k) {
                const auto &z = entries[k];
                value.data[k] = {z.re.m ? double(std::ldexp(z.re.m, int(z.re.e - exponent))) : 0.,
                                 z.im.m ? double(std::ldexp(z.im.m, int(z.im.e - exponent))) : 0.};
            }
        }
        // Reblock a dense BLAS result directly in binary64. Materialize
        // per-entry exponents only when a shared scale would lose range.
        void normalize_dense(int64_t base) {
            double largest = 0., smallest = std::numeric_limits<double>::infinity();
            for (Z z : value.data)
                for (double c : {std::abs(z.real()), std::abs(z.imag())}) {
                    largest = std::max(largest, c);
                    if (c > 0.)
                        smallest = std::min(smallest, c);
                }
            if (largest == 0.) {
                wide = false;
                exponent = 0;
                return;
            }
            int hi, lo;
            std::frexp(largest, &hi);
            std::frexp(smallest, &lo);
            wide = hi - lo > 450;
            exponent = base + hi;
            if (wide) {
                for (size_t k = 0; k < entries.size(); ++k) {
                    entries[k] = {Scaled(value.data[k].real()), Scaled(value.data[k].imag())};
                    entries[k].re.e += base;
                    entries[k].im.e += base;
                }
            } else if (hi < -1023) {
                for (auto &z : value.data)
                    z = {std::ldexp(z.real(), -hi), std::ldexp(z.imag(), -hi)};
            } else if (hi != 0) {
                const double scale = std::ldexp(1., -hi);
                for (auto &z : value.data)
                    z *= scale;
            }
        }
        template <class F> void load(F element) {
            for (int j = 0; j < value.cols; ++j)
                for (int i = 0; i < value.rows; ++i)
                    value(i, j) = element(i, j);
            normalize_dense(0);
        }
        void multiply(const SingletBlock &a, const SingletBlock &b,
                      char ta = 'N', char tb = 'N') {
            if (!a.wide && !b.wide) {
                gemm(value, a.value, b.value, ta, tb);
                normalize_dense(a.exponent + b.exponent);
                return;
            }
            zero();
            for (int j = 0; j < value.cols; ++j)
                for (int i = 0; i < value.rows; ++i)
                    for (int k = 0; k < value.rows; ++k)
                        product_add(at(i, j), a.get(i, k, ta), b.get(k, j, tb));
            finish();
        }
    };
    struct SingletCoefficients {
        bool ready = false;
        ScaledComplex zeroth;
        std::vector<ScaledComplex> single, pair;
    };
    const Tables &tables;
    const TimeSlots &times;
    const std::vector<Mat> &matrices;
    const std::array<Mat, 18> *greens = nullptr;
    int t1 = 0, tm = 0, t2 = 0;
    int d;
    std::unique_ptr<CorrelatorEstimator> effective;
    std::array<std::unique_ptr<SpinSVD>, 2> outer_svd, middle_svd, early_svd;
    std::array<Mat, 9> wick, product;
    std::array<Mat, 3> source;
    Mat temp, work, scratch;
    std::array<SingletBlock, 2> lu, ru, ld, rd, cross;
    std::array<SingletBlock, 6> singlet_work;
    std::array<SingletBlock, 4> singlet_pair_work;
    std::vector<Z> singlet_fast_pair;
    std::array<bool, 2> tilted_ready{};
    std::array<std::array<SingletCoefficients, 4>, 2> singlet_coefficients;
    std::vector<Scaled> elementary;
    std::vector<int> chosen;
    std::vector<std::complex<long double>> qr;
    TripleContext(const Tables &t, const TimeSlots &slots, const std::vector<Mat> &m,
                  const TripleWorkspaceRequest &request)
        : tables(t), times(slots), matrices(m), d(2 * t.n),
          temp(request.onebody ? 2 * d : 0, request.onebody ? 2 * d : 0), work(d, d), scratch(d, d),
          elementary(d + 1), chosen(d), qr(size_t(d) * d) {
        if (request.legacy)
            effective = std::make_unique<CorrelatorEstimator>(t, slots);
        if (request.onebody) {
            for (auto &a : wick)
                a = Mat(2 * d, 2 * d);
            for (auto &a : product)
                a = Mat(2 * d, 2 * d);
            for (auto &a : source)
                a = Mat(2 * d, 2 * d);
        }
        if (request.singlet) {
            for (auto &a : singlet_work)
                a = SingletBlock(d);
            if (*std::max_element(request.max_singlet_rank.begin(), request.max_singlet_rank.end()) > 1)
                for (auto &a : singlet_pair_work)
                    a = SingletBlock(d);
            if (*std::max_element(request.max_singlet_rank.begin(), request.max_singlet_rank.end()) > 1)
                singlet_fast_pair.resize(size_t(d) * d);
        }
        for (int s = 0; s < 2; ++s) {
            if (request.singlet) {
                lu[s] = ru[s] = ld[s] = rd[s] = cross[s] = SingletBlock(d);
                for (int kind = 0; kind < 4; ++kind) {
                    auto &c = singlet_coefficients[s][kind];
                    if (request.max_singlet_rank[kind])
                        c.single.resize(d);
                    if (request.max_singlet_rank[kind] > 1)
                        c.pair.resize(size_t(d) * d);
                }
            }
            for (int pair = 0; pair < 3; ++pair)
                if (request.ranks[pair]) {
                    auto &ptr =
                        pair == 0 ? early_svd[s] : (pair == 1 ? middle_svd[s] : outer_svd[s]);
                    ptr = std::make_unique<SpinSVD>(d, request.ranks[pair], 0,
                                                    !request.exclusions[pair].empty());
                    for (int r : request.exclusions[pair])
                        ptr->polynomial.request_insertion_rank(r);
                }
        }
    }
    void begin(int a, int b, int c, const std::array<Mat, 18> &g) {
        need(a <= b && b <= c, "invalid ordered triple cuts");
        t1 = a;
        tm = b;
        t2 = c;
        greens = &g;
        tilted_ready.fill(false);
        for (int s = 0; s < 2; ++s) {
            if (outer_svd[s])
                outer_svd[s]->reset();
            if (middle_svd[s])
                middle_svd[s]->reset();
            if (early_svd[s])
                early_svd[s]->reset();
            for (auto &coeff : singlet_coefficients[s])
                coeff.ready = false;
        }
    }
    // Pair index 0=(1,m), 1=(m,2), 2=(1,2).
    const Mat &hole(int pair, int spin) const { return (*greens)[6 + 4 * pair + spin]; }
    const Mat &particle(int pair, int spin) const { return (*greens)[8 + 4 * pair + spin]; }
    const Mat &density(int time, int spin) const { return (*greens)[2 * time + spin]; }
    SpinSVD &outer(int spin) {
        need(bool(outer_svd[spin]), "triple rank workspace absent");
        outer_svd[spin]->prepare(hole(2, 1 - spin));
        return *outer_svd[spin];
    }
    SpinSVD &middle(int spin) {
        need(bool(middle_svd[spin]), "triple rank workspace absent");
        middle_svd[spin]->prepare(hole(1, 1 - spin));
        return *middle_svd[spin];
    }
    SpinSVD &svd(int pair, int spin) {
        need(pair >= 0 && pair < 3 && spin >= 0 && spin < 2, "invalid triple SVD pair");
        if (pair == 2)
            return outer(spin);
        if (pair == 1)
            return middle(spin);
        need(bool(early_svd[spin]), "triple rank workspace absent");
        early_svd[spin]->prepare(hole(0, 1 - spin));
        return *early_svd[spin];
    }
    void build_wick() {
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b) {
                auto &k = wick[3 * a + b];
                k.zero();
                int p = (std::min(a, b) == 0 ? (std::max(a, b) == 1 ? 0 : 2) : 1);
                for (int s = 0; s < 2; ++s) {
                    const auto &v = a == b ? density(a, s) : (a < b ? hole(p, s) : particle(p, s));
                    for (int i = 0; i < d; ++i)
                        for (int j = 0; j < d; ++j)
                            k(s * d + i, s * d + j) = (a > b ? -1. : 1.) * v(i, j);
                }
            }
    }
    void diagonal_source(int slot, const Mat &a, int sign) {
        auto &o = source[slot];
        o.zero();
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j) {
                o(i, j) = a(i, j);
                o(d + i, d + j) = double(sign) * a(i, j);
            }
    }
    void flip_source(int slot, const Mat &a, int created_spin) {
        auto &o = source[slot];
        o.zero();
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j)
                o(created_spin * d + i, (1 - created_spin) * d + j) = a(i, j);
    }
    std::array<Z, 3> onebody() {
        for (int a = 0; a < 3; ++a)
            for (int b = 0; b < 3; ++b)
                gemm(product[3 * a + b], source[a], wick[3 * a + b]);
        Z e = trace(product[0]), m = trace(product[4]), l = trace(product[8]);
        Z em = -trace2(product[1], product[3]);
        Z el = -trace2(product[2], product[6]);
        Z ml = -trace2(product[5], product[7]);
        Z value = e * m * l + em * l + el * m + ml * e;
        gemm(temp, product[7], product[3]);
        value += trace2(temp, product[2]);
        gemm(temp, product[6], product[1]);
        value += trace2(temp, product[5]);
        return {value, m, e * l + el};
    }
    // Squared volume of selected columns, using power-of-two normalization and
    // twice-reorthogonalized QR. We never form the ill-scaled Gram matrix.
    Scaled wedge_volume(const Mat &a, int first, int second) {
        int exponents[2]{};
        int columns[2] = {first, second};
        for (int j = 0; j < 2; ++j) {
            double peak = 0.;
            for (int i = 0; i < d; ++i)
                peak = std::max(peak, std::max(std::abs(a(i, columns[j]).real()),
                                               std::abs(a(i, columns[j]).imag())));
            if (!peak)
                return Scaled{};
            std::frexp(peak, &exponents[j]);
            for (int i = 0; i < d; ++i)
                qr[size_t(j) * d + i] = {
                    std::ldexp((long double)a(i, columns[j]).real(), -exponents[j]),
                    std::ldexp((long double)a(i, columns[j]).imag(), -exponents[j])};
        }
        auto difference = [](long double a, long double b, long double c, long double e) {
            long double ce = c * e;
            return std::fma(a, b, -ce) + std::fma(-c, e, ce);
        };
        Scaled result;
        for (int i = 0; i < d; ++i)
            for (int j = i + 1; j < d; ++j) {
                auto a = qr[i], b = qr[d + j], c = qr[j], e = qr[d + i];
                long double re = difference(a.real(), b.real(), c.real(), e.real()) -
                                 difference(a.imag(), b.imag(), c.imag(), e.imag());
                long double im = difference(a.real(), b.imag(), c.real(), e.imag()) +
                                 difference(a.imag(), b.real(), c.imag(), e.real());
                result += Scaled(re) * Scaled(re);
                result += Scaled(im) * Scaled(im);
            }
        result.e += 2 * (int64_t(exponents[0]) + exponents[1]);
        return result;
    }
    Scaled minor_volume(const Mat &a, int k) {
        Scaled volume(1);
        for (int j = 0; j < k; ++j) {
            int col = chosen[j], exponent = 0;
            double peak = 0;
            for (int i = 0; i < d; ++i)
                peak = std::max(peak,
                                std::max(std::abs(a(i, col).real()), std::abs(a(i, col).imag())));
            if (!peak)
                return Scaled{};
            std::frexp(peak, &exponent);
            for (int i = 0; i < d; ++i)
                qr[size_t(j) * d + i] = {std::ldexp((long double)a(i, col).real(), -exponent),
                                         std::ldexp((long double)a(i, col).imag(), -exponent)};
            for (int pass = 0; pass < 2; ++pass)
                for (int p = 0; p < j; ++p) {
                    std::complex<long double> dot{};
                    for (int i = 0; i < d; ++i)
                        dot += std::conj(qr[size_t(p) * d + i]) * qr[size_t(j) * d + i];
                    for (int i = 0; i < d; ++i)
                        qr[size_t(j) * d + i] -= dot * qr[size_t(p) * d + i];
                }
            long double norm = 0;
            for (int i = 0; i < d; ++i)
                norm += std::norm(qr[size_t(j) * d + i]);
            // QR residuals of nearly proportional columns contain projection
            // roundoff. The compensated exterior product retains tiny true
            // components and gives exact zero for exactly proportional inputs.
            if (k == 2 && j == 1 && norm < 1e-16L)
                return wedge_volume(a, chosen[0], chosen[1]);
            if (!norm)
                return Scaled{};
            Scaled factor(norm);
            factor.e += 2 * int64_t(exponent);
            volume = volume * factor;
            norm = std::sqrt(norm);
            for (int i = 0; i < d; ++i)
                qr[size_t(j) * d + i] /= norm;
        }
        return volume;
    }
    Scaled mixed(int spin, int r1, int rm) {
        auto &a = r1 >= rm ? outer(spin) : middle(spin);
        const Mat &b = r1 >= rm ? hole(1, 1 - spin) : hole(2, 1 - spin);
        int ra = std::max(r1, rm), rb = std::min(r1, rm);
        gemm(work, b, a.v);
        if (rb <= 2)
            a.polynomial.prepare_exclusions();
        Scaled answer;
        for (int j = 0; j < rb; ++j)
            chosen[j] = j;
        for (;;) {
            Scaled weight;
            if (rb == 1)
                weight = a.polynomial.one(chosen[0], ra);
            else if (rb == 2)
                weight = a.polynomial.two(chosen[0], chosen[1], ra);
            else {
                std::fill(elementary.begin(), elementary.end(), Scaled{});
                elementary[0] = Scaled(1);
                int p = 0, seen = 0;
                for (int i = 0; i < d; ++i) {
                    if (p < rb && chosen[p] == i) {
                        ++p;
                        continue;
                    }
                    ++seen;
                    for (int k = std::min(ra, seen); k > 0; --k)
                        elementary[k] += a.polynomial.lambda[i] * elementary[k - 1];
                }
                weight = elementary[ra];
            }
            answer += minor_volume(work, rb) * weight;
            int j = rb - 1;
            while (j >= 0 && chosen[j] == d - rb + j)
                --j;
            if (j < 0)
                break;
            ++chosen[j];
            for (int k = j + 1; k < rb; ++k)
                chosen[k] = chosen[k - 1] + 1;
        }
        return answer;
    }
    void prepare_fast_singlet(int spin, int kind) {
        auto &out = singlet_coefficients[spin][kind];
        const auto &lup = lu[spin], &rup = ru[spin], &ldn = ld[spin], &rdn = rd[spin],
                   &cr = cross[spin];
        // Bounds apply to individual real/imaginary components, not |z|:
        // a small component must not disappear beside a large component.
        // With these bounds the unscaled coefficient products lie between
        // 2^-700 and 2^500 before dimension factors. The block exponents are
        // restored only through Scaled, so uniform tilts of any size are safe.
        auto moderate = [](const Mat &a) {
            for (Z z : a.data)
                for (double x : {z.real(), z.imag()})
                    if (x && (std::abs(x) < 0x1p-100 || std::abs(x) > 0x1p100))
                        return false;
            return true;
        };
        for (const auto *a : {&lup, &rup, &ldn, &rdn, &cr})
            if (a->wide || !moderate(a->value))
                return;
        if (!moderate(density(1, spin)) || !moderate(density(1, 1 - spin)))
            return;
        for (int mode = 0; mode < tables.modes; ++mode) {
            // The stress table contains only the V0 modes.
            const double w = tables.group[mode] == 0 ? tables.stress[mode] : 1.;
            if (w && (std::abs(w) < 0x1p-100 || std::abs(w) > 0x1p100))
                return;
            for (int a = 0; a < tables.n; ++a) {
                double x = tables.pair[mode * tables.n + a];
                if (x && (std::abs(x) < 0x1p-100 || std::abs(x) > 0x1p100))
                    return;
            }
        }
        auto &eu = singlet_work[3].value, &ed = singlet_work[4].value,
             &ec = singlet_work[5].value;
        eu.zero(); ed.zero(); ec.zero();
        Z zeroth{};
        if (!out.pair.empty())
            std::fill(singlet_fast_pair.begin(), singlet_fast_pair.end(), Z{});
        for (int mode = 0; mode < tables.modes; ++mode) {
            int group = tables.group[mode];
            if (kind == 3 ? group != 0 : group != kind)
                continue;
            const int *partner = tables.partner + mode * tables.n;
            const double *coef = tables.pair + mode * tables.n;
            const double mw = kind == 3 ? tables.stress[mode] : 1.;
            for (int aa = 0; aa < tables.n; ++aa)
                for (int bb = 0; bb < tables.n; ++bb) {
                    if (!coef[aa] || !coef[bb])
                        continue;
                    int ar = partner[aa], br = partner[bb];
                    double w = mw * coef[ar] * coef[br];
                    for (int vr = 0; vr < 2; ++vr)
                        for (int vc = 0; vc < 2; ++vc) {
                            int a = 2 * ar + vr, b = 2 * br + vc,
                                c = 2 * aa + 1 - vr, e = 2 * bb + 1 - vc;
                            if (spin) { std::swap(a, c); std::swap(b, e); }
                            Z up = density(1, spin)(a, b), dn = density(1, 1 - spin)(c, e);
                            if (!effective)
                                zeroth += w * up * dn;
                            eu(b, a) += w * dn;
                            ed(e, c) += w * up;
                            ec(b, c) += w * cr.value(a, e);
                        }
                }
            if (!out.pair.empty()) {
                auto &left = singlet_pair_work[0].value, &right = singlet_pair_work[1].value,
                     &x = singlet_pair_work[2].value, &y = singlet_pair_work[3].value;
                int active = 0;
                for (int aa = 0; aa < tables.n; ++aa)
                    active += coef[aa] != 0.;
                const int kdim = 2 * active;
                if (!kdim)
                    continue;
                left.rows = d; left.cols = kdim;
                right.rows = kdim; right.cols = d;
                int k = 0;
                for (int aa = 0; aa < tables.n; ++aa) {
                    if (!coef[aa])
                        continue;
                    int ar = partner[aa];
                    for (int vr = 0; vr < 2; ++vr, ++k) {
                        int a = 2 * ar + vr, c = 2 * aa + 1 - vr;
                        if (spin) std::swap(a, c);
                        for (int i = 0; i < d; ++i) {
                            left(i, k) = lup.value(a, i);
                            right(k, i) = coef[ar] * ldn.value(c, i);
                        }
                    }
                }
                gemm(x, left, right);
                k = 0;
                for (int aa = 0; aa < tables.n; ++aa) {
                    if (!coef[aa])
                        continue;
                    int ar = partner[aa];
                    for (int vr = 0; vr < 2; ++vr, ++k) {
                        int a = 2 * ar + vr, c = 2 * aa + 1 - vr;
                        if (spin) std::swap(a, c);
                        for (int i = 0; i < d; ++i) {
                            left(i, k) = coef[ar] * rup.value(i, a);
                            right(k, i) = rdn.value(i, c);
                        }
                    }
                }
                gemm(y, left, right);
                left.rows = left.cols = right.rows = right.cols = d;
                for (int i = 0; i < d; ++i)
                    for (int j = 0; j < d; ++j)
                        if (i != j)
                            singlet_fast_pair[size_t(i) * d + j] += mw * x(i, j) * (y(j, i) - y(i, j));
            }
        }
        auto save = [](Z z, int64_t exponent) {
            ScaledComplex c{Scaled(z.real()), Scaled(z.imag())};
            c.re.e += exponent; c.im.e += exponent;
            return c;
        };
        // Effective retains the complex VEV; the range guard above makes its
        // ordinary arithmetic safe. The wide path keeps its scaled Wick sum.
        if (effective)
            zeroth = effective->effective(tm, density(1, 0), density(1, 1))[kind].vev;
        out.zeroth = save(zeroth, 0);
        auto &a0 = singlet_work[0].value, &a1 = singlet_work[1].value,
             &a2 = singlet_work[2].value;
        gemm(a0, eu, lup.value);
        gemm(a1, ed, ldn.value);
        gemm(a2, ec, ldn.value);
        for (int i = 0; i < d; ++i) {
            Z u{}, v{}, w{};
            for (int k = 0; k < d; ++k) {
                u += rup.value(i, k) * a0(k, i);
                v -= rdn.value(i, k) * a1(k, i);
                w -= rup.value(i, k) * a2(k, i);
            }
            out.single[i] = save(u, lup.exponent + rup.exponent);
            out.single[i].add(save(v, ldn.exponent + rdn.exponent));
            out.single[i].add(save(w, cr.exponent + ldn.exponent + rup.exponent));
        }
        if (!out.pair.empty())
            for (size_t k = 0; k < out.pair.size(); ++k)
                out.pair[k] = save(singlet_fast_pair[k],
                                  lup.exponent + rup.exponent + ldn.exponent + rdn.exponent);
        out.ready = true;
    }
    // Inserting a neutral pair operator differentiates the exterior-power
    // generating determinant twice. The i=j term cancels analytically; the
    // remaining weights are positive exclusion polynomials (no inverses).
    ScaledComplex singlet(int spin, int rank, int kind) {
        auto &s = outer(spin);
        auto &p = s.polynomial;
        if (rank > 1)
            p.prepare_exclusions();
        auto &coefficients = singlet_coefficients[spin][kind];
        auto &lu = this->lu[spin], &ru = this->ru[spin], &ld = this->ld[spin], &rd = this->rd[spin],
             &cross = this->cross[spin];
        auto &a0 = singlet_work[0], &a1 = singlet_work[1], &a2 = singlet_work[2];
        auto &eu = singlet_work[3], &ed = singlet_work[4], &ec = singlet_work[5];
        if (!tilted_ready[spin]) {
            a0.load([&](int i, int j) { return double(signj(i)) * hole(2, 1 - spin)(i, j); });
            a1.load([&](int i, int j) { return particle(0, spin)(i, j); });
            a2.multiply(a1, a0);
            a0.load([&](int i, int j) { return s.v(i, j); });
            lu.multiply(a2, a0);
            a1.load([&](int i, int j) { return double(signj(i)) * particle(1, spin)(i, j); });
            ru.multiply(a0, a1, 'C');
            a1.load([&](int i, int j) { return hole(1, 1 - spin)(i, j); });
            ld.multiply(a1, a0);
            a1.load([&](int i, int j) {
                return double(signj(i) * signj(j)) * particle(2, spin)(i, j);
            });
            a2.load([&](int i, int j) { return hole(0, 1 - spin)(i, j); });
            eu.multiply(a1, a2);
            rd.multiply(a0, eu, 'C');
            a0.load([&](int i, int j) { return double(signj(i)) * hole(0, 1 - spin)(i, j); });
            a1.load([&](int i, int j) { return particle(0, spin)(i, j); });
            cross.multiply(a1, a0);
            tilted_ready[spin] = true;
        }
        if (!coefficients.ready)
            prepare_fast_singlet(spin, kind);
        if (!coefficients.ready) {
            coefficients.zeroth = {};
            std::fill(coefficients.single.begin(), coefficients.single.end(), ScaledComplex{});
            std::fill(coefficients.pair.begin(), coefficients.pair.end(), ScaledComplex{});
            eu.zero();
            ed.zero();
            ec.zero();
            for (int mode = 0; mode < tables.modes; ++mode) {
                int group = tables.group[mode];
                if (kind == 3 ? group != 0 : group != kind)
                    continue;
                const int *partner = tables.partner + mode * tables.n;
                const double *coef = tables.pair + mode * tables.n;
                double mode_weight = kind == 3 ? tables.stress[mode] : 1.;
                for (int aa = 0; aa < tables.n; ++aa)
                    for (int bb = 0; bb < tables.n; ++bb) {
                        int ar = partner[aa], br = partner[bb];
                        if (!coef[aa] || !coef[bb])
                            continue;
                        Scaled weight = Scaled(mode_weight) * Scaled(coef[ar]) * Scaled(coef[br]);
                        for (int vr = 0; vr < 2; ++vr)
                            for (int vc = 0; vc < 2; ++vc) {
                                int a = 2 * ar + vr, b = 2 * br + vc, c = 2 * aa + 1 - vr,
                                    e = 2 * bb + 1 - vc;
                                if (spin) {
                                    std::swap(a, c);
                                    std::swap(b, e);
                                }
                                Z up = density(1, spin)(a, b), dn = density(1, 1 - spin)(c, e);
                                coefficients.zeroth.add(up, dn, weight);
                                eu.at(b, a).add(dn, 1., weight);
                                ed.at(e, c).add(up, 1., weight);
                                auto z = cross.get(a, e);
                                ec.at(b, c).re += z.re * weight;
                                ec.at(b, c).im += z.im * weight;
                            }
                    }
                if (!coefficients.pair.empty()) {
                    auto &left = singlet_pair_work[0], &right = singlet_pair_work[1],
                         &x = singlet_pair_work[2], &y = singlet_pair_work[3];
                    // Compact mode factors. No conjugation: these are the
                    // ordered Wick contractions, X_ij (Y_ji - Y_ij).
                    left.zero();
                    right.zero();
                    for (int aa = 0; aa < tables.n; ++aa)
                        for (int vr = 0; vr < 2; ++vr) {
                            if (!coef[aa])
                                continue;
                            int ar = partner[aa], a = 2 * ar + vr, c = 2 * aa + 1 - vr;
                            if (spin)
                                std::swap(a, c);
                            Scaled weight(coef[aa] ? coef[ar] : 0.);
                            for (int i = 0; i < d; ++i) {
                                auto z = ld.get(c, i);
                                left.at(a, i) = {z.re * weight, z.im * weight};
                                z = rd.get(i, c);
                                right.at(a, i) = {z.re * weight, z.im * weight};
                            }
                        }
                    left.finish();
                    right.finish();
                    x.multiply(lu, left, 'T');
                    y.multiply(ru, right);
                    for (int i = 0; i < d; ++i)
                        for (int j = 0; j < d; ++j)
                            if (i != j) {
                                auto xx = x.get(i, j), yy = y.get(j, i), zz = y.get(i, j);
                                auto &two = coefficients.pair[size_t(i) * d + j];
                                SingletBlock::product_add(two, xx, yy, mode_weight);
                                SingletBlock::product_add(two, xx, zz, -mode_weight);
                            }
                }
            }
            eu.finish();
            ed.finish();
            ec.finish();
            // Effective matrices preserve the original ordered spin indices.
            a0.multiply(eu, lu);
            a1.multiply(ed, ld);
            a2.multiply(ec, ld);
            for (int i = 0; i < d; ++i)
                for (int k = 0; k < d; ++k) {
                    auto &one = coefficients.single[i];
                    SingletBlock::product_add(one, ru.get(i, k), a0.get(k, i));
                    SingletBlock::product_add(one, rd.get(i, k), a1.get(k, i), -1);
                    SingletBlock::product_add(one, ru.get(i, k), a2.get(k, i), -1);
                }
            coefficients.ready = true;
        }
        ScaledComplex result;
        auto accumulate = [&](const ScaledComplex &c, const Scaled &weight) {
            result.re += c.re * weight;
            result.im += c.im * weight;
        };
        accumulate(coefficients.zeroth, p.all[rank]);
        for (int i = 0; i < d; ++i) {
            accumulate(coefficients.single[i], rank == 1 ? Scaled(1) : p.one(i, rank - 1));
            if (rank > 1)
                for (int j = 0; j < d; ++j)
                    if (i != j)
                        accumulate(coefficients.pair[size_t(i) * d + j], p.two(i, j, rank - 2));
        }
        return result;
    }
};

struct TripleOperatorPlugin {
    virtual ~TripleOperatorPlugin() = default;
    virtual int width() const = 0;
    virtual int max_rank() const { return 0; }
    virtual void prepare_workspace(TripleContext &) {}
    virtual void evaluate(TripleContext &, double *three, double *mid, double *outer) = 0;
};
using TripleOperatorFactory =
    std::unique_ptr<TripleOperatorPlugin> (*)(const dq_triple_channel_desc &, const Tables &);
inline std::map<int, TripleOperatorFactory> &triple_operator_registry() {
    static std::map<int, TripleOperatorFactory> registry;
    return registry;
}
inline void register_triple_operator(int opcode, TripleOperatorFactory factory) {
    need(opcode >= 1000 && factory && !triple_operator_registry().count(opcode),
         "invalid or duplicate triple plugin opcode");
    triple_operator_registry().emplace(opcode, factory);
}
struct TriplePlanEntry {
    dq_triple_channel_desc desc{};
    int offset = 0;
    std::unique_ptr<TripleOperatorPlugin> plugin;
};
struct TripleEstimator {
    const Tables &tables;
    int width, max_rank = 0;
    TripleWorkspaceRequest request;
    std::vector<Mat> matrices;
    std::vector<dq_triple_term> terms;
    std::vector<TriplePlanEntry> entries;
    std::unique_ptr<TripleContext> context;
    TripleEstimator(const Tables &t, const TimeSlots &slots, const dq_triple_plan &plan)
        : tables(t), width(plan.width) {
        need(t.n > 0 && t.n < std::numeric_limits<int>::max() / 4 && plan.count > 0 && width > 0 &&
                 width <= std::numeric_limits<int>::max() / 3 && plan.channels &&
                 plan.nterms >= 0 && plan.nmatrices >= 0 && (!plan.nterms || plan.terms) &&
                 (!plan.nmatrices || plan.matrices),
             "invalid triple plan");
        int d = 2 * t.n;
        need(size_t(d) <= std::numeric_limits<size_t>::max() / size_t(d) / sizeof(Z) &&
                 size_t(plan.nmatrices) <=
                     std::numeric_limits<size_t>::max() / size_t(d) / size_t(d) / sizeof(Z),
             "triple matrix storage size overflow");
        const auto *input = static_cast<const Z *>(plan.matrices);
        for (int k = 0; k < plan.nmatrices; ++k) {
            matrices.emplace_back(d, d);
            for (int i = 0; i < d; ++i)
                for (int j = 0; j < d; ++j)
                    matrices.back()(i, j) = input[(size_t(k) * d + i) * d + j];
            finite(matrices.back());
        }
        if (plan.nterms)
            terms.assign(plan.terms, plan.terms + plan.nterms);
        for (const auto &term : terms)
            need(term.late >= 0 && term.late < plan.nmatrices && term.mid >= 0 &&
                     term.mid < plan.nmatrices && term.early >= 0 && term.early < plan.nmatrices &&
                     std::isfinite(term.real) && std::isfinite(term.imag),
                 "invalid triple term");
        int offset = 0;
        for (int k = 0; k < plan.count; ++k) {
            TriplePlanEntry entry;
            entry.desc = plan.channels[k];
            entry.offset = offset;
            const auto &s = entry.desc;
            need(std::isfinite(s.scale) && (s.component == 0 || s.component == 1) && s.width > 0 &&
                     s.width <= width - offset && s.first_term >= 0 && s.nterms >= 0 &&
                     s.first_term <= plan.nterms - s.nterms,
                 "invalid triple channel");
            if (s.opcode == 1) {
                need(s.rank1 >= 1 && s.rankm >= 1 && s.rank1 <= d - s.rankm && s.width == 1 &&
                         s.conjugate_sign == 1,
                     "invalid pure triple ranks");
                max_rank = std::max(max_rank, s.rank1 + s.rankm);
                int large = std::max(s.rank1, s.rankm), small = std::min(s.rank1, s.rankm);
                request.require(s.rank1 >= s.rankm ? 2 : 1, large + (small <= 2),
                                small <= 2 ? large + 1 : 0);
            } else if (s.opcode == 2) {
                need((s.kind == 0 || s.kind == 1) && s.nterms > 0 &&
                         s.nterms <= (std::numeric_limits<int>::max() - 1) / 2 &&
                         s.width == 1 + 2 * s.nterms && (s.sm == 1 || s.sm == -1) &&
                         (s.s1 == 1 || s.s1 == -1) && (s.s2 == 1 || s.s2 == -1) &&
                         (s.conjugate_sign == 1 || s.conjugate_sign == -1),
                     "invalid one-body triple");
                request.onebody = true;
            } else if (s.opcode == 3) {
                need(s.rank1 >= 1 && s.rank1 <= d && s.kind >= 0 && s.kind <= 3 && s.width == 1 &&
                         s.conjugate_sign == 1,
                     "invalid singlet triple");
                max_rank = std::max(max_rank, s.rank1);
                request.require(2, s.rank1, s.rank1 == 1 ? 0 : s.rank1);
                request.singlet = request.legacy = true;
                request.max_singlet_rank[s.kind] =
                    std::max(request.max_singlet_rank[s.kind], s.rank1);
            } else {
                auto found = triple_operator_registry().find(s.opcode);
                need(s.opcode >= 1000 && found != triple_operator_registry().end(),
                     "unknown triple plugin opcode");
                entry.plugin = found->second(s, t);
                need(entry.plugin && entry.plugin->width() == s.width &&
                         entry.plugin->max_rank() >= 0 && entry.plugin->max_rank() <= d,
                     "invalid triple plugin");
                max_rank = std::max(max_rank, entry.plugin->max_rank());
                request.onebody = request.singlet = request.legacy = true;
                for (auto &rank : request.max_singlet_rank)
                    rank = std::max(rank, entry.plugin->max_rank());
                for (int pair = 0; pair < 3; ++pair)
                    for (int r = 1; r <= entry.plugin->max_rank(); ++r)
                        request.require(pair, entry.plugin->max_rank(), r);
            }
            offset += s.width;
            entries.push_back(std::move(entry));
        }
        need(offset == width, "triple output width mismatch");
        context = std::make_unique<TripleContext>(t, slots, matrices, request);
        for (auto &entry : entries)
            if (entry.plugin)
                entry.plugin->prepare_workspace(*context);
    }
    void reset() {
        if (context->effective)
            context->effective->reset();
    }
    void triple(int t1, int tm, int t2, const std::array<Mat, 18> &g, double *out) {
        std::fill_n(out, size_t(3) * width, 0.);
        context->begin(t1, tm, t2, g);
        bool wick_ready = false;
        for (auto &entry : entries) {
            const auto &s = entry.desc;
            double *three = out + entry.offset, *mid = three + width, *outer = mid + width;
            if (entry.plugin) {
                entry.plugin->evaluate(*context, three, mid, outer);
                continue;
            }
            if (s.opcode == 1) {
                Scaled sum;
                for (int spin = 0; spin < 2; ++spin)
                    sum += context->mixed(spin, s.rank1, s.rankm);
                three[0] = s.component ? 0. : (sum * Scaled(.5L) * Scaled(s.scale)).value();
            } else if (s.opcode == 3) {
                ScaledComplex sum;
                Scaled two;
                for (int spin = 0; spin < 2; ++spin) {
                    sum.add(context->singlet(spin, s.rank1, s.kind));
                    two += context->outer(spin).polynomial.all[s.rank1];
                }
                sum.multiply(.5L);
                sum.multiply(s.scale);
                three[0] = sum.component(s.component);
                // The wide singlet path must not recompute its VEV in
                // binary64: individual density products can exceed range.
                mid[0] = context->singlet_coefficients[0][s.kind].zeroth.component(s.component);
                outer[0] = (two * Scaled(.5L)).value();
            } else {
                if (!wick_ready) {
                    context->build_wick();
                    wick_ready = true;
                }
                Z value{}, mid_value{}, outer_value{};
                for (int k = 0; k < s.nterms; ++k) {
                    const auto &term = terms[s.first_term + k];
                    Z coefficient(term.real, term.imag);
                    const auto &late = matrices[term.late], &middle = matrices[term.mid],
                               &early = matrices[term.early];
                    context->diagonal_source(1, middle, s.sm);
                    std::array<Z, 3> val{};
                    Z connected_outer{};
                    if (s.kind == 1) {
                        context->diagonal_source(0, early, s.s1);
                        context->diagonal_source(2, late, s.s2);
                        val = context->onebody();
                        connected_outer = val[2];
                    } else {
                        for (int spin = 0; spin < 2; ++spin) {
                            context->flip_source(0, early, spin);
                            context->flip_source(2, late, 1 - spin);
                            auto orientation = context->onebody();
                            val[0] += .5 * double(spin ? s.conjugate_sign : 1) * orientation[0];
                            val[1] = orientation[1];
                            val[2] += .5 * orientation[2];
                            connected_outer +=
                                .5 * double(spin ? s.conjugate_sign : 1) * orientation[2];
                        }
                    }
                    value += coefficient * val[0];
                    mid_value += coefficient * val[1];
                    outer_value += coefficient * val[2];
                    mid[1 + 2 * k] = val[1].real();
                    mid[2 + 2 * k] = val[1].imag();
                    outer[1 + 2 * k] = connected_outer.real();
                    outer[2 + 2 * k] = connected_outer.imag();
                }
                three[0] = s.scale * PlanEstimator::part(value, s.component);
                mid[0] = PlanEstimator::part(mid_value, s.component);
                outer[0] = PlanEstimator::part(outer_value, s.component);
            }
        }
        for (int k = 0; k < 3 * width; ++k)
            need(std::isfinite(out[k]), "nonfinite triple observable");
    }
};
} // namespace dq
