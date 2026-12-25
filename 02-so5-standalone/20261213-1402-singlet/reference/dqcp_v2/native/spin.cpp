// Batched SO(5) multiplets. Each row is one (endpoint pair, chain).
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <new>
#include <stdexcept>
#include <vector>

#ifdef __FAST_MATH__
#error "Tensor cancellation checks require IEEE floating-point semantics."
#endif
#if defined(_WIN32)
#define DQCP_EXPORT extern "C" __declspec(dllexport)
#else
#define DQCP_EXPORT extern "C" __attribute__((visibility("default")))
#endif

namespace {
using Z = std::complex<double>;
static_assert(sizeof(Z) == 2 * sizeof(double), "complex128 ABI required");

double sign(int i) { return (i & 1) ? -1. : 1.; }

// Python verifies that each real operator C = JA has at most one nonzero
// per column. A zero column has value zero and an arbitrary valid row.
struct Operators {
    const int *row;
    const double *value;

    Operators offset(int k) const { return {row+k, value+k}; }
    bool valid(int d, int count) const {
        if (!row || !value) return false;
        for (int i = 0; i < count*d; ++i)
            if (row[i] < 0 || row[i] >= d || !std::isfinite(value[i])) return false;
        return true;
    }
};

// X = JG and H_down = J X^dagger. F(P,Q) = tr(C^dagger P C Q^dagger).
// For one-body channels the contraction is simply F(X,X).
void one_body(int d, int count, Operators ops, const Z *x, Z *out) {
    for (int k = 0; k < count; ++k) {
        const auto [r, v] = ops.offset(k*d);
        Z sum{};
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j)
                sum += (v[i]*v[j])*x[r[i]*d+r[j]]*std::conj(x[i*d+j]);
        out[k] = sum;
    }
}

// For tensors A0 = J, C = JB. Cyclicity turns the two exchange traces
// into F(X,Y) and F(Y,X) with Y = XX^dagger X, shared across all four M.
template<typename Real>
Real tensors(int d, Operators ops, const std::complex<Real> *x,
             std::complex<Real> *u, std::complex<Real> *y, Z *out) {
    using W = std::complex<Real>;
    Real norm2 = 0;
    for (int i = 0; i < d*d; ++i) norm2 += std::norm(x[i]);
    for (int i = 0; i < d; ++i) {
        for (int j = 0; j <= i; ++j) {
            W sum{};
            for (int k = 0; k < d; ++k) sum += x[i*d+k]*std::conj(x[j*d+k]);
            u[i*d+j] = sum;
            u[j*d+i] = std::conj(sum);
        }
    }
    std::fill_n(y, d*d, W{});
    for (int i = 0; i < d; ++i)
        for (int k = 0; k < d; ++k)
            for (int j = 0; j < d; ++j)
                y[i*d+j] += u[i*d+k]*x[k*d+j];
    W sum_dt{};
    for (int k = 0; k < 4; ++k) {
        const auto [r, v] = ops.offset(k*d);
        W f{}, xc{}, cx{}, fxy{}, fyx{};
        for (int i = 0; i < d; ++i) {
            for (int j = 0; j < d; ++j) {
                const int source = r[i]*d+r[j], ij = i*d+j;
                const Real a = v[i], b = v[j];
                const W xbar = std::conj(x[ij]);
                f += (a*b)*x[source]*xbar;
                xc += b*x[i*d+r[j]]*xbar;
                cx += a*x[r[i]*d+j]*xbar;
                fxy += (a*b)*x[source]*std::conj(y[ij]);
                fyx += (a*b)*y[source]*xbar;
            }
        }
        const W value = norm2*f + xc*cx - fxy - fyx;
        out[k] = Z(value);
        if (k != 0) sum_dt += value;
    }
    // On refinement average before casting the three large terms to double.
    out[4] = Z(sum_dt / Real(3));
    return norm2;
}

bool cancellation(double norm2, const Z *t) {
    // The dT average can cancel even when its three M components are large.
    // The scale ratio triggers a recomputation, it is not an error bound.
    double smallest = std::abs(t[4]);
    for (int k = 0; k < 4; ++k) smallest = std::min(smallest, std::abs(t[k]));
    return norm2*norm2 > 4096.*std::max(1., smallest);
}

template<int fixed_dim>
int run(int dim, std::size_t count, const Z *input, Operators ops, Z *output,
        bool current_only, bool guarded, std::size_t *refined) {
    const int d = fixed_dim ? fixed_dim : dim;
    const int size = d*d;
    const int one = current_only ? 3 : (d == 4 ? 7 : 17);  // N=2 omits ell=2
    const int width = current_only ? 3 : one+8;  // phi_para, T, dT, mean dT and two endpoints
    if (!ops.valid(d, current_only ? one : one+4)) return 1;
    std::vector<Z> work((current_only ? 1u : 3u)*size);
    Z *x = work.data();
    std::vector<std::complex<long double>> extended;
    for (std::size_t p = 0; p < count; ++p) {
        const Z *late = input + p*(current_only ? 1 : 4)*size;
        const Z *g = current_only ? late : late+2*size;
        Z *out = output + p*width;
        for (int i = 0; i < d; ++i)
            for (int j = 0; j < d; ++j) x[i*d+j] = sign(i)*g[i*d+j];
        one_body(d, one, ops, x, out);
        if (!current_only) {
            const Z *early = late+size, *h = g+size;
            // tr(JD) - tr(J(I-JD^dagger J)) = 2 Re tr(JD).
            double ep = 0., lp = 0.;
            Z cross{};
            for (int i = 0; i < d; ++i) {
                ep += sign(i)*early[i*d+i].real();
                lp += sign(i)*late[i*d+i].real();
                for (int j = 0; j < d; ++j) cross += x[i*d+j]*(sign(j)*h[j*d+i]);
            }
            out[one+6] = 2*ep;
            out[one+7] = 2*lp;
            out[one] = out[one+6]*out[one+7] + 2*cross.real();
            const Operators top = ops.offset(one*d);
            Z *t = out+one+1;
            const double norm2 = tensors(d, top, x, x+size, x+2*size, t);
            if (guarded && cancellation(norm2, t)) {
                extended.resize(3u*size);
                auto *ex = extended.data();
                std::copy_n(x, size, ex);
                tensors(d, top, ex, ex+size, ex+2*size, t);
                ++*refined;
            }
        }
        for (int k = 0; k < width; ++k)
            if (!std::isfinite(out[k].real()) || !std::isfinite(out[k].imag())) return 2;
    }
    return 0;
}

int dispatch(int d, std::size_t count, const Z *input, Operators ops, Z *out,
             bool current_only, bool guarded, std::size_t *refined) noexcept {
    // Matrix offsets within one row use int. The batch dimension uses size_t.
    if (d < 4 || d % 2 || d > std::numeric_limits<int>::max()/4/d ||
        count > std::numeric_limits<std::size_t>::max()/sizeof(Z)/4/d/d ||
        !count || !input || !out) return 1;
    if (guarded && std::numeric_limits<long double>::digits < 64) return 3;
    try {
        if (d == 16) return run<16>(d, count, input, ops, out, current_only, guarded, refined);
        if (d == 24) return run<24>(d, count, input, ops, out, current_only, guarded, refined);
        return run<0>(d, count, input, ops, out, current_only, guarded, refined);
    } catch (const std::bad_alloc&) { return 4; }
      catch (const std::length_error&) { return 4; }
}
}  // namespace

// input[count,4,d,d] in (late, early, G, H) order; output[count, 15 or 25].
DQCP_EXPORT int dqcp_v2_spin(int d, std::size_t count, const Z *input, const int *row,
                             const double *value, Z *out, int guarded, std::size_t *refined) noexcept {
    if (!refined || (guarded != 0 && guarded != 1)) return 1;
    *refined = 0;
    return dispatch(d, count, input, {row, value}, out, false, guarded, refined);
}

// input[count,d,d] contains G only. output[count,3] retains each M separately.
DQCP_EXPORT int dqcp_v2_spin_current(int d, std::size_t count, const Z *input, const int *row,
                                     const double *value, Z *out) noexcept {
    return dispatch(d, count, input, {row, value}, out, true, false, nullptr);
}
