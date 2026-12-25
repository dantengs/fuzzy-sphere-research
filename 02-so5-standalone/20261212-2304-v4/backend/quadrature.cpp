// Single-threaded rank-one quadrature layer for the SO(5) v2 propagator.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <limits>
#include <new>
#include <stdexcept>
#include <vector>

#if defined(_WIN32)
#define DQCP_EXPORT extern "C" __declspec(dllexport)
#else
#define DQCP_EXPORT extern "C" __attribute__((visibility("default")))
#endif

#if defined(__FAST_MATH__)
#error "This kernel requires ordinary IEEE floating-point semantics."
#endif

namespace {

using Complex = std::complex<double>;
using ValleyMatrix = std::array<std::array<Complex, 2>, 2>;

// Append the exact two-by-two factor for one auxiliary field, on the right.
void append_field(ValleyMatrix& matrix, int channel, double argument) {
    if (channel == 0 || channel == 3) {
        const Complex phase(std::cos(argument), std::sin(argument));
        const Complex other = channel == 0 ? phase : std::conj(phase);
        for (auto& row : matrix) {
            row[0] *= phase;
            row[1] *= other;
        }
        return;
    }

    const double diagonal = std::cosh(argument);
    const double mixing = std::sinh(argument);
    for (auto& row : matrix) {
        const Complex left = row[0];
        const Complex right = row[1];
        if (channel == 1) {
            row[0] = left * diagonal + right * mixing;
            row[1] = left * mixing + right * diagonal;
        } else {
            const Complex i_right(-right.imag(), right.real());
            const Complex minus_i_left(left.imag(), -left.real());
            row[0] = left * diagonal + i_right * mixing;
            row[1] = minus_i_left * mixing + right * diagonal;
        }
    }
}

// Specialize common cluster sizes for vectorization; all other sizes use
// exactly the same arithmetic with dynamically sized, reusable storage.
template<std::size_t Size>
auto buffer(std::size_t length) {
    if constexpr (Size == 0)
        return std::vector<double>(length);
    else
        return std::array<double, Size>{};
}

template<int FixedN>
int layer_batch(int runtime_n, int chains, const double* fields, std::size_t width,
                const double* u_hat, const double* rho,
                double g, double dt, double* out) {
    const int n = FixedN == 0 ? runtime_n : FixedN;
    const int dim = 2 * n;
    const std::size_t points = std::size_t(n) * (dim - 1);
    constexpr int fixed_dim = 2 * FixedN;
    auto real = buffer<fixed_dim * fixed_dim>(std::size_t(dim) * dim);
    auto imag = buffer<fixed_dim * fixed_dim>(real.size());
    auto projected_real = buffer<2 * fixed_dim>(2 * std::size_t(dim));
    auto projected_imag = buffer<2 * fixed_dim>(projected_real.size());
    auto w_real = buffer<2 * fixed_dim>(projected_real.size());
    auto w_imag = buffer<2 * fixed_dim>(projected_real.size());

    const std::array<double, 4> magnitudes{1.0 - g / 4, g / 4, g / 4, g / 4};
    std::array<double, 4> scale{};
    std::array<int, 4> active{};
    int count = 0;
    for (int c = 0; c < 4; ++c) {
        if (magnitudes[c] != 0.0) {
            active[count++] = c;
            scale[c] = std::sqrt(dt * magnitudes[c]);
        }
    }
    const std::size_t field_count = 2 * points * count;
    if (width != field_count) return 1;
    for (int chain = 0; chain < chains; ++chain) {
        const double* next_field = fields + std::size_t(chain) * field_count;
        if (!std::all_of(next_field, next_field + field_count,
                         [](double x) { return std::isfinite(x); })) return 2;
        // Column-major, with separate real and imaginary arrays. The innermost
        // loops process independent rows, preserving orbital summation order.
        std::fill(real.begin(), real.end(), 0.0);
        std::fill(imag.begin(), imag.end(), 0.0);
        for (int i = 0; i < dim; ++i) real[std::size_t(i) * dim + i] = 1.0;
        for (std::size_t visit = 0; visit < 2 * points; ++visit) {
            const bool forward = visit < points;
            const std::size_t q = forward ? visit : 2 * points - 1 - visit;
            ValleyMatrix delta{};
            delta[0][0] = delta[1][1] = 1.0;
            for (int j = 0; j < count; ++j) {
                const int c = active[forward ? j : count - 1 - j];
                append_field(delta, c, scale[c] * rho[q] * (*next_field++));
            }
            delta[0][0] -= 1.0;
            delta[1][1] -= 1.0;
            const double* u = u_hat + q * dim;

            std::fill(projected_real.begin(), projected_real.end(), 0.0);
            std::fill(projected_imag.begin(), projected_imag.end(), 0.0);
            for (int a = 0; a < n; ++a) {
                const double ur = u[2 * a], ui = u[2 * a + 1];
                for (int v = 0; v < 2; ++v) {
                    const std::size_t col = std::size_t(2 * a + v) * dim;
                    const std::size_t valley = std::size_t(v) * dim;
                    for (int r = 0; r < dim; ++r) {
                        projected_real[valley + r] += real[col + r] * ur - imag[col + r] * ui;
                        projected_imag[valley + r] += real[col + r] * ui + imag[col + r] * ur;
                    }
                }
            }
            for (int v = 0; v < 2; ++v) {
                const double ar = delta[0][v].real(), ai = delta[0][v].imag();
                const double br = delta[1][v].real(), bi = delta[1][v].imag();
                const std::size_t valley = std::size_t(v) * dim;
                for (int r = 0; r < dim; ++r) {
                    w_real[valley + r] = (projected_real[r] * ar - projected_imag[r] * ai)
                                       + (projected_real[dim + r] * br - projected_imag[dim + r] * bi);
                    w_imag[valley + r] = (projected_real[r] * ai + projected_imag[r] * ar)
                                       + (projected_real[dim + r] * bi + projected_imag[dim + r] * br);
                }
            }
            for (int a = 0; a < n; ++a) {
                const double ur = u[2 * a], ui = u[2 * a + 1];
                for (int v = 0; v < 2; ++v) {
                    const std::size_t col = std::size_t(2 * a + v) * dim;
                    const std::size_t valley = std::size_t(v) * dim;
                    for (int r = 0; r < dim; ++r) {
                        real[col + r] += w_real[valley + r] * ur + w_imag[valley + r] * ui;
                        imag[col + r] += w_imag[valley + r] * ur - w_real[valley + r] * ui;
                    }
                }
            }
        }
        for (int r = 0; r < dim; ++r) {
            for (int c = 0; c < dim; ++c) {
                const std::size_t idx = ((std::size_t(chain) * dim + r) * dim + c) * 2;
                const std::size_t src = std::size_t(c) * dim + r;
                if (!std::isfinite(real[src]) || !std::isfinite(imag[src])) return 3;
                out[idx] = real[src];
                out[idx + 1] = imag[src];
            }
        }
    }
    return 0;
}

}  // namespace

DQCP_EXPORT int dqcp_v2_layer_abi() noexcept { return 1; }

// C-contiguous fields[chains,2*points*active], u_hat[points,n,2], rho[points]
// and out[chains,2*n,2*n,2], where the last dimension holds real/imaginary.
DQCP_EXPORT int dqcp_v2_layer(int n, int chains, const double* fields, std::size_t width, const double* u_hat,
                               const double* rho, double g, double dt, double* out) noexcept {
    if (n < 1 || n > std::numeric_limits<int>::max() / 2 || chains < 0
        || !fields || !u_hat || !rho || !out || !std::isfinite(g)
        || g < 0.0 || g > 4.0 || !std::isfinite(dt) || dt <= 0.0) return 1;
    try {
        switch (n) {
            case 8: return layer_batch<8>(n, chains, fields, width, u_hat, rho, g, dt, out);
            case 12: return layer_batch<12>(n, chains, fields, width, u_hat, rho, g, dt, out);
#ifndef DQCP_DYNAMIC_N16
            case 16: return layer_batch<16>(n, chains, fields, width, u_hat, rho, g, dt, out);
#endif
            default: return layer_batch<0>(n, chains, fields, width, u_hat, rho, g, dt, out);
        }
    } catch (const std::bad_alloc&) {
        return 4;
    } catch (const std::length_error&) {
        return 4;
    }
}
