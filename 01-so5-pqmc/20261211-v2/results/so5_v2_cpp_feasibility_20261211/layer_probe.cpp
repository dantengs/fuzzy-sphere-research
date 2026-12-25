// Build on Linux with -std=c++17 -O3 -fPIC -shared -ffp-contract=off.
// Experimental, single-threaded kernel for dqcp_v2.propagator.QuadratureStrang2.
#include <algorithm>
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>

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

template<int N>
int layer_batch(int chains, const double* fields, const double* u_hat, const double* rho,
                double g, double dt, double* out) {
    constexpr int dim = 2 * N;
    constexpr int points = N * (2 * N - 1);
    using Column = std::array<double, dim>;
    using Matrix = std::array<Column, dim>;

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
    const int field_count = 2 * points * count;
    for (int chain = 0; chain < chains; ++chain) {
        const double* next_field = fields + std::size_t(chain) * field_count;
        if (!std::all_of(next_field, next_field + field_count,
                         [](double x) { return std::isfinite(x); })) return 2;
        // Column-major, with separate real and imaginary arrays. The innermost
        // loops process independent rows, preserving orbital summation order.
        Matrix real{}, imag{};
        for (int i = 0; i < dim; ++i) real[i][i] = 1.0;
        for (int visit = 0; visit < 2 * points; ++visit) {
            const bool forward = visit < points;
            const int q = forward ? visit : 2 * points - 1 - visit;
            ValleyMatrix delta{};
            delta[0][0] = delta[1][1] = 1.0;
            for (int j = 0; j < count; ++j) {
                const int c = active[forward ? j : count - 1 - j];
                append_field(delta, c, scale[c] * rho[q] * (*next_field++));
            }
            delta[0][0] -= 1.0;
            delta[1][1] -= 1.0;
            const double* u = u_hat + q * (2 * N);

            std::array<Column, 2> projected_real{}, projected_imag{};
            for (int a = 0; a < N; ++a) {
                const double ur = u[2 * a], ui = u[2 * a + 1];
                for (int v = 0; v < 2; ++v) {
                    const int col = 2 * a + v;
                    for (int r = 0; r < dim; ++r) {
                        projected_real[v][r] += real[col][r] * ur - imag[col][r] * ui;
                        projected_imag[v][r] += real[col][r] * ui + imag[col][r] * ur;
                    }
                }
            }
            std::array<Column, 2> w_real, w_imag;
            for (int v = 0; v < 2; ++v) {
                const double ar = delta[0][v].real(), ai = delta[0][v].imag();
                const double br = delta[1][v].real(), bi = delta[1][v].imag();
                for (int r = 0; r < dim; ++r) {
                    w_real[v][r] = (projected_real[0][r] * ar - projected_imag[0][r] * ai)
                                 + (projected_real[1][r] * br - projected_imag[1][r] * bi);
                    w_imag[v][r] = (projected_real[0][r] * ai + projected_imag[0][r] * ar)
                                 + (projected_real[1][r] * bi + projected_imag[1][r] * br);
                }
            }
            for (int a = 0; a < N; ++a) {
                const double ur = u[2 * a], ui = u[2 * a + 1];
                for (int v = 0; v < 2; ++v) {
                    const int col = 2 * a + v;
                    for (int r = 0; r < dim; ++r) {
                        real[col][r] += w_real[v][r] * ur + w_imag[v][r] * ui;
                        imag[col][r] += w_imag[v][r] * ur - w_real[v][r] * ui;
                    }
                }
            }
        }
        for (int r = 0; r < dim; ++r) {
            for (int c = 0; c < dim; ++c) {
                const std::size_t idx = ((std::size_t(chain) * dim + r) * dim + c) * 2;
                if (!std::isfinite(real[c][r]) || !std::isfinite(imag[c][r])) return 2;
                out[idx] = real[c][r];
                out[idx + 1] = imag[c][r];
            }
        }
    }
    return 0;
}

}  // namespace

// fields[chains,2*points*active], u_hat[points,n,2], rho[points],
// out[chains,2*n,2*n,2]. Matrices are complex128, C-contiguous at the ABI.
// 0: success, 1: invalid inputs, 2: nonfinite field/result, 3: unsupported N.
extern "C" int dqcp_v2_layer(int n, int chains, const double* fields, const double* u_hat,
                             const double* rho, double g, double dt, double* out) {
    if (chains < 1 || !fields || !u_hat || !rho || !out || !std::isfinite(g)
        || g < 0.0 || g > 4.0 || !std::isfinite(dt) || dt <= 0.0) return 1;
    switch (n) {
        case 2: return layer_batch<2>(chains, fields, u_hat, rho, g, dt, out);
        case 3: return layer_batch<3>(chains, fields, u_hat, rho, g, dt, out);
        case 4: return layer_batch<4>(chains, fields, u_hat, rho, g, dt, out);
        case 5: return layer_batch<5>(chains, fields, u_hat, rho, g, dt, out);
        case 7: return layer_batch<7>(chains, fields, u_hat, rho, g, dt, out);
        case 8: return layer_batch<8>(chains, fields, u_hat, rho, g, dt, out);
        case 12: return layer_batch<12>(chains, fields, u_hat, rho, g, dt, out);
        default: return 3;
    }
}
