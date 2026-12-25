// g=1, exact Gaussian average of quadrature_strang2 on fixed-spin Fock kets.
// One body order: all up, then all down, each ordered by 2*orbital + valley.
// The one-slice transfer includes the charge-centering scalar.
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>
#include <cstdint>
#include <cstdio>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
constexpr int max_n = 5;
constexpr int max_phi = 2 * max_n - 1;
using Complex = std::complex<double>;
using Ket = std::vector<Complex>;
using Index = std::uint16_t;  // C(10,5)^2 = 63504
constexpr Index missing = std::numeric_limits<Index>::max();
struct Pair { Index first, second; };
struct State { unsigned mask; Index external; };
using Phase = std::array<Complex, max_phi>;
using Factors = std::array<double, 4>;

void occupations(int d, int count, int start, unsigned mask,
                 std::vector<unsigned>& out) {
    if (!count) {
        out.push_back(mask);
        return;
    }
    for (int i = start; i <= d - count; ++i)
        occupations(d, count - 1, i + 1, mask | (1u << i), out);
}

// Delta = K - I on the four modes of a single coherent orbital.
// For A = (3(n0-2)^2 - nx^2 - ny^2 + nz^2)/4, K = exp(-a A).
// Outside the (one up, one down) block, each Pauli square is scalar.
// Inside it the squares are 2(I+sigma_c tensor sigma_c) and commute.
// Opposite valleys give A = -(I+swap), with eigenvalues -2,0.
// Therefore fusing all four channels here preserves the exact split order.
enum Kind : unsigned char { idle, empty_or_full, odd, opposite };
Factors local_delta(double a) {
    return {0., std::expm1(-3*a), std::expm1(-0.5*a), 0.5*std::expm1(2*a)};
}

struct Latitude {
    std::array<double, max_n-1> c{}, s{};
    Factors half{}, full{};

    Latitude(int n, double z, double weight, double dt) {
        // Ascending z, Legendre weight integrates dz. rho^2 = weight/2.
        half = local_delta(dt * weight / 4);
        full = local_delta(dt * weight / 2);
        // The real coherent orbital at phi=0. A descending sequence of
        // adjacent Givens rotations maps it to orbital 0.
        std::array<double, max_n> u{};
        int choose = 1;
        for (int j = 0; j < n; ++j) {
            u[j] = std::sqrt(choose * std::pow((1+z)/2, n-1-j)
                                   * std::pow((1-z)/2, j));
            choose = choose * (n-1-j) / (j+1);
        }
        double tail = u[n-1];
        for (int j = n-2; j >= 0; --j) {
            const double r = std::hypot(u[j], tail);
            c[j] = u[j] / r;
            s[j] = tail / r;
            tail = r;
        }
        if (std::abs(tail - 1) > 1.e-13)
            throw std::runtime_error("invalid coherent orbital norm");
    }
};

// Total valley-0 occupation is preserved by each fused K. This is a
// partition of the full basis. No amplitudes within a block are discarded.
struct Block {
    std::vector<Index> external;
    std::vector<unsigned char> azimuth;
    std::vector<Kind> kind;
    std::vector<Pair> exchanges;
    // [lower orbital][spin and valley][parity of the spectator in between]
    std::array<std::array<std::array<std::vector<Pair>, 2>, 4>, max_n-1> pairs;

    Block(int n, const std::vector<State>& states, const std::vector<Index>& index) {
        const int d = 2*n;
        auto find = [&](unsigned mask) {
            const Index k = index[mask];
            if (k >= states.size() || states[k].mask != mask)
                throw std::logic_error("transition left its spin/valley sector");
            return k;
        };
        for (std::size_t i = 0; i < states.size(); ++i) {
            const auto [mask, out] = states[i];
            const auto src = static_cast<Index>(i);
            external.push_back(out);
            int m = 0;
            for (int k = 0; k < 2*d; ++k)
                if (mask & (1u << k)) m += (k % d) / 2;
            azimuth.push_back(m % (2*n-1));
            // The two valley modes of a spin at j=0 are adjacent, so
            // exchanging opposite valleys in this ordering has sign +1.
            const unsigned local = (mask & 3u) | (((mask >> d) & 3u) << 2);
            const int count = __builtin_popcount(local);
            if (count == 0 || count == 4) kind.push_back(empty_or_full);
            else if (count % 2) kind.push_back(odd);
            else if (local == 9 || local == 6) {
                kind.push_back(opposite);
                if (local == 9)
                    exchanges.push_back({src, find(mask ^ (3u | (3u << d)))});
            } else kind.push_back(idle);
            for (int j = 0; j < n-1; ++j) {
                for (int f = 0; f < 4; ++f) {
                    const int bit = (f/2)*d + 2*j + f%2;
                    const unsigned bits = mask >> bit;
                    // Exterior lift: 00 and 11 are invariant, 10 and 01
                    // rotate with a sign from the one intervening mode.
                    if ((bits & 5u) == 1u)
                        pairs[j][f][(bits >> 1) & 1u].push_back(
                            {src, find(mask ^ (5u << bit))});
                }
            }
        }
    }

    static void rotate(Ket& x, const std::vector<Pair>& list, double c, double s) {
        for (const auto& [i, j] : list) {
            const Complex a = x[i], b = x[j];
            x[i] = c*a + s*b;
            x[j] = c*b - s*a;
        }
    }

    void apply_point(int n, Ket& x, Ket& work, const Phase& phase,
                     const Latitude& lat, const Factors& delta) const {
        // U = R D^dagger sends u_q to e_0 up to an irrelevant common phase.
        // Add U^dagger (K-I) U x to x. Applying the large rotations to
        // the identity part would accumulate roundoff even as dt -> 0.
        const auto size = x.size();
        for (std::size_t i = 0; i < size; ++i)
            work[i] = std::conj(phase[azimuth[i]]) * x[i];
        for (int j = n-2; j >= 0; --j)
            for (int f = 0; f < 4; ++f) {
                rotate(work, pairs[j][f][0], lat.c[j],  lat.s[j]);
                rotate(work, pairs[j][f][1], lat.c[j], -lat.s[j]);
            }
        for (const auto& [i, j] : exchanges) {
            const Complex both = work[i] + work[j];
            work[i] = both;
            work[j] = both;
        }
        for (std::size_t i = 0; i < size; ++i) work[i] *= delta[kind[i]];
        for (int j = 0; j < n-1; ++j)
            for (int f = 3; f >= 0; --f) {
                rotate(work, pairs[j][f][1], lat.c[j],  lat.s[j]);
                rotate(work, pairs[j][f][0], lat.c[j], -lat.s[j]);
            }
        for (std::size_t i = 0; i < size; ++i)
            x[i] += phase[azimuth[i]] * work[i];
    }
};

struct Kernel {
    int n, dim;
    std::vector<Block> blocks;
    std::vector<Latitude> latitudes;
    std::array<Phase, max_phi> phases{};

    Kernel(int n_, int nu, int nd, double dt, const double* z, const double* w)
        : n(n_), dim(0) {
        if (n < 2 || n > max_n ||
            !((nu == n && nd == n) || (nu == n+1 && nd == n-1)) ||
            !std::isfinite(dt) || dt <= 0)
            throw std::invalid_argument("unsupported N, spin counts or dt");
        const int d = 2*n, np = 2*n-1;
        std::vector<unsigned> up, down;
        occupations(d, nu, 0, 0, up);
        occupations(d, nd, 0, 0, down);
        if (up.size() * down.size() >= missing)
            throw std::logic_error("index overflow");
        std::vector<std::vector<State>> groups(d+1);
        std::vector<Index> index(1u << (2*d), missing);
        for (unsigned a : up)
            for (unsigned b : down) {
                const unsigned mask = a | (b << d);
                auto& group = groups[__builtin_popcount(mask & 0x55555555u)];
                index[mask] = static_cast<Index>(group.size());
                group.push_back({mask, static_cast<Index>(dim++)});
            }
        for (const auto& group : groups)
            if (!group.empty()) blocks.emplace_back(n, group, index);
        for (int k = 0; k < n; ++k)
            latitudes.emplace_back(n, z[k], w[k], dt);
        const double period = 2*std::acos(-1.) / np;
        for (int p = 0; p < np; ++p)
            for (int m = 0; m < np; ++m)
                phases[p][m] = std::polar(1., period * ((p*m) % np));
    }

    void step(const double* src, double* dst) const {
        const int np = 2*n-1, last = n*np-1;
        Ket x, work;
        for (const auto& block : blocks) {
            x.resize(block.external.size());
            bool active = false;
            for (std::size_t i = 0; i < x.size(); ++i) {
                const int r = 2*block.external[i];
                x[i] = {src[r], src[r+1]};
                active |= (src[r] != 0. || src[r+1] != 0.);
            }
            if (active) {
                work.resize(x.size());
                for (int q = 0; q <= last; ++q) {
                    const auto& lat = latitudes[q / np];
                    block.apply_point(n, x, work, phases[q % np], lat,
                                      q == last ? lat.full : lat.half);
                }
                for (int q = last-1; q >= 0; --q) {
                    const auto& lat = latitudes[q / np];
                    block.apply_point(n, x, work, phases[q % np], lat, lat.half);
                }
            }
            for (std::size_t i = 0; i < x.size(); ++i) {
                const int r = 2*block.external[i];
                dst[r] = x[i].real();
                dst[r+1] = x[i].imag();
            }
        }
    }
};
}  // namespace

// Python owns the input/output buffers and supplies a 256-byte error buffer.
extern "C" void* discrete_create(int n, int nu, int nd, double dt,
                                 const double* z, const double* w, int* dim,
                                 char* error) noexcept {
    try {
        auto* kernel = new Kernel(n, nu, nd, dt, z, w);
        *dim = kernel->dim;
        return kernel;
    } catch (const std::exception& e) {
        std::snprintf(error, 256, "%s", e.what());
        return nullptr;
    }
}

extern "C" void discrete_destroy(void* obj) noexcept {
    delete static_cast<Kernel*>(obj);
}

extern "C" int discrete_apply(const void* obj, std::size_t count,
                              const double* src, double* dst, char* error) noexcept {
    try {
        const auto& kernel = *static_cast<const Kernel*>(obj);
        for (std::size_t i = 0; i < count; ++i) {
            const auto offset = 2 * i * kernel.dim;
            kernel.step(src + offset, dst + offset);
        }
        return 0;
    } catch (const std::exception& e) {
        std::snprintf(error, 256, "%s", e.what());
        return 1;
    }
}
