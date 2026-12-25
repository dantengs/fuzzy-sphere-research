// Real, signed, two-column projector moments in the orbital-ordered x basis.
// The external arrays are row-major. No basis enumeration or spectral data.
#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Real = long double;
using Row = std::array<Real, 2>;
using Ket = std::string;  // one byte per mode, (0,+),(0,-),(1,+),(1,-),...
using State = std::map<Ket, Row>;
struct Pair { int i, j; Real amplitude; };
using Vertex = std::vector<Pair>;

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid projectile or arithmetic");
}

std::vector<Vertex> vertices(int n, Real v0, Real v1) {
    // For a fixed sum, the ordered functions are y_ij and (i-j)y_ij.
    // Rotate up,down to +,- before use. Symmetric pairs reduce to
    // (-) c†_{i+}c†_{j-} (irrelevant common sign). Antisymmetric pairs
    // reduce to c†_{i+}c†_{j+} - c†_{i-}c†_{j-}, summed over i<j only.
    // Both norms still count all ordered pairs.
    std::vector<Real> choose(n, 1);
    for (int i = 1; i < n; ++i) choose[i] = choose[i-1]*(n-i)/i;
    std::vector<Vertex> result;
    for (int s = 0; s <= 2*n-2; ++s) {
        Vertex even, odd;
        Real norm0 = 0, norm1 = 0;
        for (int i = std::max(0, s-n+1); i <= std::min(n-1, s); ++i) {
            const int j = s-i;
            Real y = std::sqrt(choose[i]*choose[j]), z = (i-j)*y;
            norm0 += y*y;
            norm1 += z*z;
            even.push_back({2*i, 2*j+1, y});
            if (i < j) {
                odd.push_back({2*i, 2*j, z});
                odd.push_back({2*i+1, 2*j+1, -z});
            }
        }
        require(std::isfinite(norm0) && std::isfinite(norm1));
        for (auto& p : even) p.amplitude *= std::sqrt(v0/norm0);
        for (auto& p : odd) p.amplitude *= std::sqrt(v1/norm1);
        if (v0 > 0) result.push_back(even);
        if (v1 > 0 && !odd.empty()) result.push_back(odd);
    }
    return result;
}

State trial(int n) {
    State x;
    Ket d(2*n, 0);
    for (int i = 0; i < n; ++i) d[2*i] = 1;
    x[d] = {1, 0};
    const Real p = 1/std::sqrt(Real(n)*(n-1)/2);
    for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
        Ket e = d;
        std::swap(e[2*i], e[2*i+1]);
        std::swap(e[2*j], e[2*j+1]);
        x[e] = {0, p};
    }
    return x;
}

int minus_count(const Ket& ket) {
    int count = 0;
    for (size_t i = 1; i < ket.size(); i += 2) count += ket[i];
    require(count%2 == 0);
    return count;
}

// Occupancies are checked by the caller. Toggle in operator action order.
int toggle(Ket& ket, int i) {
    ket[i] ^= 1;
    return std::count(ket.begin(), ket.begin()+i, char(1))%2 ? -1 : 1;
}

void add(Row& to, const Row& from, Real factor) {
    for (int c = 0; c < 2; ++c) {
        to[c] += factor*from[c];
        require(std::isfinite(to[c]));
    }
}

State apply_h(const State& x, Real h, const std::vector<Vertex>& pairs) {
    State y;
    for (const auto& [ket, row] : x) {
        const int n = int(ket.size())/2;
        add(y[ket], row, -h*(n-2*minus_count(ket)));
        for (const auto& channel : pairs) for (const auto& a : channel) {
            if (!ket[a.i] || !ket[a.j]) continue;
            Ket hole = ket;
            int sign = toggle(hole, a.i);
            sign *= toggle(hole, a.j);
            for (const auto& b : channel) {
                if (hole[b.i] || hole[b.j]) continue;
                Ket out = hole;
                int s = sign*toggle(out, b.j);
                s *= toggle(out, b.i);
                add(y[out], row, s*a.amplitude*b.amplitude);
            }
        }
    }
    return y;
}

struct Snapshot { State x, hx; };

double checked(Real x) {
    const double d = double(x);
    require((x == 0 && d == 0) || std::isnormal(d));
    return d;
}

// B=R^{-1}, with positive diagonal, for T^anchor D=QR. This is fixed by
// the trial and beta, independent of the random orders. No Gram subtraction.
using Upper = std::array<Real, 3>;
Upper preconditioner(const State& x) {
    Real norm0 = 0, ratio = 0;
    for (const auto& entry : x) norm0 += entry.second[0]*entry.second[0];
    require(norm0 > 0 && std::isfinite(norm0));
    for (int pass = 0; pass < 2; ++pass) {
        Real dot = 0;
        for (const auto& [ket, v] : x) dot += v[0]*(v[1]-ratio*v[0]);
        ratio += dot/norm0;
    }
    Real norm1 = 0;
    for (const auto& [ket, v] : x) {
        const Real z = v[1]-ratio*v[0];
        norm1 += z*z;
    }
    require(norm1 > 0 && std::isfinite(norm1));
    return {1/std::sqrt(norm0), -ratio/std::sqrt(norm1), 1/std::sqrt(norm1)};
}

Row balance(const Row& v, const Upper& b) {
    return {v[0]*b[0], v[0]*b[1]+v[1]*b[2]};
}

// After summing out the insertion label, T commutes with H and is symmetric.
// Conditional on total order m any split gives the same moment. Contract the
// original and transformed columns in one walk, before rounding to binary64.
void moments(const Snapshot& l, const Snapshot& r, const Upper& b,
             double* g, double* k, double* gb, double* kb) {
    using Matrices = Real[2][2][2];
    Matrices overlap = {}, energy = {};
    auto contract = [&b](const State& left, const State& right, Matrices& out) {
        for (const auto& [ket, u] : left) {
            const auto it = right.find(ket);
            if (it == right.end()) continue;
            const auto& v = it->second;
            const Row ub = balance(u, b), vb = balance(v, b);
            for (int c = 0; c < 2; ++c)
                for (int d = 0; d < 2; ++d) {
                    out[0][c][d] += u[c]*v[d];
                    out[1][c][d] += ub[c]*vb[d];
                }
        }
    };
    contract(l.x, r.x, overlap);
    contract(l.x, r.hx, energy);
    contract(l.hx, r.x, energy);
    for (int i = 0; i < 2; ++i) {
        double* gs = i ? gb : g;
        double* ks = i ? kb : k;
        for (int c = 0; c < 2; ++c) for (int d = c; d < 2; ++d) {
            gs[2*c+d] = gs[2*d+c] = checked((overlap[i][c][d]+overlap[i][d][c])/2);
            ks[2*c+d] = ks[2*d+c] = checked((energy[i][c][d]+energy[i][d][c])/4);
        }
    }
}
}  // namespace

extern "C" int even_batch(int n, double h, double v0, double v1,
                          double q, double shift, int64_t levels, int64_t count,
                          const int64_t* orders, const int64_t* anchor,
                          double* transforms, double* g, double* k,
                          double* gb, double* kb, double* times) noexcept {
    try {
        using Clock = std::chrono::steady_clock;
        const auto start = Clock::now();
        require(n >= 2 && n <= std::numeric_limits<int>::max()/2);
        require(levels > 0 && count > 0 && levels <= INT64_MAX/4/count);
        require(h >= 0 && v0 >= v1 && v1 >= 0 && q > 0 && std::isfinite(q)
                && std::isfinite(shift) && std::numeric_limits<Real>::digits >= 64);
        std::set<int64_t> requested;
        for (int64_t i = 0; i < levels; ++i) {
            require(anchor[i] >= 0);
            requested.insert(anchor[i]);
        }
        for (int64_t t = 0; t < levels*count; ++t) {
            require(orders[2*t] >= 0 && orders[2*t+1] >= orders[2*t]
                    && orders[2*t+1]-orders[2*t] <= 1);
            requested.insert(orders[2*t]);
            requested.insert(orders[2*t+1]);
        }

        // Reuse deterministic prefixes; never sum the order series.
        const auto pairs = vertices(n, v0, v1);
        State x = trial(n);
        std::map<int64_t, Snapshot> cache;
        for (int64_t order = 0; ; ++order) {
            auto hx = apply_h(x, h, pairs);
            if (requested.count(order)) cache.emplace(order, Snapshot{x, hx});
            if (order == *requested.rbegin()) break;
            for (auto& [ket, row] : x)
                for (Real& z : row) z *= Real(shift)/q;
            for (const auto& [ket, row] : hx) add(x[ket], row, -Real(1)/q);
        }
        const auto cached = Clock::now();
        std::vector<Upper> bases;
        for (int64_t i = 0; i < levels; ++i) {
            const Upper b = preconditioner(cache.at(anchor[i]).x);
            bases.push_back(b);
            transforms[4*i] = checked(b[0]);
            transforms[4*i+1] = checked(b[1]);
            transforms[4*i+2] = 0;
            transforms[4*i+3] = checked(b[2]);
        }
        times[0] = std::chrono::duration<double>(cached-start).count();
        times[1] = std::chrono::duration<double>(Clock::now()-cached).count();
        for (int64_t t = 0; t < levels*count; ++t)
            moments(cache.at(orders[2*t]), cache.at(orders[2*t+1]), bases[t/count],
                    g+4*t, k+4*t, gb+4*t, kb+4*t);
        return 0;
    } catch (...) {
        return 1;
    }
}
