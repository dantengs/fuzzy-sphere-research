// Real, signed, two-column projector moments in the orbital-ordered x basis.
// The external arrays are row-major. No basis enumeration or spectral data.
#include <algorithm>
#include <array>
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

void moments(const Snapshot& l, const Snapshot& r, int j, double* g, double* k) {
    // Hx may have support outside x. Walk over the union by looking
    // separately at x_L and Hx_L and matching right states by ket.
    Real a[2][2] = {}, b[2][2] = {};
    auto contract = [j](const State& left, const State& right, Real (&out)[2][2]) {
        for (const auto& [ket, u] : left) {
            if ((minus_count(ket)/2)%2 != j) continue;
            const auto it = right.find(ket);
            if (it == right.end()) continue;
            const auto& v = it->second;
            for (int c = 0; c < 2; ++c)
                for (int d = 0; d < 2; ++d) out[c][d] += u[c]*v[d];
        }
    };
    contract(l.x, r.x, a);
    contract(l.x, r.hx, b);
    contract(l.hx, r.x, b);
    for (int c = 0; c < 2; ++c) for (int d = c; d < 2; ++d) {
        g[2*c+d] = g[2*d+c] = checked(a[c][d]+a[d][c]);
        k[2*c+d] = k[2*d+c] = checked((b[c][d]+b[d][c])/2);
    }
}
}  // namespace

extern "C" int even_batch(int n, double h, double v0, double v1,
                          double q, double shift, int64_t size,
                          const int64_t* orders, const int64_t* labels,
                          double* g, double* k) noexcept {
    try {
        require(n >= 2 && n <= std::numeric_limits<int>::max()/2 && size > 0);
        require(h >= 0 && v0 >= v1 && v1 >= 0 && q > 0 && std::isfinite(q)
                && std::isfinite(shift) && std::numeric_limits<Real>::digits >= 64);
        std::set<int64_t> requested;
        for (int64_t t = 0; t < size; ++t) {
            require(labels[t] == 0 || labels[t] == 1);
            require(orders[2*t] >= 0 && orders[2*t+1] >= 0);
            requested.insert(orders[2*t]);
            requested.insert(orders[2*t+1]);
        }

        // Conditional on the orders and labels the two vectors are
        // deterministic. Reuse common prefixes; never sum the order series.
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
        for (int64_t t = 0; t < size; ++t)
            moments(cache.at(orders[2*t]), cache.at(orders[2*t+1]), int(labels[t]),
                    g+4*t, k+4*t);
        return 0;
    } catch (...) {
        return 1;
    }
}
