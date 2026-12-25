// Real, signed, two-column projector moments in the orbital-ordered x basis.
// Row-major arrays. Only determinants reached from the trial are indexed.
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
#include <unordered_map>
#include <unordered_set>
#include <vector>

namespace {
using Real = long double;
using Row = std::array<Real, 2>;
using Ket = std::string;  // one byte per mode, (0,+),(0,-),(1,+),(1,-),...
using State = std::vector<Row>;
using Index = uint32_t;
struct Pair { int i, j; Real amplitude; Index slot = 0; };
using Vertex = std::vector<Pair>;
using Clock = std::chrono::steady_clock;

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

// H = diag(field) + A^T A. An A row removes a pair, leaving a spectator
// determinant. Its missing orbital sum and minus parity uniquely fix the
// channel, so the spectator alone is a complete key. Never store A^T A.
struct Link { Index ket, slot; };
struct Action {
    std::vector<Real> field, coefficient;
    std::vector<Index> offset{0};
    std::vector<Link> links;
    int64_t legacy_cache_bytes = 0, legacy_terms = 0;

    Action(int n, Real h, Real v0, Real v1, const std::vector<int64_t>& requested) {
        auto channels = vertices(n, v0, v1);
        for (auto& channel : channels) for (auto& p : channel) {
            require(coefficient.size() < UINT32_MAX);
            p.slot = Index(coefficient.size());
            coefficient.push_back(p.amplitude);
            coefficient.push_back(-p.amplitude);
        }
        // Breadth first discovery. Keys are stable across hash table rehashes.
        // The transient index, spectators and distances die before propagation.
        std::unordered_map<Ket, Index> index;
        std::unordered_set<Ket> seen;
        std::vector<const Ket*> queue;
        std::vector<int64_t> depth;
        auto visit = [&](const Ket& k, int64_t d) {
            require(queue.size() < UINT32_MAX);
            auto [pos, fresh] = index.emplace(k, Index(queue.size()));
            if (fresh) {
                queue.push_back(&pos->first);
                depth.push_back(d);
                field.push_back(-h*(n-2*minus_count(k)));
            }
            return pos->second;
        };
        Ket plus(2*n, 0);
        for (int i = 0; i < n; ++i) plus[2*i] = 1;
        visit(plus, 0);
        for (int i = 0; i < n; ++i) for (int j = i+1; j < n; ++j) {
            Ket k = plus;
            std::swap(k[2*i], k[2*i+1]);
            std::swap(k[2*j], k[2*j+1]);
            visit(k, 0);
        }
        for (size_t i = 0; i < queue.size(); ++i) {
            const auto& k = *queue[i];
            // v3 retained X_j and HX_j at every requested half order.
            // Their exact structural supports are depth <= j and <= j+1.
            for (int64_t d : {depth[i], depth[i]-1})
                legacy_cache_bytes += sizeof(Row)*(requested.end() -
                    std::lower_bound(requested.begin(), requested.end(), d));
            for (const auto& channel : channels) for (const auto& a : channel) {
                if (!k[a.i] || !k[a.j]) continue;
                Ket hole = k;
                hole[a.i] = hole[a.j] = 0;
                if (!seen.insert(hole).second) continue;
                int64_t uses = 0;
                for (const auto& b : channel) {
                    if (hole[b.i] || hole[b.j]) continue;
                    Ket out = hole;
                    int sign = toggle(out, b.j);
                    sign *= toggle(out, b.i);
                    Index id = visit(out, depth[i]+1);
                    require(links.size() < UINT32_MAX);
                    links.push_back({id, b.slot+Index(sign < 0)});
                    uses += std::max<int64_t>(0, requested.back()+1-depth[id]);
                }
                // Each v3 source incidence scattered to every legal creation.
                legacy_terms += uses*int64_t(links.size()-offset.back());
                offset.push_back(Index(links.size()));
            }
        }
    }

    void apply(const State& x, State& hx) const {
        for (size_t i = 0; i < x.size(); ++i)
            hx[i] = {field[i]*x[i][0], field[i]*x[i][1]};
        for (size_t r = 1; r < offset.size(); ++r) {
            Row v{};
            for (Index i = offset[r-1]; i < offset[r]; ++i) {
                const auto [id, slot] = links[i];
                for (int c = 0; c < 2; ++c) v[c] += coefficient[slot]*x[id][c];
            }
            for (Index i = offset[r-1]; i < offset[r]; ++i) {
                const auto [id, slot] = links[i];
                for (int c = 0; c < 2; ++c) hx[id][c] += coefficient[slot]*v[c];
            }
        }
        for (const auto& v : hx) require(std::isfinite(v[0]) && std::isfinite(v[1]));
    }
};

double checked(Real x) {
    const double d = double(x);
    require((x == 0 && d == 0) || std::isnormal(d));
    return d;
}

// For Y_j = X_j [[1,-rho_j],[0,1]], rho_j orthogonalizes the columns.
// Only at predetermined anchors do we need their reciprocal norms a,d.
// There B_j = [[a,-rho_j*d],[0,d]] is the original positive-QR inverse.
struct Basis { Real a, rho, d; };
Basis center(const State& x, bool anchor) {
    Real norm0 = 0, rho = 0;
    for (const auto& v : x) norm0 += v[0]*v[0];
    require(std::isfinite(norm0));
    if (!anchor && norm0 == 0) return {1, 0, 1};
    require(norm0 > 0);
    for (int pass = 0; pass < 2; ++pass) {
        Real dot = 0;
        for (const auto& v : x) dot += v[0]*(v[1]-rho*v[0]);
        rho += dot/norm0;
    }
    require(std::isfinite(rho));
    if (!anchor) return {1, rho, 1};
    Real norm1 = 0;
    for (const auto& v : x) {
        const Real z = v[1]-rho*v[0];
        norm1 += z*z;
    }
    require(norm1 > 0 && std::isfinite(norm1));
    return {1/std::sqrt(norm0), rho, 1/std::sqrt(norm1)};
}

struct Symmetric {
    Real a = 0, b = 0, d = 0;
    void add(const Row& u, const Row& v) {
        a += u[0]*v[0];
        b += (u[0]*v[1]+u[1]*v[0])/2;
        d += u[1]*v[1];
    }
    // Right factor from local Y_j to X_j B_anchor is
    // [[a_anchor,(rho_j-rho_anchor)*d_anchor],[0,d_anchor]].
    // Use the difference directly, avoiding cancellation in a raw Gram.
    void write(Real rho, const Basis& base, double* out) const {
        const Real t = (rho-base.rho)*base.d;
        out[0] = checked(a*base.a*base.a);
        out[1] = out[2] = checked(base.a*(a*t+b*base.d));
        out[3] = checked(a*t*t+2*b*t*base.d+d*base.d*base.d);
    }
};

struct Moments {
    Real rho;
    Symmetric g, k;
};

// T = (shift-H)/q commutes with H. For m=2j or 2j+1 contract X_j and
// HX_j on the left with X_j or T X_j on the right. Both columns use the
// same centering at j, including the right column of an odd moment.
void collect(const State& x, const State& hx, Real s, Real t, Real rho,
             Moments* even, Moments* odd) {
    if (even) even->rho = rho;
    if (odd) odd->rho = rho;
    for (size_t i = 0; i < x.size(); ++i) {
        Row u{x[i][0], x[i][1]-rho*x[i][0]};
        Row v{hx[i][0], hx[i][1]-rho*hx[i][0]};
        if (even) {
            even->g.add(u, u);
            even->k.add(v, u);
        }
        if (odd) {
            Row next{s*u[0]-t*v[0], s*u[1]-t*v[1]};
            odd->g.add(u, next);
            odd->k.add(v, next);
        }
    }
}
}  // namespace

extern "C" int even_stream(int n, double h, double v0, double v1,
                           double q, double shift, int64_t levels, int64_t count,
                           const int64_t* orders, const int64_t* anchor,
                           double* transforms, double* g, double* k,
                           double* gb, double* kb, double* times, int64_t* stats) noexcept {
    try {
        const auto start = Clock::now();
        require(n >= 2 && n <= std::numeric_limits<int>::max()/2);
        require(levels > 0 && count > 0 && levels <= INT64_MAX/4/count);
        require(h >= 0 && v0 >= v1 && v1 >= 0 && q > 0 && std::isfinite(q)
                && std::isfinite(h) && std::isfinite(v0) && std::isfinite(shift)
                && std::numeric_limits<Real>::digits >= 64);
        std::set<int64_t> requested, anchors;
        std::map<int64_t, Moments> table;
        for (int64_t i = 0; i < levels; ++i) {
            require(anchor[i] >= 0 && anchor[i] <= INT32_MAX);
            requested.insert(anchor[i]);
            anchors.insert(anchor[i]);
        }
        for (int64_t i = 0; i < levels*count; ++i) {
            const auto l = orders[2*i], r = orders[2*i+1];
            require(l >= 0 && r >= l && r <= INT32_MAX && r-l <= 1);
            requested.insert(l);
            requested.insert(r);
            table.try_emplace(l+r);
        }
        const Action action(n, h, v0, v1, {requested.begin(), requested.end()});
        const int64_t size = action.field.size();
        State x(size), hx(size);
        x[0] = {1, 0};
        const auto flips = int64_t(n)*(n-1)/2;
        const Real p = 1/std::sqrt(Real(flips));
        for (int64_t i = 1; i <= flips; ++i) x[i] = {0, p};

        const Real s = Real(shift)/q, t = Real(1)/q;
        std::vector<Basis> bases(levels);
        const auto last = std::max(*anchors.rbegin(), table.rbegin()->first/2);
        Clock::duration propagation{}, orthogonalization{}, contraction{};
        const auto setup = Clock::now();
        int64_t calls = 0;
        for (int64_t j = 0; j <= last; ++j) {
            auto entry = [&](int64_t m) -> Moments* {
                auto it = table.find(m);
                return it == table.end() ? nullptr : &it->second;
            };
            auto even = entry(2*j), odd = entry(2*j+1);
            const bool anchored = anchors.count(j);
            if (even || odd || j < last) {
                const auto begin = Clock::now();
                action.apply(x, hx);
                ++calls;
                propagation += Clock::now()-begin;
            }
            if (even || odd || anchored) {
                const auto begin = Clock::now();
                const Basis base = center(x, anchored);
                if (anchored) for (int64_t i = 0; i < levels; ++i) {
                    if (anchor[i] != j) continue;
                    bases[i] = base;
                    transforms[4*i] = checked(base.a);
                    transforms[4*i+1] = checked(-base.rho*base.d);
                    transforms[4*i+2] = 0;
                    transforms[4*i+3] = checked(base.d);
                }
                const auto centered = Clock::now();
                orthogonalization += centered-begin;
                if (even || odd) collect(x, hx, s, t, base.rho, even, odd);
                contraction += Clock::now()-centered;
            }
            if (j < last) {
                const auto begin = Clock::now();
                for (size_t i = 0; i < x.size(); ++i) for (int c = 0; c < 2; ++c) {
                    x[i][c] = s*x[i][c]-t*hx[i][c];
                    require(std::isfinite(x[i][c]));
                }
                propagation += Clock::now()-begin;
            }
        }
        const auto begin = Clock::now();
        for (int64_t i = 0; i < levels*count; ++i) {
            const auto& m = table.at(orders[2*i]+orders[2*i+1]);
            m.g.write(m.rho, {1,0,1}, g+4*i);
            m.k.write(m.rho, {1,0,1}, k+4*i);
            m.g.write(m.rho, bases[i/count], gb+4*i);
            m.k.write(m.rho, bases[i/count], kb+4*i);
        }
        contraction += Clock::now()-begin;
        times[0] = std::chrono::duration<double>(setup-start).count();
        times[1] = std::chrono::duration<double>(propagation).count();
        times[2] = std::chrono::duration<double>(orthogonalization).count();
        times[3] = std::chrono::duration<double>(contraction).count();
        // Logical array payloads, not allocator capacity or process RSS.
        stats[0] = size;
        stats[1] = action.offset.size()-1;
        stats[2] = action.links.size();
        stats[3] = calls;
        stats[4] = table.size();
        stats[5] = 2*size*sizeof(Row);
        stats[6] = (size+action.coefficient.size())*sizeof(Real)
                 + action.offset.size()*sizeof(Index) + action.links.size()*sizeof(Link);
        stats[7] = table.size()*sizeof(Moments);
        stats[8] = 2*stats[2]*calls;
        stats[9] = action.legacy_cache_bytes;
        stats[10] = action.legacy_terms;
        return 0;
    } catch (...) {
        return 1;
    }
}
