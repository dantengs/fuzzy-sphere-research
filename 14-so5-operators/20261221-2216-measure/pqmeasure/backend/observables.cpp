#include "observables.hpp"
#include "blas_lapack.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <limits>
#include <numeric>
#include <set>
#include <stdexcept>

namespace dqcp {

extern "C" int dqcp_v2_spin(int, std::size_t, const Z*, const int*, const double*, Z*,
                            int, std::size_t*) noexcept;

namespace {
using Vec = std::vector<Z>;
using std::size_t;

void require_measurement(bool ok, const char* reason) {
    if (!ok) throw std::runtime_error(reason);
}

void finite(const Vec& a) {
    for (Z z : a)
        require_measurement(std::isfinite(z.real()) && std::isfinite(z.imag()), "nonfinite measurement");
}

// Matrices are C-contiguous, so column-major GEMM computes (AB)^T = B^T A^T.
void product(int d, const Z* a, const Z* b, Z* out) {
    transport::blas.dispatch([&](auto tag) {
        decltype(tag) n = d;
        char op = 'N';
        Z one = 1., zero = 0.;
        transport::blas.call<0>(&op,&op,&n,&n,&n,&one,b,&n,a,&n,&zero,out,&n,
                                size_t(1),size_t(1));
    });
}

Z trace_product(int d, const Z* a, const Z* b) {
    Z t{};
    for (int i=0; i<d; ++i)
        for (int j=0; j<d; ++j) t += a[i*d+j]*b[j*d+i];
    return t;
}

// J = diag(1,-1,...). D_down = I - J D_up^dagger J.
// G_down = J H_up^dagger J, H_down = J G_up^dagger J.
void dual(int d, const Z* in, Z* out, bool density=false) {
    for (int i=0; i<d; ++i) {
        for (int j=0; j<d; ++j) {
            Z z = std::conj(in[j*d+i]);
            if ((i^j)&1) z = -z;
            out[i*d+j] = density ? double(i==j)-z : z;
        }
    }
}

// Antidiagonal Hahn basis w[i,s,a] has support a+b=s. Scratch storage is
// reused for all endpoint pairs. At fixed basis size the exchange costs
// O(N^4) operations and only O(N^2) auxiliary storage.
class Wick {
    const int n, d, size, groups;
    const double* w;
    std::vector<int> lo, end;
    Vec down, factors, products, xg, xh, exchange;

    const double* mode(int i, int s) const {
        return w+(size_t(i)*(2*n-1)+s)*n;
    }

    // L_up = sum_s A_s* D_down^T A_s^T and L_down interchanges spins.
    // The pair matrix A flips valley indices on both sides.
    void vertex(int i, const Z* density, Z* out) const {
        for (int a=0; a<n; ++a) for (int c=0; c<n; ++c) {
            Z v00{}, v01{}, v10{}, v11{};
            for (int s=std::max(std::max(a,c),lo[i]); s<std::min(std::min(a,c)+n,end[i]); ++s) {
                auto v = mode(i,s);
                double k = v[a]*v[c];
                if (k==0.) continue;
                const Z* m = density+2*(s-c)*d+2*(s-a);
                v00 += k*m[d+1]; v01 += k*m[1];
                v10 += k*m[d];   v11 += k*m[0];
            }
            Z* dest = out+2*a*d+2*c;
            dest[0]=v00; dest[1]=v01;
            dest[d]=v10; dest[d+1]=v11;
        }
    }

    // Contract the late pair at total orbital s. For the hole line the
    // transposes are ordinary transposes, without complex conjugation.
    template<bool transpose>
    void partial(int s, const Z* up, const Z* dn, Vec& out) const {
        std::fill(out.begin(),out.end(),Z{});
        const int p = transpose ? 1 : d;
        const int q = transpose ? d : 1;
        const int lo = std::max(0,s-n+1), hi = std::min(n-1,s);
        for (int c=0; c<n; ++c) for (int e=0; e<n; ++e) {
            for (int a=lo; a<=hi; ++a) {
                const Z* u = up+2*(a*p+e*q);
                const Z* v = dn+2*((s-a)*p+c*q);
                Z term = u[q]*v[p] + u[p+q]*v[0] + u[0]*v[p+q] + u[p]*v[q];
                for (int i=0; i<groups; ++i) {
                    const double k = mode(i,s)[a];
                    if (k!=0.) out[(size_t(i)*n+c)*n+e] += k*term;
                }
            }
        }
    }

public:
    Wick(int orbitals, int count, const double* weights)
        : n(orbitals), d(2*n), size(d*d), groups(count), w(weights),
          lo(groups,2*n-1), end(groups,0), down(4u*size), factors(4u*size),
          products(4u*size_t(groups)*size), xg(size_t(groups)*n*n), xh(xg.size()),
          exchange(size_t(groups)*groups) {
        // For relative k, total L=n-1-k and M=s-(n-1), hence k<=s<2*n-1-k.
        // Infer support from exact zeros so arbitrary basis order is preserved.
        for (int i=0;i<groups;++i) for (int s=0;s<2*n-1;++s)
            for (int a=0;a<n;++a) if (mode(i,s)[a]!=0.) {
                lo[i]=std::min(lo[i],s); end[i]=s+1;
                break;
            }
    }

    void pair(const Z* row, Z* early, Z* late, Z* two) {
        const Z* u2 = row;
        const Z* u1 = row+size;
        const Z* gu = row+2*size;
        const Z* hu = row+3*size;
        Z *d2 = down.data(), *d1 = d2+size, *gd = d1+size, *hd = gd+size;
        dual(d,u2,d2,true); dual(d,u1,d1,true);
        dual(d,hu,gd); dual(d,gu,hd);
        const Z* density[] = {d2,u2,d1,u1};
        const Z* line[] = {gu,gd,hu,hd};
        auto mat = [&](int i, int k) { return products.data()+(4u*size_t(i)+k)*size; };
        for (int i=0; i<groups; ++i) {
            for (int k=0; k<4; ++k) {
                Z* v = factors.data()+k*size;
                vertex(i,density[k],v);
                product(d,v,line[k],mat(i,k));
            }
            late[i] = trace_product(d,factors.data(),u2);
            early[i] = trace_product(d,factors.data()+2*size,u1);
        }

        // Remaining exchange term is sum_{s,t} X_G(i,j,s,t) X_H(i,j,s,t).
        std::fill(exchange.begin(),exchange.end(),Z{});
        for (int s=0; s<2*n-1; ++s) {
            partial<false>(s,gu,gd,xg);
            partial<true>(s,hu,hd,xh);
            for (int i=0; i<groups; ++i) if (s>=lo[i] && s<end[i])
            for (int j=0; j<groups; ++j) {
                for (int t=lo[j]; t<end[j]; ++t) {
                    Z g{}, h{};
                    auto v = mode(j,t);
                    for (int c=std::max(0,t-n+1); c<=std::min(n-1,t); ++c) {
                        size_t idx = (size_t(i)*n+c)*n+(t-c);
                        g += v[c]*xg[idx];
                        h += v[c]*xh[idx];
                    }
                    exchange[i*groups+j] += g*h;
                }
            }
        }
        for (int i=0; i<groups; ++i) for (int j=0; j<groups; ++j) {
            Z u = trace_product(d,mat(i,0),mat(j,2));
            Z v = trace_product(d,mat(i,1),mat(j,3));
            two[i*groups+j] = late[i]*early[j]+u+v+exchange[i*groups+j];
        }
    }
};

// Flavors (up,0), (up,1), (down,0), (down,1). The two same-spin terms
// carry the fermionic exchange sign. Cross-spin one-body lines vanish.
Z energy(int n, double g, const double* w0, const Z* up, const Z* dn) {
    const int d = 2*n;
    Z total{};
    for (int s=0; s<2*n-1; ++s) {
        const int lo = std::max(0,s-n+1), hi = std::min(s,n-1);
        Z c01{},c23{},c02{},c03{},c12{},c13{},x03{},x12{};
        for (int a=lo; a<=hi; ++a) for (int c=lo; c<=hi; ++c) {
            double z = w0[s*n+a]*w0[s*n+c];
            int i = 2*(c*d+a), j = 2*((s-c)*d+s-a);
            c01 += z*(up[i]*up[j+d+1]-up[i+d]*up[j+1]);
            c23 += z*(dn[i]*dn[j+d+1]-dn[i+d]*dn[j+1]);
            c02 += z*(up[i]*dn[j]);
            c03 += z*(up[i]*dn[j+d+1]);
            c12 += z*(up[i+d+1]*dn[j]);
            c13 += z*(up[i+d+1]*dn[j+d+1]);
            x03 += z*(up[i+d]*dn[j+1]);
            x12 += z*(up[i+1]*dn[j+d]);
        }
        total += 2.*(c01+c02+c03+c12+c13+c23) - g*(c03+x03+x12+c12);
    }
    return total;
}

Z trace(int d, const Vec& a) {
    // Pairwise reduction of the complex diagonal, four complex lanes at a time.
    std::array<Z,4> lane{};
    int i=0;
    for (; i+3<d; i+=4)
        for (int j=0; j<4; ++j) lane[j] += a[(i+j)*(d+1)];
    Z result = (lane[0]+lane[1]) + (lane[2]+lane[3]);
    for (; i<d; ++i) result += a[i*(d+1)];
    return result;
}

Vec structure(int n, const int* row, const double* value, const Z* up, const Z* dn) {
    const int d = 2*n, size = d*d;
    Vec a(size), ad(size), b(size), c(size), h(size);
    Vec out(std::min(n,3));
    auto one = [&](const Vec& op, const Z* rho) {
        product(d,op.data(),rho,b.data());
        return trace(d,b);
    };
    auto connected = [&](const Z* rho) {
        for (int i=0; i<size; ++i) h[i] = double(i/d==i%d)-rho[i];
        product(d,ad.data(),h.data(),b.data());
        product(d,b.data(),a.data(),c.data());
        product(d,c.data(),rho,b.data());
        return trace(d,b);
    };
    // The first 1+3+5 sparse operators are C=JA with A=Y_lm (x) sigma_z.
    for (int ell=0; ell<std::min(n,3); ++ell) {
        Z total{};
        for (int m=-ell; m<=ell; ++m, row+=d, value+=d) {
            std::fill(a.begin(),a.end(),Z{});
            std::fill(ad.begin(),ad.end(),Z{});
            for (int j=0; j<d; ++j) {
                int i = row[j];
                a[i*d+j] = ad[j*d+i] = (i%2 ? -1. : 1.)*value[j];
            }
            const Z u = one(a,up)-one(a,dn), v = one(ad,up)-one(ad,dn);
            total += v*u + connected(up) + connected(dn);
        }
        out[ell] = total / double((2*ell+1)*n*n);
    }
    return out;
}

// Only one value per time is allowed even when many pairs share a cut.
void endpoint(Z& dest, Z v, bool seen) {
    require_measurement(std::isfinite(v.real()) && std::isfinite(v.imag()), "nonfinite one-point value");
    if (seen)
        require_measurement(std::abs(dest-v)<=1e-10*std::max(1.,std::abs(v)),
              "one-point differs between anchors");
    dest = v;
}

void validate_modes(const double* v, int n, int k) {
    for (int s=0; s<2*n-1; ++s) {
        bool active = s>=k && s<2*n-1-k;
        double norm = 0;
        for (int a=0; a<n; ++a) {
            double x = v[s*n+a];
            if (!active || s-a<0 || s-a>=n)
                require_measurement(x==0., "unexpected Hahn support");
            norm += x*x;
        }
        require_measurement(std::abs(norm-double(active))<=1e-12,"invalid Hahn normalization");
    }
}

} // namespace

Observables::Observables(const Config& cfg, const Inputs& in)
    : n_(cfg.n), coupling_(cfg.g), relatives_(cfg.relatives),
      widths_(n_==2 ? std::vector<int>{1,3,3,1,1,3} : std::vector<int>{1,3,5,3,5,1,1,3}) {
    require_measurement(n_>=2 && n_<=std::numeric_limits<int>::max()/16/n_ &&
          0.<=coupling_ && coupling_<=4., "invalid measurement dimension or coupling");
    const size_t n = n_, d = 2*n, count = n==2 ? 11 : 21;
    w_ = in.get<double>("w_anti",{relatives_.size(),2*n-1,n});
    w0_ = in.get<double>("w0",{2*n-1,n});
    op_row_ = in.get<int32_t>("op_row",{count,d});
    op_value_ = in.get<double>("op_value",{count,d});
    for (size_t i=0; i<op_row_.size(); ++i) {
        int r = op_row_[i];
        double v = op_value_[i];
        require_measurement(r>=0 && size_t(r)<d && std::isfinite(v) && (v==0. || r%2==int(i%2)),
              "invalid sparse spin coefficient");
    }
    validate_modes(w0_.data(),n_,0);
    std::set<int> modes;
    for (size_t j=0; j<relatives_.size(); ++j) {
        int k = relatives_[j];
        require_measurement(k>=0 && k<n_ && k%2==0 && modes.insert(k).second, "invalid singlet basis");
        auto mode = w_.data()+j*(2*n-1)*n;
        validate_modes(mode,n_,k);
        if (k==0) require_measurement(std::equal(w0_.begin(),w0_.end(),mode), "contact mismatch");
    }
    std::set<std::pair<int,int>> pairs;
    std::vector<int> times;
    for (auto [a,b] : cfg.pairs) {
        require_measurement(a>=0 && a<=b && b<=cfg.slices && pairs.emplace(a,b).second, "invalid time pair");
        times.push_back(a);
        times.push_back(b);
    }
    require_measurement(!times.empty(), "empty time grid");
    std::sort(times.begin(),times.end());
    times.erase(std::unique(times.begin(),times.end()),times.end());
    times_ = times.size();
    auto index = [&](int x) { return std::lower_bound(times.begin(),times.end(),x)-times.begin(); };
    for (auto [a,b] : cfg.pairs) {
        require_measurement(pairs.count({cfg.slices-b,cfg.slices-a}), "time pairs must be reflection closed");
        endpoints_.emplace_back(index(a),index(b));
    }
}

Measurement Observables::measure(const Greens& greens) const {
    const int d=2*n_, size=d*d;
    const size_t p=endpoints_.size(), r=relatives_.size(), channels=widths_.size();
    require_measurement(greens.packed.size()==p*4*size && greens.middle.size()==size_t(size),
          "wrong Green block dimensions");
    finite(greens.packed);
    finite(greens.middle);

    Measurement result;
    const size_t cols = std::accumulate(widths_.begin(),widths_.end(),size_t(0));
    Vec raw(p*(cols+3));  // M components, extended-precision dT average, two phi_para endpoints
    int rc = dqcp_v2_spin(d,p,greens.packed.data(),op_row_.data(),op_value_.data(),
                          raw.data(),1,&result.refined);
    if (rc) throw std::runtime_error("guarded spin kernel failed, status "+std::to_string(rc));
    result.components.resize(p*cols);
    result.spin.resize(p*channels);
    result.spin_one.resize(times_*channels);
    result.singlet_one.resize(times_*r);
    result.singlet_two.resize(p*r*r);

    Wick wick(n_,int(r),w_.data());
    Vec early(r), late(r);
    std::vector<bool> seen(times_);
    auto save = [&](size_t time, const Vec& values, Z phi) {
        for (size_t j=0; j<r; ++j)
            endpoint(result.singlet_one[time*r+j],values[j],seen[time]);
        endpoint(result.spin_one[time*channels+channels-3],phi,seen[time]);
        seen[time] = true;
    };
    for (size_t k=0; k<p; ++k) {
        const Z* v = raw.data()+k*(cols+3);
        std::copy_n(v,cols,result.components.data()+k*cols);
        size_t first = 0;
        for (size_t j=0; j<channels; ++j) {
            int count = widths_[j];
            // Match the v2 complex mean. Five-term pairwise summation and
            // multiplication by a rounded reciprocal affect cancelled channels.
            const Z* x=v+first;
            Z sum=count==5 ? ((x[0]+x[1])+(x[2]+x[3]))+x[4]
                           : std::accumulate(x,x+count,Z{});
            result.spin[k*channels+j] = j+1==channels ? v[cols] : sum*(1./count);
            first += count;
        }
        wick.pair(greens.packed.data()+k*4*size,early.data(),late.data(),
                  result.singlet_two.data()+k*r*r);
        save(endpoints_[k].first,early,v[cols+1]);
        save(endpoints_[k].second,late,v[cols+2]);
    }
    Vec down(size);
    dual(d,greens.middle.data(),down.data(),true);
    result.energy = energy(n_,coupling_,w0_.data(),greens.middle.data(),down.data());
    result.structure = structure(n_,op_row_.data(),op_value_.data(),greens.middle.data(),down.data());
    result.m2 = result.structure.front();
    require_measurement(std::isfinite(result.energy.real()) && std::isfinite(result.energy.imag()), "nonfinite energy");
    finite(result.structure);
    finite(result.spin);
    finite(result.singlet_two);
    return result;
}

} // namespace dqcp
