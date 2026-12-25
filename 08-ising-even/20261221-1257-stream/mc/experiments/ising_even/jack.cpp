// Native double delete-group jackknife for one beta. No trajectory generation.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <vector>

namespace {
using Real = long double;
using Wide = __float128;  // GCC binary128 for the independent determinant test.
static_assert(std::numeric_limits<Real>::digits >= 64);
using Mat = std::array<Real, 3>;   // 00,01,11
using Means = std::array<Mat, 4>;  // G,K,GB,KB
constexpr int dim = 9;
using Row = std::array<Real, dim>; // raw normalized G,K; balanced E0,E1,gap
constexpr double missing = std::numeric_limits<double>::quiet_NaN();

void require(bool ok) {
    if (!ok) throw std::runtime_error("invalid jackknife input or arithmetic");
}

double finite_value(Real x) {
    double y = double(x);
    require(std::isfinite(y));
    return y;
}

// Preserve the low part across both additions and removals of group sums.
struct Sum {
    Real s = 0, err = 0;
    void add(Real x) {
        Real t = s+x;
        err += std::abs(s) >= std::abs(x) ? (s-t)+x : (x-t)+s;
        s = t;
    }
    void merge(const Sum& x, int sign) { add(sign*x.s); add(sign*x.err); }
};
using Sums = std::array<Sum, 12>;

Means means(const Sums& total, int64_t count, const Sums* i, const Sums* j) {
    Means m;
    for (int a = 0; a < 12; ++a) {
        Sum x = total[a];
        if (i) x.merge((*i)[a], -1);
        if (j) x.merge((*j)[a], -1);
        m[a/3][a%3] = finite_value((x.s+x.err)/count);
    }
    return m;
}

// Check each ordered root against det(K-xG), independently of the rotation.
// The parabola opens upward. Its vertex separates the two monotone branches,
// so signs at the ends of the allowed interval suffice, even for a double root.
bool verify(const Mat& g, const Mat& k, Real low, Real high) {
    const Wide a=g[0], b=g[1], c=g[2], u=k[0], v=k[1], w=k[2];
    const Wide mid = (a*w+c*u-2*b*v)/(2*(a*c-b*b));
    auto p = [&](Wide x) { return (u-x*a)*(w-x*c)-(v-x*b)*(v-x*b); };
    Wide l = low, h = high;
    Wide dl = 1e-6L*std::max(1.L,std::abs(low));
    Wide dh = 1e-6L*std::max(1.L,std::abs(high));
    return l-dl <= mid && p(l-dl) >= 0 && (l+dl >= mid || p(l+dl) <= 0)
        && h+dh >= mid && p(h+dh) >= 0 && (h-dh <= mid || p(h-dh) <= 0);
}

bool solve(Mat g, Mat k, double& condition, Mat& energy) {
    condition = missing;
    if (g[2] > g[0]) {
        std::swap(g[0],g[2]);
        std::swap(k[0],k[2]);
    }
    const auto [a,b,c] = g;
    const auto [u,v,w] = k;
    const Real d = Real(Wide(a)*c-Wide(b)*b);
    if (a <= 0 || d <= 0) return false;
    const Real ng = (a+c+std::hypot(a-c,2*b))/2;
    const Real nk = (std::abs(u+w)+std::hypot(u-w,2*v))/2;
    condition = finite_value(ng*ng/d);
    if (condition > 1e9) return false;

    // Pivoted Cholesky G=L L^T. Diagonalize L^-1 K L^-T with the smaller
    // Jacobi tangent; back-transform both eigenvectors for a backward check.
    const Real r = b/a, s = std::sqrt(a), z = std::sqrt(d/a);
    const Real x = u/a, y = (v-r*u)/std::sqrt(d), t = (w-r*(2*v-r*u))/(d/a);
    const Real delta = (t-x)/2;
    const Real tan = y == 0 ? 0 : y/(delta+std::copysign(std::hypot(delta,y),delta));
    auto residual_ok = [&](Real e, Real f, Real h) {
        const Real v1 = h/z, v0 = f/s-r*v1;
        const Real p = u*v0+v*v1-e*(a*v0+b*v1);
        const Real q = v*v0+w*v1-e*(b*v0+c*v1);
        return std::hypot(p,q) <= 1e-11L*(nk+std::abs(e)*ng)*std::hypot(v0,v1);
    };
    Real e0 = x-tan*y, e1 = t+tan*y;
    if (!residual_ok(e0,1,-tan) || !residual_ok(e1,tan,1)) return false;
    if (e1 < e0) std::swap(e0,e1);
    if (!verify(g,k,e0,e1)) return false;
    energy = {e0,e1,e1-e0};
    return true;
}

struct Conditions {
    double full = missing, worst = 0;
    void observe(double value, bool first) {
        if (first) full = value;
        if (std::isnan(value) || value > worst) worst = value;
    }
};

void write(const Row& x, double* out) {
    for (int a = 0; a < dim; ++a) out[a] = finite_value(x[a]);
}

void covariance(std::vector<Row>& corrected, double* cov, double* se) {
    const int64_t n = corrected.size();
    for (int a = 0; a < dim; ++a) {
        const Real base = corrected[0][a];
        Real center = 0;
        for (auto& x : corrected) center += x[a]-base;
        for (auto& x : corrected) x[a] = (x[a]-base)-center/n;
    }
    for (int a = 0; a < dim; ++a) {
        for (int b = 0; b <= a; ++b) {
            Real product = 0;
            for (const auto& x : corrected) product += x[a]*x[b];
            cov[dim*a+b] = cov[dim*b+a] = finite_value(product*(n-1)/n);
        }
        se[a] = std::sqrt(cov[dim*a+a]);
    }
}
}  // namespace

// Inputs: weighted [group,stratum,row,column] binary64 in C order.
// Outputs: raw means [G,K,2,2], conditions [basis,full/max], two [n+1,9]
// tables (full then delete-one rows), bias [9], covariance [9,9], SE [9].
// Return 1 on scientific failure, preserving usable rows; -1 for invalid I/O.
extern "C" int jackknife(int64_t n, int64_t strata, const double* g, const double* k,
                         const double* gb, const double* kb, double* raw, double* cond,
                         double* estimates, double* corrected, double* bias,
                         double* cov, double* se) noexcept {
    try {
        require(n >= 3 && strata > 0 && n <= INT64_MAX/4/strata && n < INT64_MAX/dim);
        const double* arrays[] = {g,k,gb,kb};
        Sums total{};
        std::vector<Sums> groups(n);
        for (int64_t i = 0; i < n; ++i) {
            for (int m = 0; m < 4; ++m) for (int64_t t = 0; t < strata; ++t) {
                const double* x = arrays[m]+4*(i*strata+t);
                require(x[1] == x[2]);
                for (int j = 0; j < 3; ++j) {
                    const double value = x[j == 2 ? 3 : j];
                    require(std::isfinite(value));
                    groups[i][3*m+j].add(value);
                }
            }
            for (int a = 0; a < 12; ++a) total[a].merge(groups[i][a],1);
        }

        Conditions stats[2];
        bool ok = true;
        auto evaluate = [&](int64_t i, int64_t j, double* save) {
            const int64_t count = n-(i>=0)-(j>=0);
            Means m = means(total,count*strata,i<0 ? nullptr : &groups[i],
                            j<0 ? nullptr : &groups[j]);
            bool valid = true;
            Mat e{};
            for (int b = 0; b < 2; ++b) {
                if (i < 0) {
                    raw[4*b] = m[b][0];
                    raw[4*b+1] = raw[4*b+2] = m[b][1];
                    raw[4*b+3] = m[b][2];
                }
                double condition;
                if (!solve(m[2*b],m[2*b+1],condition,e)) valid = false;
                stats[b].observe(condition,i<0);
            }
            Row x{};
            if (!valid) {
                ok = false;
                if (save) std::fill_n(save,dim,missing);
                return x;
            }
            const Real tr = m[0][0]+m[0][2];
            for (int a = 0; a < 6; ++a) x[a] = m[a/3][a%3]/tr;
            std::copy(e.begin(),e.end(),x.begin()+6);
            if (save) write(x,save);
            return x;
        };

        const Row full = evaluate(-1,-1,estimates);
        std::vector<Row> leave(n), inner(n);
        Row delta{};
        for (int64_t i = 0; i < n; ++i) {
            leave[i] = evaluate(i,-1,estimates+dim*(i+1));
            for (int a = 0; a < dim; ++a) delta[a] += leave[i][a]-full[a];
        }
        // A pair appears in two outer samples. Keep only the sums of
        // differences needed by those two inner bias corrections.
        for (int64_t i = 0; i < n; ++i) for (int64_t j = i+1; j < n; ++j) {
            const Row pair = evaluate(i,j,nullptr);
            for (int a = 0; a < dim; ++a) {
                inner[i][a] += pair[a]-leave[i][a];
                inner[j][a] += pair[a]-leave[j][a];
            }
        }
        for (int b = 0; b < 2; ++b) {
            cond[2*b] = stats[b].full;
            cond[2*b+1] = stats[b].worst;
        }
        if (!ok) return 1;
        for (int a = 0; a < dim; ++a) {
            Real shift = delta[a]*(n-1)/n;
            bias[a] = finite_value(shift);
            corrected[a] = finite_value(full[a]-shift);
        }
        for (int64_t i = 0; i < n; ++i) {
            for (int a = 0; a < dim; ++a)
                inner[i][a] = leave[i][a]-inner[i][a]*(n-2)/(n-1);
            write(inner[i],corrected+dim*(i+1));
        }
        covariance(inner,cov,se);
        return 0;
    } catch (...) {
        return -1;
    }
}
