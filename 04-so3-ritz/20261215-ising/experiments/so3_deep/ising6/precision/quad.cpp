// Independent binary128 replay for a single real symmetric G,K sector.
// Inputs are row-major double blocks. Row 0 of the result is pooled.
// Result row b+1 omits block b. No result is copied out on failure.
#include <algorithm>
#include <cfloat>
#include <quadmath.h>

namespace {
using Q = __float128;
constexpr int width = 13;
using Matrix = Q[width][width];
using Vector = Q[width];

enum Status { ok, invalid_argument, invalid_block, bad_metric,
              no_convergence, bad_residual, invalid_output };

Q norm(int n, const Matrix& a) {
    Q sum = 0;
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j)
            sum += a[i][j] * a[i][j];
    return sqrtq(sum);
}

void product(int n, const Matrix& a, const Matrix& b, Matrix& c) {
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            Q t = 0;
            for (int k = 0; k < n; ++k) t += a[i][k] * b[k][j];
            c[i][j] = t;
        }
}

// Cyclic Jacobi rotations. Retain the unrotated matrix for residual checks.
bool diagonalize(int n, const Matrix& original, Matrix& v, Vector& d) {
    Matrix a{};
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            a[i][j] = original[i][j];
            v[i][j] = (i == j);
        }
    const Q floor = scalbnq(norm(n, original), -104);
    if (!__builtin_isfinite(floor)) return false;
    for (int sweep = 0; sweep < 100; ++sweep) {
        bool changed = false;
        for (int p = 0; p < n; ++p) {
            for (int r = p + 1; r < n; ++r) {
                const Q b = a[p][r];
                if (fabsq(b) <= floor) continue;
                changed = true;
                // J = [[c,s],[-s,c]]. Choose |t| <= 1 for J^T a J.
                const Q tau = (a[r][r] - a[p][p]) / (2*b);
                const Q t = (tau < 0 ? -1 : 1) / (fabsq(tau) + sqrtq(1 + tau*tau));
                const Q c = 1 / sqrtq(1 + t*t);
                const Q s = t*c;
                a[p][p] -= t*b;
                a[r][r] += t*b;
                a[p][r] = a[r][p] = 0;
                for (int i = 0; i < n; ++i) {
                    if (i != p && i != r) {
                        const Q x = a[i][p], y = a[i][r];
                        a[p][i] = a[i][p] = c*x - s*y;
                        a[r][i] = a[i][r] = s*x + c*y;
                    }
                    const Q x = v[i][p], y = v[i][r];
                    v[i][p] = c*x - s*y;
                    v[i][r] = s*x + c*y;
                }
            }
        }
        if (!changed) {
            for (int i = 0; i < n; ++i) {
                d[i] = a[i][i];
                if (!__builtin_isfinite(d[i])) return false;
            }
            return true;
        }
    }
    return false;
}

// For normalized H u = e A u, check the original Frobenius-norm criterion.
// For S y = e y in whitened coordinates, check the absolute column norm.
bool residuals(int n, const Matrix& h, const Matrix* a, const Matrix& u,
               const Vector& values) {
    const Q nh = norm(n, h), na = a ? norm(n, *a) : Q(0);
    for (int j = 0; j < n; ++j) {
        Q err = 0, length = 0;
        for (int i = 0; i < n; ++i) {
            Q hu = 0, au = a ? Q(0) : u[i][j];
            for (int k = 0; k < n; ++k) {
                hu += h[i][k]*u[k][j];
                if (a) au += (*a)[i][k]*u[k][j];
            }
            const Q delta = hu - values[j]*au;
            err += delta*delta;
            length += u[i][j]*u[i][j];
        }
        const Q bound = a ? (nh + fabsq(values[j])*na)*sqrtq(length)/50000000
                          : Q(1)/2000000000;
        if (!(length > 0 && __builtin_isfinite(bound) && sqrtq(err) <= bound))
            return false;
    }
    return true;
}

int solve(int n, Matrix& g, Matrix& h, double* result) {
    Vector scale{}, d{}, e{};
    for (int i = 0; i < n; ++i) {
        if (!(g[i][i] > 0)) return bad_metric;
        scale[i] = sqrtq(g[i][i]);
    }
    for (int i = 0; i < n; ++i)
        for (int j = 0; j < n; ++j) {
            const Q den = scale[i]*scale[j];
            g[i][j] /= den;
            h[i][j] /= den;
        }
    Matrix t{}, ht{}, s{}, y{}, u{};
    if (!diagonalize(n, g, t, d)) return no_convergence;
    const auto bounds = std::minmax_element(d, d+n);
    if (!(*bounds.second > 0 && *bounds.first > *bounds.second/10000000000LL))
        return bad_metric;
    // T = V diag(d^(-1/2)), T^T G T = I, S = T^T H T.
    for (int j = 0; j < n; ++j) {
        const Q root = sqrtq(d[j]);
        for (int i = 0; i < n; ++i) t[i][j] /= root;
    }
    product(n, h, t, ht);
    for (int i = 0; i < n; ++i)
        for (int j = 0; j <= i; ++j) {
            Q z = 0;
            for (int k = 0; k < n; ++k)
                z += t[k][i]*ht[k][j] + t[k][j]*ht[k][i];
            s[i][j] = s[j][i] = z/2;
        }
    if (!diagonalize(n, s, y, e)) return no_convergence;
    product(n, t, y, u);
    if (!residuals(n, s, nullptr, y, e) || !residuals(n, h, &g, u, e))
        return bad_residual;
    std::sort(e, e+n);
    for (int i = 0; i < n; ++i) {
        if (fabsq(e[i]) > DBL_MAX) return invalid_output;
        result[i] = static_cast<double>(e[i]);
    }
    return ok;
}

bool symmetric_pair(Q x, Q y) {
    return __builtin_isfinite(x) && __builtin_isfinite(y) &&
           fabsq(x-y) <= (1 + std::min(fabsq(x), fabsq(y)))/500000000;
}
}  // namespace

extern "C" int spectra(int n, int m, const double* G, const double* K, double* out) {
    if (n < 1 || n > width || (m != 64 && m != 128) || !G || !K || !out)
        return invalid_argument;
    double result[129*width];
    for (int row = 0; row <= m; ++row) {
        // Directly sum retained blocks anew, without subtracting from a pooled sum.
        Matrix g{}, h{};
        const int count = row == 0 ? m : m-1;
        for (int b = 0; b < m; ++b) {
            if (b+1 == row) continue;
            for (int i = 0; i < n; ++i)
                for (int j = 0; j <= i; ++j) {
                    const int ij = (b*n+i)*n+j, ji = (b*n+j)*n+i;
                    const Q gx = G[ij], gy = G[ji], hx = K[ij], hy = K[ji];
                    if (row == 0 && (!symmetric_pair(gx, gy) || !symmetric_pair(hx, hy)))
                        return invalid_block;
                    g[i][j] += gx + gy;
                    h[i][j] += hx + hy;
                }
        }
        for (int i = 0; i < n; ++i)
            for (int j = 0; j <= i; ++j) {
                g[j][i] = g[i][j] = g[i][j]/(2*count);
                h[j][i] = h[i][j] = h[i][j]/(2*count);
            }
        const int status = solve(n, g, h, result+row*n);
        if (status != ok) return status;
    }
    std::copy_n(result, (m+1)*n, out);
    return ok;
}
