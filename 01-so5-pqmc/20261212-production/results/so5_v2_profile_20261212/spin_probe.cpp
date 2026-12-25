// Offline N=8,12 probe for spin_channels_multiplet. No sampling or Green code.
// g++ -std=c++17 -O3 -march=znver3 -ffp-contract=off -fPIC -shared spin_probe.cpp -o libspin_probe.so
#include <array>
#include <cmath>
#include <complex>
#include <cstddef>

namespace {
using Z = std::complex<double>;
constexpr int one_body = 17, tensors = 4, operators = one_body + tensors;
constexpr int width = one_body + 1 + tensors + 2;  // 22 M values and two longitudinal endpoints

inline double sign(int i) { return (i & 1) ? -1.0 : 1.0; }

// The production Y_lm matrices have at most one nonzero per column and
// commute with J. The driver verifies both assumptions without thresholding.
// For all modes it passes C=JA, where A is the early matrix.
template<int d>
int run(std::size_t count, const Z* input, const int* row, const double* val, Z* output) {
    constexpr int size = d*d;
    for (int k = 0; k < operators*d; ++k) {
        if (row[k] < 0 || row[k] >= d || !std::isfinite(val[k])) return 2;
    }
    for (std::size_t p = 0; p < count; ++p) {
        const Z* late = input + p*4*size;
        const Z* early = late + size;
        const Z* g = early + size;
        const Z* h = g + size;
        Z* out = output + p*width;
        std::array<Z, size> x, u, y;
        // X=JG, X^dagger=J H_down. In the longitudinal channel,
        // tr[J d]-tr[J(I-J d^dagger J)]=2 Re tr[J d] since tr J=0.
        Z cross{};
        double ep = 0, lp = 0, norm2 = 0;
        for (int i = 0; i < d; ++i) {
            ep += sign(i)*early[i*d+i].real();
            lp += sign(i)*late[i*d+i].real();
            for (int j = 0; j < d; ++j) {
                const int ij = i*d+j;
                x[ij] = sign(i)*g[ij];
                norm2 += std::norm(x[ij]);
                cross += x[ij]*(sign(j)*h[j*d+i]);
            }
        }
        out[22] = 2*ep;
        out[23] = 2*lp;
        out[17] = out[22]*out[23] + 2*cross.real();

        // U=XX^dagger, Y=UX. These are shared by all four tensor components.
        for (int i = 0; i < d; ++i) {
            for (int j = 0; j <= i; ++j) {
                Z t{};
                for (int k = 0; k < d; ++k) t += x[i*d+k]*std::conj(x[j*d+k]);
                u[i*d+j] = t;
                u[j*d+i] = std::conj(t);
            }
        }
        y.fill(Z{});
        for (int i = 0; i < d; ++i)
            for (int k = 0; k < d; ++k)
                for (int j = 0; j < d; ++j)
                    y[i*d+j] += u[i*d+k]*x[k*d+j];

        for (int k = 0; k < operators; ++k) {
            const int* r = row + k*d;
            const double* v = val + k*d;
            // F(Q,R)=tr(C^dagger Q C R^dagger). For ordinary channels C=JA.
            // C is real, with C[r[i],i]=v[i]. A zero column has v[i]=0.
            Z f{}, xc{}, cx{}, fxy{}, fyx{};
            for (int i = 0; i < d; ++i) {
                for (int j = 0; j < d; ++j) {
                    const int source = r[i]*d+r[j], ij = i*d+j;
                    const double w = v[i]*v[j];
                    const Z xbar = std::conj(x[ij]);
                    f += w*x[source]*xbar;
                    if (k >= one_body) {
                        xc += v[j]*x[i*d+r[j]]*xbar;
                        cx += v[i]*x[r[i]*d+j]*xbar;
                        fxy += w*x[source]*std::conj(y[ij]);
                        fyx += w*y[source]*xbar;
                    }
                }
            }
            // For tensors, the four factors in the reference are
            // (ag,ah,bg,bh)=(X,X^dagger,C^dagger X,C X^dagger).
            // Cyclicity turns the exchange traces into F(X,Y) and F(Y,X).
            if (k < one_body) out[k] = f;
            else out[k+1] = norm2*f + xc*cx - fxy - fyx;
        }
        for (int k = 0; k < width; ++k)
            if (!std::isfinite(out[k].real()) || !std::isfinite(out[k].imag())) return 3;
    }
    return 0;
}
}  // namespace

extern "C" int spin_probe(int d, std::size_t count, const Z* input, const int* row,
                          const double* val, Z* output) {
    if (!count || !input || !row || !val || !output) return 1;
    if (d == 4) return run<4>(count, input, row, val, output);
    if (d == 6) return run<6>(count, input, row, val, output);
    if (d == 8) return run<8>(count, input, row, val, output);
    if (d == 16) return run<16>(count, input, row, val, output);
    if (d == 24) return run<24>(count, input, row, val, output);
    return 1;
}
