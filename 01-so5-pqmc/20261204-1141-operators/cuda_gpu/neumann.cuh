#pragma once
#include "expm_kernel.cuh"

namespace dqcuda {
// Nonnegative certificate arithmetic is explicitly directed, independently of
// the compilation unit's FMA contraction setting.
__device__ inline double overlap_delta_up(int n, double scale, double left, double right) {
    double radius = __dadd_ru(__dadd_ru(left, right), __dmul_ru(left, right));
    return __dmul_ru(__dadd_ru(32. * n * DBL_EPSILON, radius), scale);
}

inline size_t neumann_workspace_bytes(int n, int batch) {
    return 2 * size_t(batch) * n * n * sizeof(Z);
}

// Enclose the EXACT residual of the supplied binary64 O and X. Each real dot
// consists of signed real products and is accumulated with directed FMAs.
// These bounds include multiplication, summation, cancellation and subnormal
// rounding; they need no normal-range-only gamma approximation. The returned
// nonnegative components bound the real and imaginary residual components.
__device__ inline Z inverse_residual_interval(int n, int row, int col, const Z *overlap,
                                              const Z *inverse) {
    double real_lo = 0., real_hi = 0., imag_lo = 0., imag_hi = 0.;
    for (int k = 0; k < n; ++k) {
        Z a = overlap[row + k * n], b = inverse[k + col * n];
        real_lo = __fma_rd(a.x, b.x, real_lo);
        real_lo = __fma_rd(-a.y, b.y, real_lo);
        real_hi = __fma_ru(a.x, b.x, real_hi);
        real_hi = __fma_ru(-a.y, b.y, real_hi);
        imag_lo = __fma_rd(a.x, b.y, imag_lo);
        imag_lo = __fma_rd(a.y, b.x, imag_lo);
        imag_hi = __fma_ru(a.x, b.y, imag_hi);
        imag_hi = __fma_ru(a.y, b.x, imag_hi);
    }
    if (!isfinite(real_lo) || !isfinite(real_hi) || !isfinite(imag_lo) || !isfinite(imag_hi))
        return z(INFINITY, INFINITY);
    double identity = row == col ? 1. : 0.;
    double lower = __dsub_rd(identity, real_hi), upper = __dsub_ru(identity, real_lo);
    return z(fmax(fabs(lower), fabs(upper)), fmax(fabs(imag_lo), fabs(imag_hi)));
}

__device__ inline double block_neumann_lower(int n, const Z *overlap, const Z *inverse, Z *bounds) {
    double mu = block_frob(
        n * n, [=](int i) { return inverse[i]; }, true);
    if (!(mu > 0.) || !isfinite(mu))
        return 0.;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        bounds[i] = inverse_residual_interval(n, i % n, i / n, overlap, inverse);
    __syncthreads();
    double residual = block_frob(
        n * n, [=](int i) { return bounds[i]; }, true);
    // ||I-OX||_2 <= r < 1 implies ||O^-1||_2 <= ||X||_2/(1-r).
    // Replacing both norms by upper Frobenius bounds remains conservative.
    if (!(residual < 1.) || !isfinite(residual))
        return 0.;
    return __ddiv_rd(__dsub_rd(1., residual), mu);
}

// Cheap small-cut trial: X is diagonal, so ||X||2=max_j |Xjj|, and every
// residual entry needs just one complex product. A failed trial is harmless;
// the full LU inverse below remains available without refactorization.
__device__ inline double block_diagonal_neumann_lower(int n, const Z *overlap, Z *diagonal,
                                                      Z *bounds) {
    bool bad = false;
    double local = 0.;
    for (int j = threadIdx.x; j < n; j += blockDim.x) {
        Z value = overlap[j + j * n];
        if (!finite_z(value) || (value.x == 0. && value.y == 0.)) {
            diagonal[j] = z(0);
            bad = true;
        } else {
            diagonal[j] = safe_div(z(1.), value);
            bad |= !finite_z(diagonal[j]);
            local = fmax(local, abs_upper(diagonal[j]));
        }
    }
    if (__syncthreads_or(bad))
        return 0.;
    double mu = block_max(local);
    if (!(mu > 0.) || !isfinite(mu))
        return 0.;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
        Z a = overlap[i], b = diagonal[i / n];
        double rl = __fma_rd(-a.y, b.y, __dmul_rd(a.x, b.x));
        double rh = __fma_ru(-a.y, b.y, __dmul_ru(a.x, b.x));
        double il = __fma_rd(a.y, b.x, __dmul_rd(a.x, b.y));
        double ih = __fma_ru(a.y, b.x, __dmul_ru(a.x, b.y));
        if (!isfinite(rl) || !isfinite(rh) || !isfinite(il) || !isfinite(ih)) {
            bounds[i] = z(INFINITY, INFINITY);
            continue;
        }
        double identity = i % n == i / n ? 1. : 0.;
        double low = __dsub_rd(identity, rh), high = __dsub_ru(identity, rl);
        if (!isfinite(low) || !isfinite(high))
            bounds[i] = z(INFINITY, INFINITY);
        else
            bounds[i] = z(fmax(fabs(low), fabs(high)), fmax(fabs(il), fabs(ih)));
    }
    __syncthreads();
    double residual = block_frob(
        n * n, [=](int i) { return bounds[i]; }, true);
    if (!(residual < 1.) || !isfinite(residual))
        return 0.;
    return __ddiv_rd(__dsub_rd(1., residual), mu);
}

// For larger cuts the tiled kernel below evaluates OX using exactly four
// __fma_rn operations per k (two per real component), with no vendor algorithm
// dependency. 8n+4 bounds the operation count conservatively. Using eps=2u in gamma_m
// deliberately overestimates its relative error. Summing absolute component
// products is bounded by ||O||F ||X||F; the factor 2 also covers the splitting
// of a complex dot into its real and imaginary accumulation paths.
// Each operation contributes at most one minimum-subnormal absolute error.
// 2*n*m*minsub/(1-m*eps) bounds their Frobenius accumulation, including both
// components. Rejecting 4*norm_product>DBL_MAX rules out intermediate overflow.
__device__ inline double block_neumann_gemm_lower(int n, const Z *overlap, const Z *inverse,
                                                  const Z *product) {
    double mu = block_frob(
        n * n, [=](int i) { return inverse[i]; }, true);
    double onorm = block_frob(
        n * n, [=](int i) { return overlap[i]; }, true);
    double norm_product = __dmul_ru(onorm, mu);
    if (!(mu > 0.) || !isfinite(mu) || !isfinite(norm_product) || norm_product > DBL_MAX / 4.)
        return 0.;
    double computed = block_frob(
        n * n,
        [=](int i) {
            Z value = product[i];
            if (!finite_z(value))
                return z(INFINITY, INFINITY);
            double diagonal = i % n == i / n ? 1. : 0.;
            double lo = __dsub_rd(diagonal, value.x), hi = __dsub_ru(diagonal, value.x);
            if (!isfinite(lo) || !isfinite(hi))
                return z(INFINITY, INFINITY);
            return z(fmax(fabs(lo), fabs(hi)), fabs(value.y));
        },
        true);
    double operations = 8. * n + 4.;
    double numerator = __dmul_ru(operations, DBL_EPSILON);
    double denominator = __dsub_rd(1., numerator);
    if (!(denominator > 0.))
        return 0.;
    double gamma = __ddiv_ru(numerator, denominator);
    double rounding = __dmul_ru(__dmul_ru(2., gamma), norm_product);
    double underflow = __ddiv_ru(__dmul_ru(2. * n, __dmul_ru(operations, 0x1p-1074)), denominator);
    double residual = __dadd_ru(computed, __dadd_ru(rounding, underflow));
    if (!(residual < 1.) || !isfinite(residual))
        return 0.;
    return __ddiv_rd(__dsub_rd(1., residual), mu);
}

__global__ void neumann_product_kernel(int n, const Z *overlaps, const Z *inverses, Z *products,
                                       const double *threshold, const double *lower,
                                       const int *needs_svd, const int *active, int mask_period,
                                       DeviceError *err) {
    if (block_failed(err))
        return;
    int tiles = (n + 15) / 16, per_matrix = tiles * tiles;
    int chain = blockIdx.x / per_matrix, tile = blockIdx.x % per_matrix;
    if (active && !active[mask_period ? chain % mask_period : chain])
        return;
    if (needs_svd[chain] || lower[chain] > threshold[chain])
        return;
    __shared__ Z left[256], right[256];
    int lane = threadIdx.x, row = (tile % tiles) * 16 + lane % 16,
        col = (tile / tiles) * 16 + lane / 16;
    overlaps += size_t(chain) * n * n;
    inverses += size_t(chain) * n * n;
    Z value = z(0);
    for (int start = 0; start < n; start += 16) {
        int a_col = start + lane / 16, b_row = start + lane % 16;
        left[lane] = row < n && a_col < n ? overlaps[row + a_col * n] : z(0);
        right[lane] = b_row < n && col < n ? inverses[b_row + col * n] : z(0);
        __syncthreads();
        for (int k = 0; k < 16 && start + k < n; ++k) {
            Z a = left[lane % 16 + 16 * k], b = right[k + 16 * (lane / 16)];
            value.x = __fma_rn(a.x, b.x, value.x);
            value.x = __fma_rn(-a.y, b.y, value.x);
            value.y = __fma_rn(a.x, b.y, value.y);
            value.y = __fma_rn(a.y, b.x, value.y);
        }
        __syncthreads();
    }
    if (row < n && col < n)
        products[size_t(chain) * n * n + row + col * n] = value;
}

__device__ inline bool neumann_input_ok(int n, const Z *overlap, DeviceError *err, int chain,
                                        int slice) {
    bool bad = false;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        bad |= !finite_z(overlap[i]);
    if (__syncthreads_or(bad)) {
        if (!threadIdx.x)
            error(err, 250, chain, slice, 0);
        return false;
    }
    return true;
}

// N<=16: LU, trial inverse, outward residual and certificate share one CTA.
__global__ void neumann_small_kernel(int n, const Z *overlaps, const double *threshold, Z *factors,
                                     int *pivots, double *logs, int *singular, double *lower,
                                     int *needs_svd, const int *active, int mask_period,
                                     DeviceError *err, int slice, const double *known_lower) {
    if (block_failed(err))
        return;
    int chain = blockIdx.x;
    if (active && !active[mask_period ? chain % mask_period : chain]) {
        if (!threadIdx.x)
            needs_svd[chain] = 0;
        return;
    }
    if (!(isfinite(threshold[chain]) && threshold[chain] >= 0.)) {
        if (!threadIdx.x)
            error(err, 251, chain, slice, 0);
        return;
    }
    size_t offset = size_t(chain) * n * n;
    const Z *overlap = overlaps + offset;
    double hint = known_lower ? known_lower[chain] : 0.;
    __syncthreads(); // known_lower may alias lower, which is reset below.
    if (!threadIdx.x) {
        lower[chain] = 0.;
        needs_svd[chain] = 1;
    }
    extern __shared__ Z neumann_shared[];
    Z *lu = neumann_shared;
    Z *bounds = lu + n * n;
    Z *original = bounds + n * n;
    Z *diagonal = original + n * n;
    int *piv = reinterpret_cast<int *>(diagonal + n);
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        original[i] = lu[i] = overlap[i];
    __syncthreads();
    if (!neumann_input_ok(n, original, err, chain, slice))
        return;
    __shared__ double factor_log;
    if (threadIdx.x < 32) {
        double logabs;
        bool resolved = small_warp_factor(n, lu, piv, logabs);
        if (!threadIdx.x) factor_log = resolved ? logabs : -INFINITY;
    }
    __syncthreads();
    bool good = isfinite(factor_log);
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        factors[offset + i] = lu[i];
    for (int i = threadIdx.x; i < n; i += blockDim.x)
        pivots[size_t(chain) * n + i] = piv[i];
    if (!threadIdx.x) {
        logs[chain] = factor_log;
        singular[chain] = !good;
    }
    if (!good)
        return;
    if (isfinite(hint) && hint > threshold[chain]) {
        profile_certificate(err, PerturbedCacheHit);
        if (!threadIdx.x) {
            lower[chain] = hint;
            needs_svd[chain] = 0;
        }
        return;
    }
    bool dense = false;
    if (n >= 9) {
        for (int idx = threadIdx.x; idx < n*n; idx += blockDim.x) {
            int col = idx / n;
            Z entry = original[idx], diag = original[col*(n+1)];
            dense |= idx % n != col && n*fmax(fabs(entry.x), fabs(entry.y)) > fabs(diag.x) + fabs(diag.y);
        }
    }
    bool defer_diagonal = __syncthreads_or(dense);
    double diagonal_lower = defer_diagonal ? 0. : block_diagonal_neumann_lower(n, original, diagonal, bounds);
    if (diagonal_lower > threshold[chain]) {
        if (!threadIdx.x) {
            lower[chain] = diagonal_lower;
            needs_svd[chain] = 0;
        }
        return;
    }
    double certificate = 0.;
    Z *inverse = lu;
    if (packed_lu_inverse(n, lu, piv, bounds, inverse)) {
        bool outside = false;
        if (n >= 9) {
            for (int idx = threadIdx.x; idx < n*n; idx += blockDim.x) {
                Z operand = original[idx], trial = inverse[idx];
                auto unsafe = [](double x) {
                    return x != 0. && (fabs(x) < 0x1p-400 || fabs(x) > 0x1p400);
                };
                outside |= unsafe(operand.x) || unsafe(operand.y) || unsafe(trial.x) || unsafe(trial.y);
            }
            if (!__syncthreads_or(outside)) {
                small_complex_mma(n, n, n, original, n, false, inverse, n, false, bounds, n);
                certificate = block_neumann_gemm_lower(n, original, inverse, bounds);
            }
        }
        if (!(certificate > threshold[chain]))
            certificate = block_neumann_lower(n, original, inverse, bounds);
    }
    if (defer_diagonal && !(certificate > threshold[chain]))
        certificate = fmax(certificate, block_diagonal_neumann_lower(n, original, diagonal, bounds));
    if (!threadIdx.x) {
        lower[chain] = certificate;
        needs_svd[chain] = !(isfinite(threshold[chain]) && threshold[chain] >= 0. &&
                             certificate > threshold[chain]);
    }
}

template <bool Shared>
__global__ void neumann_factor_inverse_kernel(int n, const Z *overlaps, Z *factors, int *pivots,
                                              double *logs, int *singular, Z *inverses,
                                              double *lower, int *needs_svd, const int *active,
                                              int mask_period, DeviceError *err, int slice,
                                              const double *threshold, const double *known_lower) {
    if (block_failed(err))
        return;
    int chain = blockIdx.x;
    if (active && !active[mask_period ? chain % mask_period : chain]) {
        if (!threadIdx.x)
            needs_svd[chain] = 0;
        return;
    }
    if (!(isfinite(threshold[chain]) && threshold[chain] >= 0.)) {
        if (!threadIdx.x)
            error(err, 251, chain, slice, 0);
        return;
    }
    size_t offset = size_t(chain) * n * n;
    const Z *overlap = overlaps + offset;
    double hint = known_lower ? known_lower[chain] : 0.;
    __syncthreads();
    if (!threadIdx.x) {
        lower[chain] = 0.;
        needs_svd[chain] = 1;
    }
    extern __shared__ Z neumann_shared[];
    Z *lu = Shared ? neumann_shared : factors + offset;
    bool stage_rhs = Shared && n >= 17 && n <= 64;
    int *piv = Shared ? reinterpret_cast<int *>(lu + (stage_rhs ? 2 : 1) * n * n) : pivots + size_t(chain) * n;
    Z *inverse = stage_rhs ? lu + n * n : inverses + offset;
    bool bad_input = false;
    for (int idx = threadIdx.x; idx < n*n; idx += blockDim.x) {
        Z value = overlap[idx];
        lu[idx] = value;
        bad_input |= !finite_z(value);
    }
    if (__syncthreads_or(bad_input)) {
        if (!threadIdx.x) error(err, 250, chain, slice, 0);
        return;
    }
    double logabs;
    bool good = block_lu(n, lu, piv, logabs, err, chain, slice, false) && isfinite(logabs);
    if constexpr (Shared) {
        for (int i = threadIdx.x; i < n * n; i += blockDim.x)
            factors[offset + i] = lu[i];
        for (int i = threadIdx.x; i < n; i += blockDim.x)
            pivots[size_t(chain) * n + i] = piv[i];
    }
    if (!threadIdx.x) {
        logs[chain] = good ? logabs : -INFINITY;
        singular[chain] = !good;
    }
    if (!good)
        return;
    if (isfinite(hint) && hint > threshold[chain]) {
        profile_certificate(err, PerturbedCacheHit);
        if (!threadIdx.x) {
            lower[chain] = hint;
            needs_svd[chain] = 0;
        }
        return;
    }
    bool solved;
    if (stage_rhs) {
        solved = packed_lu_inverse(n, lu, piv, inverse, inverses + offset);
    } else {
        for (int idx = threadIdx.x; idx < n*n; idx += blockDim.x)
            inverse[idx] = z(idx % n == idx / n ? 1. : 0.);
        __syncthreads();
        solved = block_lu_solve(n, n, lu, piv, inverse, err, chain, slice, false);
    }
    if (!threadIdx.x)
        needs_svd[chain] = !solved;
}

__global__ void neumann_residual_kernel(int n, const Z *overlaps, const Z *inverses,
                                        const Z *products, const double *threshold, double *lower,
                                        int *needs_svd, const int *active, int mask_period,
                                        DeviceError *err) {
    if (block_failed(err))
        return;
    int chain = blockIdx.x;
    if (active && !active[mask_period ? chain % mask_period : chain])
        return;
    if (needs_svd[chain])
        return;
    if (lower[chain] > threshold[chain])
        return; // Weyl hint + fresh successful LU.
    size_t offset = size_t(chain) * n * n;
    double certificate =
        block_neumann_gemm_lower(n, overlaps + offset, inverses + offset, products + offset);
    if (!threadIdx.x) {
        lower[chain] = certificate;
        needs_svd[chain] = !(isfinite(threshold[chain]) && threshold[chain] >= 0. &&
                             certificate > threshold[chain]);
    }
}

// needs_svd==0 certifies sigma_min(O)>threshold; needs_svd==1 MUST take the
// full spectrum path. Failed trial factors/inverses never raise a numerical
// error themselves: the unchanged full-SVD policy makes the final decision.
inline void launch_neumann(Context &c, int n, int batch, const Z *overlaps, const double *threshold,
                           Z *factors, int *pivots, double *logs, int *singular, double *lower,
                           int *needs_svd, void *workspace, int slice = -1,
                           const int *active = nullptr, int mask_period = 0,
                           const double *known_lower = nullptr) {
    size_t small_bytes = (3 * size_t(n) * n + n) * sizeof(Z) + size_t(n) * sizeof(int);
    if (n <= 16 && shared_fits(c, neumann_small_kernel, small_bytes)) {
        neumann_small_kernel<<<batch, 64, small_bytes, c.stream>>>(
            n, overlaps, threshold, factors, pivots, logs, singular, lower, needs_svd, active,
            mask_period, c.err, slice, known_lower);
        launch_check();
        return;
    }
    Z *inverse = static_cast<Z *>(workspace);
    Z *products = inverse + size_t(batch) * n * n;
    size_t factor_bytes = (n >= 17 && n <= 64 ? 2 : 1) * size_t(n) * n * sizeof(Z) + size_t(n) * sizeof(int);
    if (n <= 96 && shared_fits(c, neumann_factor_inverse_kernel<true>, factor_bytes))
        neumann_factor_inverse_kernel<true><<<batch, 256, factor_bytes, c.stream>>>(
            n, overlaps, factors, pivots, logs, singular, inverse, lower, needs_svd, active,
            mask_period, c.err, slice, threshold, known_lower);
    else
        neumann_factor_inverse_kernel<false><<<batch, 128, 0, c.stream>>>(
            n, overlaps, factors, pivots, logs, singular, inverse, lower, needs_svd, active,
            mask_period, c.err, slice, threshold, known_lower);
    launch_check();
    int tiles = (n + 15) / 16;
    neumann_product_kernel<<<batch * tiles * tiles, 256, 0, c.stream>>>(
        n, overlaps, inverse, products, threshold, lower, needs_svd, active, mask_period, c.err);
    launch_check();
    neumann_residual_kernel<<<batch, 128, 0, c.stream>>>(
        n, overlaps, inverse, products, threshold, lower, needs_svd, active, mask_period, c.err);
    launch_check();
}

__global__ void cut_threshold_kernel(int n, int batch, const double *scale, const double *left,
                                     const double *right, double *threshold, DeviceError *err,
                                     int slice) {
    bool failed = block_failed(err);
    int chain = blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= batch || failed)
        return;
    double lr = left ? left[chain] : 0., rr = right ? right[chain] : 0.;
    double norm = scale ? scale[chain] : 1.;
    double delta = overlap_delta_up(n, norm, lr, rr);
    if (!(lr >= 0. && rr >= 0. && norm >= 0. && isfinite(delta))) {
        error(err, 252, chain, slice, 0);
        return;
    }
    threshold[chain] = delta;
}
inline void launch_cut_threshold(Context &c, int n, int batch, const double *scale,
                                 const double *left, const double *right, double *threshold,
                                 int slice = -1) {
    cut_threshold_kernel<<<(batch + 127) / 128, 128, 0, c.stream>>>(n, batch, scale, left, right,
                                                                    threshold, c.err, slice);
    launch_check();
}

__global__ void neumann_cut_check_kernel(int n, int batch, const double *sigma, const double *lower,
                                         const int *needs_svd, const double *threshold,
                                         const int *singular, double *logabs, bool coordinates,
                                         DeviceError *err, int slice) {
    bool failed = block_failed(err);
    int chain = blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= batch || failed)
        return;
    double minimum = lower[chain];
    if (needs_svd[chain]) {
        sigma += size_t(chain) * n;
        minimum = sigma[n - 1];
        double value = 0.;
        for (int i = 0; i < n; ++i) {
            if (!(isfinite(sigma[i]) && sigma[i] >= 0.)) {
                error(err, 253, chain, slice, i);
                return;
            }
            value += log(sigma[i]);
        }
        logabs[chain] = value;
    }
    if (!(isfinite(minimum) && minimum > threshold[chain] && isfinite(logabs[chain]))) {
        error(err, 253, chain, slice, 0);
        return;
    }
    // A full SVD may certify a cut whose trial LU failed. A requested solve
    // must nevertheless never consume that failed/singular triangular factor.
    if (coordinates && singular[chain])
        error(err, 254, chain, slice, 0);
}
inline void launch_neumann_cut_check(Context &c, int n, int batch, const double *sigma,
                                     const double *lower, const int *needs_svd,
                                     const double *threshold, const int *singular, double *logabs,
                                     bool coordinates, int slice = -1) {
    neumann_cut_check_kernel<<<(batch + 127) / 128, 128, 0, c.stream>>>(
        n, batch, sigma, lower, needs_svd, threshold, singular, logabs, coordinates, c.err, slice);
    launch_check();
}
} // namespace dqcuda
