#pragma once
#include "cuda_common.cuh"
#include "blocked_la.cuh"
#include <cfloat>
#include <cmath>
namespace dqcuda {

template <bool Shared>
__global__ void lu_factor_kernel(int n, const Z *input, Z *output, int *piv, double *logs,
                                 int *singular, DeviceError *err, int slice) {
    if (block_failed(err))
        return;
    extern __shared__ Z shared[];
    int chain = blockIdx.x;
    size_t offset = size_t(chain) * n * n;
    input += offset;
    output += offset;
    piv += size_t(chain) * n;
    Z *a = Shared ? shared : output;
    int *local_piv = Shared ? reinterpret_cast<int *>(shared + n * n) : piv;
    bool bad = false;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
        a[i] = input[i];
        bad |= !finite_z(input[i]);
    }
    if (__syncthreads_or(bad)) {
        if (!threadIdx.x)
            error(err, 200, chain, slice, 0);
        return;
    }
    double logabs;
    bool resolved = block_lu(n, a, local_piv, logabs, err, chain, slice);
    if constexpr (Shared)
        for (int k = threadIdx.x; k < n; k += blockDim.x)
            piv[k] = local_piv[k];
    if (!threadIdx.x) {
        logs[chain] = resolved ? logabs : -INFINITY;
        singular[chain] = !resolved;
        if (resolved && !isfinite(logabs))
            error(err, 202, chain, slice, 0);
    }
    for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
        if constexpr (Shared)
            output[i] = a[i];
        if (!finite_z(a[i]))
            error(err, 203, chain, slice, i);
    }
}
inline void lu_factor(Context &c, int n, int batch, const Z *a, Z *lu, int *piv, double *logs,
                      int *singular, int slice = -1) {
    size_t bytes = size_t(n) * n * sizeof(Z) + size_t(n) * sizeof(int);
    if (n <= 96 && shared_fits(c, lu_factor_kernel<true>, bytes))
        lu_factor_kernel<true>
            <<<batch, 256, bytes, c.stream>>>(n, a, lu, piv, logs, singular, c.err, slice);
    else
        lu_factor_kernel<false>
            <<<batch, 256, 0, c.stream>>>(n, a, lu, piv, logs, singular, c.err, slice);
    launch_check();
}

// A warp owns one RHS column. Three row segments cover n<=96 and stay in
// registers: explicit variables avoid dynamically indexed local-memory arrays.
__device__ inline Z warp_rhs_value(Z x0, Z x1, Z x2, int row) {
    Z local = row < 32 ? x0 : (row < 64 ? x1 : x2);
    return z(__shfl_sync(0xffffffffu, local.x, row & 31),
             __shfl_sync(0xffffffffu, local.y, row & 31));
}
__device__ inline void warp_rhs_set(Z &x0, Z &x1, Z &x2, int lane, int row, Z value) {
    if (lane == (row & 31)) {
        if (row < 32) x0 = value;
        else if (row < 64) x1 = value;
        else x2 = value;
    }
}
__device__ inline bool block_warp_lu_solve(int n, int nrhs, const Z *lu, const int *piv,
                                          const Z *rhs, Z *out, DeviceError *err,
                                          int chain, int slice, bool report_errors = true) {
    bool invalid = false;
    for (int k = threadIdx.x; k < n; k += blockDim.x) {
        if (piv[k] < k || piv[k] >= n || !finite_z(lu[k + k * n]) ||
            absv(lu[k + k * n]) == 0.) {
            if (report_errors) error(err, 204, chain, slice, k);
            invalid = true;
        }
    }
    if (__syncthreads_or(invalid))
        return false;
    int lane = threadIdx.x & 31, warp = threadIdx.x >> 5;
    int warps = blockDim.x >> 5;
    bool numerical_bad = false;
    for (int col = warp; col < nrhs; col += warps) {
        const Z *b = rhs + size_t(col) * n;
        Z x0 = lane < n ? b[lane] : z(0);
        Z x1 = lane + 32 < n ? b[lane + 32] : z(0);
        Z x2 = lane + 64 < n ? b[lane + 64] : z(0);
        bool bad = !finite_z(x0) || !finite_z(x1) || !finite_z(x2);
        if (__any_sync(0xffffffffu, bad)) {
            if (!lane && report_errors) error(err, 205, chain, slice, col * n);
            numerical_bad = true;
            continue; // Uniform within the warp; no CTA barriers inside this loop.
        }
        for (int k = 0; k < n; ++k) {
            int pivot = piv[k];
            Z first = warp_rhs_value(x0, x1, x2, k);
            Z second = warp_rhs_value(x0, x1, x2, pivot);
            warp_rhs_set(x0, x1, x2, lane, k, second);
            warp_rhs_set(x0, x1, x2, lane, pivot, first);
        }
        for (int k = 0; k < n - 1; ++k) {
            Z value = warp_rhs_value(x0, x1, x2, k);
            if (lane > k && lane < n)
                x0 = sub(x0, mul(lu[lane + k * n], value));
            if (lane + 32 > k && lane + 32 < n)
                x1 = sub(x1, mul(lu[lane + 32 + k * n], value));
            if (lane + 64 > k && lane + 64 < n)
                x2 = sub(x2, mul(lu[lane + 64 + k * n], value));
        }
        for (int k = n - 1; k >= 0; --k) {
            Z local = k < 32 ? x0 : (k < 64 ? x1 : x2);
            Z divided = lane == (k & 31) ? safe_div(local, lu[k + k * n]) : z(0);
            Z value = z(__shfl_sync(0xffffffffu, divided.x, k & 31),
                        __shfl_sync(0xffffffffu, divided.y, k & 31));
            warp_rhs_set(x0, x1, x2, lane, k, value);
            if (lane < k)
                x0 = sub(x0, mul(lu[lane + k * n], value));
            if (lane + 32 < k)
                x1 = sub(x1, mul(lu[lane + 32 + k * n], value));
            if (lane + 64 < k)
                x2 = sub(x2, mul(lu[lane + 64 + k * n], value));
        }
        bad = !finite_z(x0) || !finite_z(x1) || !finite_z(x2);
        if (__any_sync(0xffffffffu, bad)) {
            if (!lane && report_errors) error(err, 205, chain, slice, col * n);
            numerical_bad = true;
            continue;
        }
        Z *target = out + size_t(col) * n;
        if (lane < n) target[lane] = x0;
        if (lane + 32 < n) target[lane + 32] = x1;
        if (lane + 64 < n) target[lane + 64] = x2;
    }
    // All warps finish before callers reuse either shared matrix.
    bool failed = __syncthreads_or(numerical_bad);
    if (failed) return false;
    return !report_errors || !block_failed(err);
}

// Generic fallback for matrices beyond the three register segments.
__device__ inline bool block_lu_solve(int n, int nrhs, const Z *lu, const int *piv, Z *x,
                                      DeviceError *err, int chain, int slice,
                                      bool report_errors = true) {
    if (n >= 17 && nrhs >= 8)
        return panel_solve(n, nrhs, lu, piv, x, err, chain, slice, report_errors);
    if (n <= 96)
        return block_warp_lu_solve(n, nrhs, lu, piv, x, x, err, chain, slice, report_errors);
    for (int k = 0; k < n; ++k) {
        int pivot = piv[k];
        if (pivot < k || pivot >= n || !finite_z(lu[k + k * n]) || absv(lu[k + k * n]) == 0.) {
            if (!threadIdx.x && report_errors)
                error(err, 204, chain, slice, k);
            return false;
        }
        for (int col = threadIdx.x; col < nrhs; col += blockDim.x) {
            Z value = x[k + col * n];
            x[k + col * n] = x[pivot + col * n];
            x[pivot + col * n] = value;
        }
        __syncthreads();
    }
    for (int k = 0; k < n; ++k) {
        int width = n - k - 1;
        for (int i = threadIdx.x; i < width * nrhs; i += blockDim.x) {
            int row = k + 1 + i % width, col = i / width;
            x[row + col * n] = sub(x[row + col * n], mul(lu[row + k * n], x[k + col * n]));
        }
        __syncthreads();
    }
    for (int k = n - 1; k >= 0; --k) {
        for (int col = threadIdx.x; col < nrhs; col += blockDim.x)
            x[k + col * n] = safe_div(x[k + col * n], lu[k + k * n]);
        __syncthreads();
        for (int i = threadIdx.x; i < k * nrhs; i += blockDim.x) {
            int row = i % k, col = i / k;
            x[row + col * n] = sub(x[row + col * n], mul(lu[row + k * n], x[k + col * n]));
        }
        __syncthreads();
    }
    bool invalid = false;
    for (int i = threadIdx.x; i < n * nrhs; i += blockDim.x)
        if (!finite_z(x[i])) {
            invalid = true;
            if (report_errors) error(err, 205, chain, slice, i);
        }
    return !__syncthreads_or(invalid);
}

template <bool Shared>
__global__ void lu_solve_kernel(int n, int nrhs, const Z *source, const int *piv, const Z *rhs,
                                Z *out, const double *active, DeviceError *err, int slice) {
    if (block_failed(err))
        return;
    extern __shared__ Z shared[];
    int chain = blockIdx.x;
    source += size_t(chain) * n * n;
    piv += size_t(chain) * n;
    rhs += size_t(chain) * n * nrhs;
    out += size_t(chain) * n * nrhs;
    bool enabled = !active || active[chain] > 0.;
    if (active && (!isfinite(active[chain]) || active[chain] < 0.)) {
        if (!threadIdx.x)
            error(err, 206, chain, slice, 0);
        return;
    }
    if (!enabled) {
        for (int i = threadIdx.x; i < n * nrhs; i += blockDim.x)
            out[i] = z(0);
        return;
    }
    if constexpr (Shared) {
        int *local_piv = reinterpret_cast<int *>(shared + n * n);
        for (int i = threadIdx.x; i < n * n; i += blockDim.x)
            shared[i] = source[i];
        for (int i = threadIdx.x; i < n; i += blockDim.x)
            local_piv[i] = piv[i];
        __syncthreads();
        if (n >= 17 && nrhs >= 8) {
            for (int idx = threadIdx.x; idx < n * nrhs; idx += blockDim.x) out[idx] = rhs[idx];
            __syncthreads();
            panel_solve(n, nrhs, shared, local_piv, out, err, chain, slice, true);
        } else block_warp_lu_solve(n, nrhs, shared, local_piv, rhs, out, err, chain, slice);
    } else {
        if (n <= 96 && (n < 17 || nrhs < 8)) {
            block_warp_lu_solve(n, nrhs, source, piv, rhs, out, err, chain, slice);
            return;
        }
        bool bad = false;
        for (int i = threadIdx.x; i < n * nrhs; i += blockDim.x) {
            out[i] = rhs[i];
            bad |= !finite_z(out[i]);
        }
        if (__syncthreads_or(bad)) {
            if (!threadIdx.x)
                error(err, 205, chain, slice, 0);
            return;
        }
        if (!block_lu_solve(n, nrhs, source, piv, out, err, chain, slice))
            return;
        for (int i = threadIdx.x; i < n * nrhs; i += blockDim.x)
            if (!finite_z(out[i]))
                error(err, 205, chain, slice, i);
    }
}
inline void lu_solve(Context &c, int n, int nrhs, int batch, const Z *lu, const int *piv,
                     const Z *rhs, Z *out, const double *active = nullptr, int slice = -1) {
    // Only LU and pivots consume dynamic shared memory in this entry point.
    size_t bytes = size_t(n) * n * sizeof(Z) + size_t(n) * sizeof(int);
    if (n <= 96 && shared_fits(c, lu_solve_kernel<true>, bytes))
        lu_solve_kernel<true>
            <<<batch, 256, bytes, c.stream>>>(n, nrhs, lu, piv, rhs, out, active, c.err, slice);
    else
        lu_solve_kernel<false>
            <<<batch, 256, 0, c.stream>>>(n, nrhs, lu, piv, rhs, out, active, c.err, slice);
    launch_check();
}
struct ExpmWorkspace {
    Z *matrices;
    int *scales;
    int *piv;
    int *singular;
    double *logabs;
};
inline size_t expm_workspace_bytes(int n, int batch) {
    return size_t(batch) *
               (10 * size_t(n) * n * sizeof(Z) + (n + 2) * sizeof(int) + sizeof(double)) +
           256;
}
inline ExpmWorkspace expm_workspace(void *p, int n, int batch) {
    auto q = reinterpret_cast<unsigned char *>(p);
    ExpmWorkspace w{};
    w.matrices = reinterpret_cast<Z *>(q);
    q += 10 * size_t(batch) * n * n * sizeof(Z);
    w.logabs = reinterpret_cast<double *>(q);
    q += size_t(batch) * sizeof(double);
    w.scales = reinterpret_cast<int *>(q);
    q += size_t(batch) * sizeof(int);
    w.singular = reinterpret_cast<int *>(q);
    q += size_t(batch) * sizeof(int);
    w.piv = reinterpret_cast<int *>(q);
    return w;
}
__device__ inline double block_one_norm(int n, const Z *input) {
    double local = 0.;
    int lane = threadIdx.x & 31;
    for (int col = threadIdx.x >> 5; col < n; col += blockDim.x >> 5) {
        double sum = 0.;
        for (int row = lane; row < n; row += 32) {
            Z value = input[row + col * n];
            sum = finite_z(value) ? __dadd_ru(sum, abs_upper(value)) : INFINITY;
        }
        sum = warp_reduce<false, true>(sum);
        if (!lane) local = fmax(local, sum);
    }
    return block_max(local);
}
__device__ inline int expm_pade_degree(double norm) {
    if (norm <= 1.495585217958292e-2) return 3;
    if (norm <= 2.539398330063230e-1) return 5;
    if (norm <= 9.504178996162932e-1) return 7;
    if (norm <= 2.097847961257068) return 9;
    return 13;
}
__device__ inline int expm_squarings(double norm) {
    constexpr double theta13 = 5.371920351148152;
    if (norm <= theta13) return 0;
    // Binary scaling is exact here (the result is normal). Avoid ceil(log2)
    // rounding across a threshold: the final comparison enforces the bound.
    int squarings = max(0, ilogb(norm) - 2);
    if (ldexp(norm, -squarings) > theta13) ++squarings;
    return squarings;
}
__device__ inline Z expm_scaled_entry(Z value, int shifts, DeviceError *err, int chain,
                                      int slice, int entry) {
    if (!shifts) return value;
    Z result = scale(value, ldexp(1., -shifts));
    if ((fabs(result.x) <= DBL_MIN && ldexp(result.x, shifts) != value.x) ||
        (fabs(result.y) <= DBL_MIN && ldexp(result.y, shifts) != value.y))
        error(err, 210, chain, slice, entry);
    return result;
}
__global__ void expm_scale_kernel(int n, const Z *input, Z *out, int *scales, DeviceError *err,
                                  int slice) {
    if (block_failed(err))
        return;
    int chain = blockIdx.x;
    input += size_t(chain) * n * n;
    out += size_t(chain) * n * n;
    double norm = block_one_norm(n, input);
    if (!isfinite(norm)) {
        if (!threadIdx.x)
            error(err, 210, chain, slice, 0);
        return;
    }
    int squarings = norm > 4.75 ? max(0, ilogb(norm) - 2) : 0;
    if (ldexp(norm, -squarings) > 4.75) ++squarings;
    if (!threadIdx.x)
        scales[chain] = squarings;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        out[i] = expm_scaled_entry(input[i], squarings, err, chain, slice, i);
}
inline void expm_mm(Context &c, int n, int batch, const Z *a, const Z *b, Z *output) {
    gemm(c, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, a, b, output, batch);
}
static __device__ __constant__ double taylor36_coeff[] = {
    0x1.e77526159f06cp+69, 0x1.e77526159f06cp+69, 0x1.e77526159f06cp+68, 0x1.44f8c40e6a048p+67,
    0x1.44f8c40e6a048p+65, 0x1.03fa3671ee6a0p+63, 0x1.5aa2f34293380p+60, 0x1.8c27f170a8400p+57,
    0x1.8c27f170a8400p+54, 0x1.60238147b2000p+51, 0x1.19b6010628000p+48, 0x1.99c2ea3780000p+44,
    0x1.112c9c2500000p+41, 0x1.5036e79000000p+37, 0x1.803ebf8000000p+33, 0x1.99dc880000000p+29,
    0x1.99dc880000000p+25, 0x1.81c0800000000p+21, 0x1.56e4000000000p+17, 0x1.20c0000000000p+13,
    0x1.ce00000000000p+8, 0x1.6000000000000p+4, 0x1.0000000000000p+0, 0x1.642c8590b2164p-5,
    0x1.dae6076b981dbp-10, 0x1.2fef60e8b3463p-14, 0x1.7612ed6d2b6a1p-19, 0x1.bb58cd8ade1efp-24,
    0x1.faaea1c346fecp-29, 0x1.178c7c8f0cafep-33, 0x1.2a2f73cbc9442p-38, 0x1.33cde2e2e0465p-43,
    0x1.33cde2e2e0465p-48, 0x1.2a7a12505d5b7p-53, 0x1.18eb5c87df652p-58, 0x1.00d7300732a5ap-63,
    0x1.c89b000ccbd12p-69};

__global__ void taylor_groups_kernel(int n, size_t count, Z *__restrict__ powers, Z *__restrict__ output) {
    size_t idx = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (idx >= count) return;
    int entry = idx % (n * n);
    double diag = entry % (n + 1) == 0 ? 1. : 0.;
    Z first = powers[idx], second = powers[count + idx], third = powers[2 * count + idx];
    Z fourth = powers[3 * count + idx], fifth = powers[4 * count + idx];
    #pragma unroll
    for (int group = 0; group < 6; ++group) {
        const double *coeff = taylor36_coeff + 6 * group;
        Z value = add(z(diag * coeff[0]), scale(first, coeff[1]));
        value = add(value, scale(second, coeff[2]));
        value = add(value, scale(third, coeff[3]));
        value = add(value, scale(fourth, coeff[4]));
        value = add(value, scale(fifth, coeff[5]));
        if (group == 5) value = add(value, scale(powers[5 * count + idx], coeff[6]));
        (group ? powers + (group - 1) * count : output)[idx] = value;
    }
}
__global__ void expm_square_kernel(int n, Z *out, Z *tmp, const int *scales, DeviceError *err,
                                   int slice) {
    if (block_failed(err))
        return;
    int chain = blockIdx.x;
    out += size_t(chain) * n * n;
    tmp += size_t(chain) * n * n;
    for (int idx = threadIdx.x; idx < n * n; idx += blockDim.x) {
        Z value = out[idx];
        out[idx] = z(__ddiv_rn(value.x, 0x1.e77526159f06cp+69),
                     __ddiv_rn(value.y, 0x1.e77526159f06cp+69));
    }
    __syncthreads();
    for (int step = 0; step < scales[chain]; ++step) {
        small_complex_mma(n, n, n, out, n, false, out, n, false, tmp, n);
        for (int i = threadIdx.x; i < n * n; i += blockDim.x)
            out[i] = tmp[i];
        __syncthreads();
    }
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        if (!finite_z(out[i]))
            error(err, 212, chain, slice, i);
}

// Fused products consume shared operands; no global intermediate is needed.
__device__ inline void block_matrix_product(int n, const Z *a, const Z *b, Z *out) {
    small_complex_mma(n, n, n, a, n, false, b, n, false, out, n);
}
__global__ __launch_bounds__(128) void expm_small_kernel(int n, int, const Z *input,
                                                            Z *output, ExpmWorkspace workspace,
                                                            DeviceError *err, int slice) {
    if (block_failed(err))
        return;
    extern __shared__ Z shared[];
    Z *left = shared;
    Z *right = left + n * n;
    Z *spare = left;
    int chain = blockIdx.x;
    size_t offset = size_t(chain) * n * n;
    input += offset;
    output += offset;
    Z *a = right + n * n;
    Z *a2 = left;
    Z *a4 = right;
    Z *a6 = a + n * n;
    Z *temporary = a6 + n * n;
    Z *extra = temporary + n * n;
    Z *odd = extra + n * n;
    int *piv = reinterpret_cast<int *>(odd + n * n);
    double norm = block_one_norm(n, input);
    if (!isfinite(norm)) {
        if (!threadIdx.x)
            error(err, 210, chain, slice, 0);
        return;
    }
    int degree = expm_pade_degree(norm), squarings = expm_squarings(norm);
    if (!threadIdx.x) workspace.scales[chain] = squarings;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        a[i] = expm_scaled_entry(input[i], squarings, err, chain, slice, i);
    __syncthreads();
    block_matrix_product(n, a, a, a2);
    if (degree >= 5) block_matrix_product(n, a2, a2, a4);
    if (degree >= 7) block_matrix_product(n, a4, a2, a6);
    if (degree == 9) block_matrix_product(n, a4, a4, extra);
    if (degree < 13) {
        for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
            double diagonal = i % n == i / n ? 1. : 0.;
            Z odd_poly, even;
            if (degree == 3) {
                odd_poly = add(a2[i], z(60. * diagonal));
                even = add(scale(a2[i], 12.), z(120. * diagonal));
            } else if (degree == 5) {
                odd_poly = add(add(a4[i], scale(a2[i], 420.)), z(15120. * diagonal));
                even = add(add(scale(a4[i], 30.), scale(a2[i], 3360.)),
                           z(30240. * diagonal));
            } else if (degree == 7) {
                odd_poly = add(add(add(a6[i], scale(a4[i], 1512.)),
                                   scale(a2[i], 277200.)), z(8648640. * diagonal));
                even = add(add(add(scale(a6[i], 56.), scale(a4[i], 25200.)),
                               scale(a2[i], 1995840.)), z(17297280. * diagonal));
            } else {
                Z a8 = extra[i];
                odd_poly = add(add(add(add(a8, scale(a6[i], 3960.)),
                                       scale(a4[i], 2162160.)), scale(a2[i], 302702400.)),
                               z(8821612800. * diagonal));
                even = add(add(add(add(scale(a8, 90.), scale(a6[i], 110880.)),
                                   scale(a4[i], 30270240.)), scale(a2[i], 2075673600.)),
                           z(17643225600. * diagonal));
            }
            temporary[i] = odd_poly;
            extra[i] = even;
        }
        __syncthreads();
        block_matrix_product(n, a, temporary, odd);
        for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
            left[i] = sub(extra[i], odd[i]);
            right[i] = add(extra[i], odd[i]);
        }
    } else {
        for (int i = threadIdx.x; i < n * n; i += blockDim.x)
            temporary[i] = add(add(a6[i], scale(a4[i], 16380.)), scale(a2[i], 40840800.));
        __syncthreads();
        block_matrix_product(n, a6, temporary, extra);
        for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
            double diagonal = i % n == i / n ? 1. : 0.;
            temporary[i] =
                add(add(add(add(extra[i], scale(a6[i], 33522128640.)), scale(a4[i], 10559470521600.)),
                        scale(a2[i], 1187353796428800.)),
                    z(diagonal * 32382376266240000.));
        }
        __syncthreads();
        block_matrix_product(n, a, temporary, odd);
        for (int i = threadIdx.x; i < n * n; i += blockDim.x)
            temporary[i] =
                add(add(scale(a6[i], 182.), scale(a4[i], 960960.)), scale(a2[i], 1323241920.));
        __syncthreads();
        block_matrix_product(n, a6, temporary, extra);
        for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
            double diagonal = i % n == i / n ? 1. : 0.;
            Z even =
                add(add(add(add(extra[i], scale(a6[i], 670442572800.)), scale(a4[i], 129060195264000.)),
                        scale(a2[i], 7771770303897600.)),
                    z(diagonal * 64764752532480000.));
            left[i] = sub(even, odd[i]);
            right[i] = add(even, odd[i]);
        }
    }
    __syncthreads();
    double logabs;
    if (!block_lu(n, left, piv, logabs, err, chain, slice)) {
        if (!threadIdx.x)
            error(err, 213, chain, slice, 0);
        return;
    }
    if (!block_lu_solve(n, n, left, piv, right, err, chain, slice))
        return;
    for (int step = 0; step < squarings; ++step) {
        block_matrix_product(n, right, right, spare);
        Z *swap = right;
        right = spare;
        spare = swap;
    }
    for (int i = threadIdx.x; i < n * n; i += blockDim.x) {
        output[i] = right[i];
        if (!finite_z(right[i]))
            error(err, 212, chain, slice, i);
    }
}
inline void expm(Context &c, int n, int batch, const Z *input, Z *output, ExpmWorkspace w,
                 int slice = -1) {
    size_t count = size_t(batch) * n * n;
    Z *a = w.matrices;
    Z *a2 = a + count, *a3 = a2 + count, *a4 = a3 + count, *a5 = a4 + count, *a6 = a5 + count;
    int blocks = int((count + 255) / 256);
    size_t small_bytes = 7 * size_t(n) * n * sizeof(Z) + size_t(n) * sizeof(int);
    if (fused_exponential(n) && shared_fits(c, expm_small_kernel, small_bytes)) {
        expm_small_kernel<<<batch, 128, small_bytes, c.stream>>>(n, batch, input, output, w, c.err,
                                                                 slice);
        launch_check();
        return;
    }
    expm_scale_kernel<<<batch, 128, 0, c.stream>>>(n, input, a, w.scales, c.err, slice);
    launch_check();
    expm_mm(c, n, batch, a, a, a2);
    expm_mm(c, n, batch, a2, a, a3);
    expm_mm(c, n, batch, a2, a2, a4);
    expm_mm(c, n, batch, a2, a3, a5);
    expm_mm(c, n, batch, a3, a3, a6);
    taylor_groups_kernel<<<blocks, 256, 0, c.stream>>>(n, count, a, output);
    launch_check();
    const Z *acc = a5;
    for (int group = 4; group >= 0; --group) {
        Z *next = group ? a + (group - 1) * count : output;
        gemm(c, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, a6, acc, next, batch, 1., 1.);
        acc = next;
    }
    expm_square_kernel<<<batch, 256, 0, c.stream>>>(n, output, a, w.scales, c.err, slice);
    launch_check();
}
inline void expm(Context &c, int n, int batch, const Z *in, Z *out, void *workspace,
                 int slice = -1) {
    expm(c, n, batch, in, out, expm_workspace(workspace, n, batch), slice);
}
} // namespace dqcuda
