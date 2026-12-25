#pragma once
#include "cuda_common.cuh"

namespace dqcuda {
// All matrices are packed column major. Pivot indices are zero based.
__device__ inline Z safe_div(Z a, Z b) { return cuCdiv(a, b); }
__device__ inline void panel_update(int ld, int rows, int cols, int depth,
                                    const Z *left, const Z *right, Z *target) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    int lane = threadIdx.x & 31, group = lane >> 2, member = lane & 3;
    int tiles = (rows + 7) / 8;
    for (int tile = threadIdx.x >> 5; tile < tiles * ((cols + 7) / 8); tile += blockDim.x >> 5) {
        int row = 8 * (tile % tiles) + group, base = 8 * (tile / tiles);
        int col = base + 2 * member;
        Z low = row < rows && col < cols ? target[row + col * ld] : z(0);
        Z high = row < rows && col + 1 < cols ? target[row + (col + 1) * ld] : z(0);
        for (int start = 0; start < depth; start += 4) {
            int inner = start + member;
            Z av = row < rows && inner < depth ? left[row + inner * ld] : z(0);
            Z bv = base + group < cols && inner < depth ? right[inner + (base + group) * ld] : z(0);
            mma_884(-av.x, bv.x, low.x, high.x);
            mma_884(av.y, bv.y, low.x, high.x);
            mma_884(-av.x, bv.y, low.y, high.y);
            mma_884(-av.y, bv.x, low.y, high.y);
        }
        if (row < rows && col < cols) target[row + col * ld] = low;
        if (row < rows && col + 1 < cols) target[row + (col + 1) * ld] = high;
    }
#else
    for (int idx = threadIdx.x; idx < rows * cols; idx += blockDim.x) {
        int row = idx % rows, col = idx / rows;
        Z acc = target[row + col * ld];
        for (int inner = 0; inner < depth; ++inner)
            acc = sub(acc, mul(left[row + inner * ld], right[inner + col * ld]));
        target[row + col * ld] = acc;
    }
#endif
    __syncthreads();
}

template<bool Upper>
__device__ inline void panel_triangular(int ld, int width, int cols, const Z *diag, Z *rhs) {
    for (int col = threadIdx.x; col < cols; col += blockDim.x) {
        Z *column = rhs + col * ld;
        for (int step = 0; step < width; ++step) {
            int row = Upper ? width - 1 - step : step;
            Z value = column[row];
            for (int prev = 0; prev < step; ++prev) {
                int inner = Upper ? width - 1 - prev : prev;
                value = sub(value, mul(diag[row + inner * ld], column[inner]));
            }
            column[row] = Upper ? cuCdiv(value, diag[row + row * ld]) : value;
        }
    }
    __syncthreads();
}

// A warp selects each pivot; the whole CTA applies it. Ties choose the first row.
__device__ inline bool block_lu(int n, Z *a, int *piv, double &logabs, DeviceError *err, int chain,
                                int slice, bool report_errors = true) {
    __shared__ double pivot_magnitude;
    __shared__ double factor_logabs;
    __shared__ double pivot_logs[64];
    __shared__ Z pivot_value, displaced_value;
    __shared__ int pivot_row;
    logabs = 0.;
    if (!threadIdx.x) factor_logabs = 0.;
    for (int k = threadIdx.x; k < n; k += blockDim.x)
        piv[k] = k;
    __syncthreads();
    for (int k = 0; k < n; ++k) {
        // Only one warp searches the pivot column. Reduce (magnitude,row)
        // together so ties retain the first row without a second CTA reduction.
        if (threadIdx.x < 32) {
            int lane = threadIdx.x, candidate = n;
            double best = 0.;
            for (int row = k + lane; row < n; row += 32) {
                Z value = a[row + k * n];
                double magnitude = finite_z(value) ? absv(value) : INFINITY;
                if (magnitude > best || (magnitude == best && row < candidate)) {
                    best = magnitude;
                    candidate = row;
                }
            }
            for (int step = 16; step; step /= 2) {
                double other = __shfl_down_sync(0xffffffffu, best, step);
                int row = __shfl_down_sync(0xffffffffu, candidate, step);
                if (lane + step < 32 &&
                    (other > best || (other == best && row < candidate))) {
                    best = other;
                    candidate = row;
                }
            }
            if (!lane) {
                pivot_magnitude = best;
                pivot_row = candidate;
                pivot_value = a[candidate + k*n];
                displaced_value = a[k + k*n];
            }
        }
        __syncthreads();
        double best = pivot_magnitude;
        if (!isfinite(best)) {
            if (!threadIdx.x && report_errors)
                error(err, 201, chain, slice, k);
            return false;
        }
        if (best == 0.)
            return false;
        int pivot = pivot_row;
        if (!threadIdx.x) {
            piv[k] = pivot;
            if (n <= 64) pivot_logs[k] = best;
            else factor_logabs += log(best);
        }
        for (int col = threadIdx.x; col < n; col += blockDim.x) {
            if (col == k || pivot == k) continue;
            Z value = a[k + col * n];
            a[k + col * n] = a[pivot + col * n];
            a[pivot + col * n] = value;
        }
        if (!threadIdx.x) a[k + k*n] = pivot_value;
        for (int row = k + 1 + threadIdx.x; row < n; row += blockDim.x) {
            Z value = row == pivot ? displaced_value : a[row + k*n];
            a[row + k*n] = safe_div(value, pivot_value);
        }
        __syncthreads();
        int width = n - k - 1;
        int panel_end = n >= 17 ? min(n, (k / 8 + 1) * 8) : n;
        for (int i = threadIdx.x; i < width * (panel_end - k - 1); i += blockDim.x) {
            int row = k + 1 + i % width, col = k + 1 + i / width;
            a[row + col * n] = sub(a[row + col * n], mul(a[row + k * n], a[k + col * n]));
        }
        __syncthreads();
        if (panel_end == k + 1 && panel_end < n) {
            int start = panel_end - 8;
            panel_triangular<false>(n, 8, n - panel_end, a + start * n + start, a + panel_end * n + start);
            panel_update(n, n - panel_end, n - panel_end, 8, a + start * n + panel_end,
                         a + panel_end * n + start, a + panel_end * n + panel_end);
        }
    }
    bool invalid = false;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        if (!finite_z(a[i])) {
            invalid = true;
            if (report_errors) error(err, 203, chain, slice, i);
        }
    if (__syncthreads_or(invalid)) return false;
    if (n <= 64) {
        for (int col = threadIdx.x; col < n; col += blockDim.x)
            pivot_logs[col] = log(pivot_logs[col]);
        __syncthreads();
        if (!threadIdx.x)
            for (int col = 0; col < n; ++col) factor_logabs += pivot_logs[col];
        __syncthreads();
    }
    logabs = factor_logabs;
    return true;
}

__device__ inline bool small_warp_factor(int n, Z *lu, int *piv, double &logabs) {
    constexpr unsigned mask = 0xffffffffu;
    int lane = threadIdx.x;
    double magnitude = 1.;
    if (lane < n) piv[lane] = lane;
    __syncwarp();
    for (int col = 0; col < n; ++col) {
        double best = -1.;
        int winner = lane;
        if (lane >= col && lane < n) {
            Z value = lu[lane + col*n];
            best = finite_z(value) ? absv(value) : INFINITY;
        }
        for (int step = 8; step; step /= 2) {
            double other = __shfl_down_sync(mask, best, step);
            int candidate = __shfl_down_sync(mask, winner, step);
            if (other > best || (other == best && candidate < winner)) {
                best = other;
                winner = candidate;
            }
        }
        best = __shfl_sync(mask, best, 0);
        int pivot = __shfl_sync(mask, winner, 0);
        if (!(best > 0.) || !isfinite(best)) return false;
        if (lane == col) {
            piv[col] = pivot;
            magnitude = best;
        }
        if (lane < n && col != pivot) {
            Z saved = lu[col + lane*n];
            lu[col + lane*n] = lu[pivot + lane*n];
            lu[pivot + lane*n] = saved;
        }
        __syncwarp();
        if (lane > col && lane < n)
            lu[lane + col*n] = safe_div(lu[lane + col*n], lu[col + col*n]);
        __syncwarp();
        int row = lane & 15;
        if (row > col && row < n) {
            Z factor = lu[row + col*n];
            for (int dst = col + 1 + (lane >> 4); dst < n; dst += 2)
                lu[row + dst*n] = sub(lu[row + dst*n], mul(factor, lu[col + dst*n]));
        }
        __syncwarp();
    }
    double logpivot = log(magnitude);
    logabs = 0.;
    for (int col = 0; col < n; ++col) logabs += __shfl_sync(mask, logpivot, col);
    bool bad = !isfinite(logabs);
    for (int idx = lane; idx < n*n; idx += 32) bad |= !finite_z(lu[idx]);
    return !__any_sync(mask, bad);
}

enum class Triangle { Full, Upper, UnitLower };

template<Triangle Kind>
__device__ __forceinline__ Z triangle_entry(const Z *base, int ld, int row, int col) {
    if constexpr (Kind == Triangle::Upper) {
        if (row > col) return z(0.);
    } else if constexpr (Kind == Triangle::UnitLower) {
        if (row <= col) return z(row == col ? 1. : 0.);
    }
    return base[row + ld * col];
}

template<Triangle Left, Triangle Right, bool Negate = false>
__device__ inline void inverse_tile(int ld, int rows, int cols, int depth, int row0, int col0,
                                    const Z *left, const Z *right, Z *dest) {
    int lane = threadIdx.x & 31;
    int row = row0 + (lane >> 2), col = col0 + (lane >> 2);
    int start = 0, end = depth;
    if constexpr (Left == Triangle::Upper) start = row0;
    if constexpr (Right == Triangle::UnitLower) start = max(start, col0);
    if constexpr (Left == Triangle::UnitLower) end = min(end, row0 + 8);
    if constexpr (Right == Triangle::Upper) end = min(end, col0 + 8);
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    Z low = z(0.), high = z(0.);
    for (int inner0 = start; inner0 < end; inner0 += 4) {
        int inner = inner0 + (lane & 3);
        Z av = row < rows && inner < end ? triangle_entry<Left>(left, ld, row, inner) : z(0.);
        Z bv = col < cols && inner < end ? triangle_entry<Right>(right, ld, inner, col) : z(0.);
        mma_884(av.x, bv.x, low.x, high.x);
        mma_884(-av.y, bv.y, low.x, high.x);
        mma_884(av.x, bv.y, low.y, high.y);
        mma_884(av.y, bv.x, low.y, high.y);
    }
    col = col0 + 2 * (lane & 3);
    if (row < rows && col < cols) dest[row + col * ld] = Negate ? scale(low, -1.) : low;
    if (row < rows && col+1 < cols) dest[row + (col+1) * ld] = Negate ? scale(high, -1.) : high;
#else
    for (int entry = lane; entry < 64; entry += 32) {
        row = row0 + entry % 8;
        col = col0 + entry / 8;
        if (row >= rows || col >= cols) continue;
        Z acc = z(0.);
        for (int inner = start; inner < end; ++inner)
            acc = add(acc, mul(triangle_entry<Left>(left, ld, row, inner),
                               triangle_entry<Right>(right, ld, inner, col)));
        dest[row + ld * col] = Negate ? scale(acc, -1.) : acc;
    }
#endif
}

template<bool Finish>
__device__ inline void inverse_merge(int n, int span, Z *packed, Z *temp) {
    int side = span / 8, pair_tiles = 2 * side * side;
    int pairs = (n + span - 1) / (2 * span);
    for (int tile = threadIdx.x >> 5; tile < pairs * pair_tiles; tile += blockDim.x >> 5) {
        int first = tile / pair_tiles * 2 * span, split = first + span;
        int tail = min(n - split, span);
        int row0 = 8 * (tile % side), col0 = 8 * ((tile / side) % side);
        bool upper = ((tile / (side * side)) & 1) == 0;
        int head = upper ? first : split, foot = upper ? split : first;
        int rows = upper ? span : tail, cols = upper ? tail : span;
        if (row0 >= rows || col0 >= cols) continue;
        int cross = head + n * foot;
        if constexpr (Finish) {
            const Z *diag = packed + head * (n + 1);
            if (upper) inverse_tile<Triangle::Upper, Triangle::Full, true>(
                n, rows, cols, rows, row0, col0, diag, temp + cross, packed + cross);
            else inverse_tile<Triangle::UnitLower, Triangle::Full, true>(
                n, rows, cols, rows, row0, col0, diag, temp + cross, packed + cross);
        } else {
            const Z *diag = packed + foot * (n + 1);
            if (upper) inverse_tile<Triangle::Full, Triangle::Upper>(
                n, rows, cols, cols, row0, col0, packed + cross, diag, temp + cross);
            else inverse_tile<Triangle::Full, Triangle::UnitLower>(
                n, rows, cols, cols, row0, col0, packed + cross, diag, temp + cross);
        }
    }
    __syncthreads();
}

__device__ inline bool packed_lu_inverse(int n, Z *packed, const int *piv, Z *temp, Z *out) {
    __shared__ int destinations[64];
    if (n < 1 || n > 64) return false;
    __syncthreads();
    for (int col = threadIdx.x; col < n; col += blockDim.x)
        packed[col*(n+1)] = safe_div(z(1.), packed[col*(n+1)]);
    __syncthreads();
    for (int col = threadIdx.x; col < n; col += blockDim.x) {
        int first = col & ~7, end = min(n, first + 8);
        for (int row = col; row >= first; --row) {
            Z value = z(row == col ? 1. : 0.);
            for (int inner = row+1; inner <= col; ++inner)
                value = sub(value, mul(packed[row + inner*n], temp[inner + col*n]));
            temp[row + col*n] = row == col ? packed[row*(n+1)] : mul(value, packed[row*(n+1)]);
        }
        for (int row = col+1; row < end; ++row) {
            Z value = scale(packed[row + col*n], -1.);
            for (int inner = col+1; inner < row; ++inner)
                value = sub(value, mul(packed[row + inner*n], temp[inner + col*n]));
            temp[row + col*n] = value;
        }
    }
    __syncthreads();
    for (int idx = threadIdx.x; idx < 8*n; idx += blockDim.x) {
        int col = idx / 8, row = (col & ~7) + idx % 8;
        if (row < n) packed[row + col*n] = temp[row + col*n];
    }
    __syncthreads();
    for (int span = 8; span < n; span *= 2) {
        inverse_merge<false>(n, span, packed, temp);
        inverse_merge<true>(n, span, packed, temp);
    }
    int side = (n + 7) / 8;
    for (int tile = threadIdx.x >> 5; tile < side * side; tile += blockDim.x >> 5)
        inverse_tile<Triangle::Upper, Triangle::UnitLower>(
            n, n, n, n, 8*(tile % side), 8*(tile / side), packed, packed, temp);
    __syncthreads();
    for (int col = threadIdx.x; col < n; col += blockDim.x) {
        int dst = col;
        for (int step = n-1; step >= 0; --step) {
            int pivot = piv[step];
            dst = dst == step ? pivot : (dst == pivot ? step : dst);
        }
        destinations[col] = dst;
    }
    __syncthreads();
    bool bad = false;
    for (int idx = threadIdx.x; idx < n*n; idx += blockDim.x) {
        int col = idx / n;
        Z value = temp[idx];
        out[destinations[col]*n + idx % n] = value;
        bad |= !finite_z(value);
    }
    return !__syncthreads_or(bad);
}

__device__ inline bool panel_solve(int n, int nrhs, const Z *lu, const int *piv, Z *rhs,
                                   DeviceError *err, int chain, int slice, bool report) {
    bool bad = false;
    for (int row = threadIdx.x; row < n; row += blockDim.x) {
        Z diag = lu[row + row * n];
        bad |= piv[row] < row || piv[row] >= n || !finite_z(diag) || (diag.x == 0. && diag.y == 0.);
    }
    if (__syncthreads_or(bad)) {
        if (report && !threadIdx.x) error(err, 204, chain, slice, 0);
        return false;
    }
    for (int col = threadIdx.x; col < nrhs; col += blockDim.x) {
        Z *column = rhs + col * n;
        for (int row = 0; row < n; ++row) {
            int pivot = piv[row];
            Z saved = column[row]; column[row] = column[pivot]; column[pivot] = saved;
        }
    }
    __syncthreads();
    for (int start = 0; start < n; start += 8) {
        int end = min(n, start + 8);
        panel_triangular<false>(n, end - start, nrhs, lu + start * n + start, rhs + start);
        if (end < n) panel_update(n, n - end, nrhs, end - start, lu + start * n + end, rhs + start, rhs + end);
    }
    for (int start = ((n - 1) / 8) * 8; start >= 0; start -= 8) {
        int width = min(8, n - start);
        panel_triangular<true>(n, width, nrhs, lu + start * n + start, rhs + start);
        if (start) panel_update(n, start, nrhs, width, lu + start * n, rhs + start, rhs);
    }
    for (int idx = threadIdx.x; idx < n * nrhs; idx += blockDim.x) bad |= !finite_z(rhs[idx]);
    if (__syncthreads_or(bad)) {
        if (report && !threadIdx.x) error(err, 205, chain, slice, 0);
        return false;
    }
    return true;
}
}
