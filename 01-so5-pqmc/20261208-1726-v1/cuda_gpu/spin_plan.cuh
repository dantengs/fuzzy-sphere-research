#pragma once
#include "scaled.cuh"

namespace dqcuda {
// Layouts are independent of channel order. The same workspace can be
// prepared for another hole or allocated separately for multiple time pairs.
struct ExclusionDP {
    int d, rank;
    Scaled *singular, *lambda, *all, *single, *pairwise, *scratch;

    ExclusionDP(Arena& arena, int dimension, int batch, int degree, bool exclusions)
        : d(dimension), rank(degree) {
        size_t columns = degree ? product(batch, d) : 0;
        singular = arena.take<Scaled>(columns);
        lambda = arena.take<Scaled>(columns);
        all = arena.take<Scaled>(degree ? product(batch, rank + 1) : 0);
        size_t rows = exclusions ? product(columns, rank + 1) : 0;
        single = arena.take<Scaled>(rows);
        pairwise = arena.take<Scaled>(product(rows, d));
        scratch = arena.take<Scaled>(product(rows, 3));
    }
    __device__ Scaled one(int batch, int i, int k) const {
        return single[(size_t(batch)*d + i)*(rank + 1) + k];
    }
    __device__ Scaled two(int batch, int i, int j, int k) const {
        // Only the strict upper triangle contains pair coefficients.
        if (i > j) { int tmp = i; i = j; j = tmp; }
        return pairwise[((size_t(batch)*d + i)*d + j)*(rank + 1) + k];
    }
};

struct SpinSVD {
    int d, batch;
    bool vectors, exclusions;
    Z *u, *v, *weighted, *temporary, *left, *right;
    ScaledComplex* partial;
    ExclusionDP polynomial;

    SpinSVD(Arena& arena, int dimension, int chains, int rank, bool insertions,
            bool full_basis = false)
        : d(dimension), batch(chains), vectors(insertions || full_basis), exclusions(insertions),
          polynomial(arena, dimension, chains, rank, insertions) {
        size_t columns = rank ? product(chains, d) : 0;
        size_t square = product(columns, d);
        u = arena.take<Z>(square);
        v = arena.take<Z>(vectors ? square : 0);
        size_t full = insertions ? square : 0;
        weighted = arena.take<Z>(full);
        temporary = arena.take<Z>(full);
        left = arena.take<Z>(full);
        right = arena.take<Z>(full);
        partial = arena.take<ScaledComplex>(insertions ? columns : 0);
    }
};

__device__ inline double spin_warp_sum(double x) {
    return __shfl_sync(0xffffffffu, warp_reduce<false>(x), 0);
}

// Each independent Jacobi pair belongs to one warp. Unit columns and separate
// binary-scaled lengths preserve, e.g., two columns of size 1e+250 and 1e-250.
__device__ inline Scaled spin_unit_column(Z* x, int d) {
    const int lane = threadIdx.x & 31;
    double peak = 0.;
    for (int i = lane; i < d; i += 32) {
        Z a = x[i];
        peak = finite_z(a) ? fmax(peak, fmax(fabs(a.x), fabs(a.y))) : INFINITY;
    }
    peak = __shfl_sync(0xffffffffu, warp_reduce<true>(peak), 0);
    if (peak == 0. || !isfinite(peak)) return Scaled::normalized(peak);
    double sum = 0.;
    for (int i = lane; i < d; i += 32) {
        Z a = x[i];
        double re = a.x / peak, im = a.y / peak;
        sum += re*re + im*im;
    }
    double length = sqrt(spin_warp_sum(sum));
    for (int i = lane; i < d; i += 32) {
        Z a = x[i];
        x[i] = z((a.x / peak) / length, (a.y / peak) / length);
    }
    return Scaled::normalized(peak) * Scaled::normalized(length);
}

__device__ inline bool spin_smaller(Scaled a, Scaled b) {
    return b.m && (!a.m || a.e < b.e || (a.e == b.e && a.m < b.m));
}

__device__ inline bool spin_rotation(int d, Z* u, Z* v, Scaled* sigma, int p, int q) {
    Scaled a = sigma[p], b = sigma[q];
    if (!a.m || !b.m) return false;
    if (spin_smaller(a, b)) {
        int i = p; p = q; q = i;
        a = sigma[p]; b = sigma[q];
    }
    const int lane = threadIdx.x & 31;
    Z* x = u + size_t(p)*d;
    Z* y = u + size_t(q)*d;
    Z dot = z(0.);
    for (int i = lane; i < d; i += 32)
        dot = add(dot, mul(conjz(x[i]), y[i]));
    dot = z(spin_warp_sum(dot.x), spin_warp_sum(dot.y));
    double corr = absv(dot);
    if (corr <= 4.*DBL_EPSILON) return false;

    const double ratio = (a.e - b.e > 1076) ? 0. : ldexp(b.m / a.m, int(b.e - a.e));
    // t/r stays finite when the actual rotation angle underflows. It is
    // the correction to the unit small column, so must be retained.
    double gap = (1. - ratio)*(1. + ratio);
    double relative_t = (2.*corr) / (gap + hypot(gap, 2.*corr*ratio));
    double t = relative_t * ratio;
    double cosine = 1. / sqrt(1. + t*t);
    Z phase = z(dot.x / corr, dot.y / corr);
    Z sx = scale(conjz(phase), t * ratio), sy = scale(phase, relative_t);
    for (int i = lane; i < d; i += 32) {
        Z old_x = x[i], old_y = y[i];
        x[i] = add(old_x, mul(sx, old_y));
        y[i] = sub(old_y, mul(sy, old_x));
    }
    if (v) {
        Z* vp = v + size_t(p)*d;
        Z* vq = v + size_t(q)*d;
        Z s = scale(phase, cosine*t);
        for (int i = lane; i < d; i += 32) {
            Z xp = vp[i], xq = vq[i];
            vp[i] = add(scale(xp, cosine), mul(conjz(s), xq));
            vq[i] = sub(scale(xq, cosine), mul(s, xp));
        }
    }
    Scaled co = Scaled::normalized(cosine);
    Scaled new_a = a * co * spin_unit_column(x, d);
    Scaled new_b = b * co * spin_unit_column(y, d);
    // The reference SVD returns binary64 singular values. Exactly dependent
    // input columns can leave a roundoff residual parallel to a surviving
    // column on every sweep. Once that length rounds to binary64 zero its
    // unit direction has no singular vector to rotate. This absolute IEEE
    // endpoint preserves every representable small value independently of a.
    if (new_b.e <= -1074 && new_b.value() == 0.) new_b = {};
    if (!lane) { sigma[p] = new_a; sigma[q] = new_b; }
    return true;
}

__global__ void spin_jacobi_kernel(SpinSVD w, const Z* hole, DeviceError* err) {
    if (block_failed(err)) return;
    const int d = w.d, chain = blockIdx.x, lane = threadIdx.x & 31;
    const int warp = threadIdx.x / 32, warps = blockDim.x / 32;
    size_t offset = size_t(chain)*d*d;
    Z* u = w.u + offset;
    Z* v = w.vectors ? w.v + offset : nullptr;
    Scaled* sigma = w.polynomial.singular + size_t(chain)*d;
    for (int i = threadIdx.x; i < d*d; i += blockDim.x) {
        u[i] = hole[offset + i];
        if (v) v[i] = z(double(i % d == i / d));
    }
    __syncthreads();
    bool bad = false;
    for (int i = warp; i < d; i += warps) {
        Scaled s = spin_unit_column(u + size_t(i)*d, d);
        if (!lane) sigma[i] = s;
        bad |= !isfinite(s.m);
    }
    if (__syncthreads_or(bad)) {
        if (!threadIdx.x) error(err, 407, chain, -1, 0);
        return;
    }
    // The round-robin schedule covers every distinct pair once per sweep.
    // d=2N is even. Only disjoint column pairs run between block barriers.
    for (int sweep = 0; sweep < 96; ++sweep) {
        bool rotated = false;
        for (int round = 0; round < d-1; ++round) {
            for (int k = warp; k < d/2; k += warps) {
                int p = k ? (round + k) % (d-1) : d-1;
                int q = (round + d-1 - k) % (d-1);
                rotated |= spin_rotation(d, u, v, sigma, p, q);
            }
            __syncthreads();
        }
        if (!__syncthreads_or(rotated)) return;
    }
    if (!threadIdx.x) error(err, 420, chain, -1, d);
}

// Re-evaluate well-resolved lengths against the original hole. Accumulating
// a column norm through thousands of rounded rotations can bias a high-degree
// product even when the singular vectors have already converged. The
// Rayleigh norm ||H^H u||/||u|| removes that drift. Tiny singular values keep
// their relative-accuracy Jacobi estimate: a projection onto u perturbed by
// epsilon can otherwise admit O(epsilon * ||H||) from the large subspace.
__global__ void spin_rayleigh_kernel(SpinSVD w, const Z* hole, DeviceError* err) {
    if (block_failed(err)) return;
    int d = w.d, b = blockIdx.x, col = blockIdx.y;
    size_t index = size_t(b)*d + col;
    size_t offset = size_t(b)*d*d;
    const Scaled* sigma = w.polynomial.singular + size_t(b)*d;
    Scaled s = sigma[col];
    if (!threadIdx.x) w.polynomial.lambda[index] = s;
    if (w.vectors) {
        Z* v = w.v + index*d;
        double vv = 0.;
        for (int j = threadIdx.x; j < d; j += blockDim.x)
            vv += v[j].x*v[j].x + v[j].y*v[j].y;
        double norm = sqrt(block_sum(vv));
        if (!(norm > 0.) || !isfinite(norm)) {
            if (!threadIdx.x) error(err,421,b,-1,col);
            return;
        }
        for (int j = threadIdx.x; j < d; j += blockDim.x) v[j] = scale(v[j],1./norm);
    }
    if (!s.m) return;
    double exponent = -INFINITY;
    for (int j = threadIdx.x; j < d; j += blockDim.x)
        if (sigma[j].m) exponent = fmax(exponent, double(sigma[j].e));
    int e = int(block_max(exponent));
    if (s.e < e-20) return;
    const Z* u = w.u + index*d;
    double uu = 0., hh = 0.;
    for (int j = threadIdx.x; j < d; j += blockDim.x) {
        uu += u[j].x*u[j].x + u[j].y*u[j].y;
        Z dot = z(0.);
        const Z* h = hole + offset + size_t(j)*d;
        for (int r = 0; r < d; ++r) {
            double re = ldexp(h[r].x,-e), im = ldexp(h[r].y,-e);
            dot.x = fma(re,u[r].x,fma(im,u[r].y,dot.x));
            dot.y = fma(re,u[r].y,fma(-im,u[r].x,dot.y));
        }
        hh += dot.x*dot.x + dot.y*dot.y;
    }
    double norm_h = block_sum(hh);
    double norm_u = block_sum(uu);
    if (!threadIdx.x) {
        double length = sqrt(norm_h/norm_u);
        if (!(length > 0.) || !isfinite(length)) error(err,421,b,-1,col);
        else w.polynomial.lambda[index] = Scaled::normalized(length,e);
    }
}

// Keep singular vectors paired with descending singular values. Complete
// any exactly null left columns so a third time pair can use the full basis.
__global__ void spin_basis_kernel(SpinSVD w, DeviceError* err) {
    if (block_failed(err)) return;
    int chain = blockIdx.x, d = w.d;
    size_t offset = size_t(chain)*d*d;
    Z* u = w.u + offset;
    Z* v = w.vectors ? w.v + offset : nullptr;
    Scaled* s = w.polynomial.singular + size_t(chain)*d;
    for (int i = threadIdx.x; i < d; i += blockDim.x)
        s[i] = w.polynomial.lambda[size_t(chain)*d+i];
    __syncthreads();
    __shared__ int selected;
    for (int i = 0; i < d; ++i) {
        if (!threadIdx.x) {
            int best = i;
            for (int j = i+1; j < d; ++j) if (spin_smaller(s[best], s[j])) best = j;
            selected = best;
            Scaled tmp = s[i]; s[i] = s[best]; s[best] = tmp;
        }
        __syncthreads();
        int best = selected;
        if (best != i) {
            for (int r = threadIdx.x; r < d; r += blockDim.x) {
                size_t a = size_t(i)*d+r, b = size_t(best)*d+r;
                Z tmp = u[a]; u[a] = u[b]; u[b] = tmp;
                if (v) { tmp = v[a]; v[a] = v[b]; v[b] = tmp; }
            }
        }
        __syncthreads();
        if (!s[i].m && v) {
            // Pivot on the coordinate with the largest remaining projection.
            double peak = -1.;
            int pivot = d;
            for (int r = threadIdx.x; r < d; r += blockDim.x) {
                double used = 0.;
                for (int j = 0; j < i; ++j) {
                    Z a = u[r + size_t(j)*d];
                    used += a.x*a.x + a.y*a.y;
                }
                if (1.-used > peak) { peak = 1.-used; pivot = r; }
            }
            double maximum = block_max(peak);
            __shared__ int axis;
            if (!threadIdx.x) axis = d;
            __syncthreads();
            if (peak == maximum) atomicMin(&axis, pivot);
            __syncthreads();
            Z* x = u + size_t(i)*d;
            for (int r = threadIdx.x; r < d; r += blockDim.x) x[r] = z(double(r == axis));
            __syncthreads();
            for (int pass = 0; pass < 2; ++pass) for (int j = 0; j < i; ++j) {
                const Z* y = u + size_t(j)*d;
                Z c = z(0.);
                for (int r = threadIdx.x; r < d; r += blockDim.x) c = add(c, mul(conjz(y[r]), x[r]));
                c = z(block_sum(c.x), block_sum(c.y));
                for (int r = threadIdx.x; r < d; r += blockDim.x) x[r] = sub(x[r], mul(c, y[r]));
                __syncthreads();
            }
            double norm = block_frob(d, [=](int j){ return x[j]; });
            if (!(norm > 0.) || !isfinite(norm)) {
                if (!threadIdx.x) error(err, 421, chain, -1, i);
                return;
            }
            for (int r = threadIdx.x; r < d; r += blockDim.x) x[r] = scale(x[r], 1./norm);
            __syncthreads();
        }
    }
}

__global__ void spin_polynomial_kernel(ExclusionDP p) {
    int b = blockIdx.x, d = p.d, degree = p.rank;
    const Scaled* sigma = p.singular + size_t(b)*d;
    Scaled* lambda = p.lambda + size_t(b)*d;
    Scaled* all = p.all + size_t(b)*(degree+1);
    for (int j = threadIdx.x; j < d; j += blockDim.x) lambda[j] = sigma[j]*sigma[j];
    for (int k = threadIdx.x; k <= degree; k += blockDim.x) all[k] = Scaled::normalized(k == 0);
    __syncthreads();
    // Descending coefficient update with a barrier between reading a tile
    // and writing it. This also covers degrees larger than the block size.
    for (int i = 0; i < d; ++i) {
        for (int top = min(i+1, degree); top > 0; top -= blockDim.x) {
            int k = top - threadIdx.x;
            Scaled term{};
            if (k > 0) term = all[k-1]*lambda[i];
            __syncthreads();
            if (k > 0) all[k] += term;
            __syncthreads();
        }
    }
}

// First store elementary polynomials for prefixes excluding i. During the
// backward walk, convolve each prefix with the suffix after j, then reuse
// that prefix row for the final (i,j)-exclusion coefficients.
__global__ void spin_exclusion_kernel(ExclusionDP p) {
    int b = blockIdx.x, i = blockIdx.y, d = p.d, steps = p.rank + 1;
    size_t block = size_t(b)*d + i;
    Scaled* prefix = p.pairwise + block*d*steps;
    Scaled* single = p.single + block*steps;
    Scaled* suffix = p.scratch + block*3*steps;
    Scaled* next = suffix + steps;
    Scaled* result = next + steps;
    const Scaled* lambda = p.lambda + size_t(b)*d;
    for (int k = threadIdx.x; k < steps; k += blockDim.x)
        prefix[k] = suffix[k] = Scaled::normalized(k == 0);
    __syncthreads();
    for (int j = 0; j < d; ++j) {
        Scaled* row = prefix + size_t(j)*steps;
        Scaled* out = j+1 == d ? single : row + steps;
        for (int k = threadIdx.x; k < steps; k += blockDim.x) {
            Scaled x = row[k];
            if (k && j != i) x += lambda[j]*row[k-1];
            out[k] = x;
        }
        __syncthreads();
    }
    for (int j = d-1; j > i; --j) {
        Scaled* row = prefix + size_t(j)*steps;
        for (int k = threadIdx.x; k < steps; k += blockDim.x) {
            Scaled sum{};
            for (int a = 0; a <= k; ++a) sum += row[a]*suffix[k-a];
            result[k] = sum;
            Scaled x = suffix[k];
            if (k) x += lambda[j]*suffix[k-1];
            next[k] = x;
        }
        __syncthreads();
        for (int k = threadIdx.x; k < steps; k += blockDim.x) row[k] = result[k];
        Scaled* tmp = next; next = suffix; suffix = tmp;
        __syncthreads();
    }
}

inline void prepare_spin(Context& ctx, const SpinSVD& w, const Z* hole) {
    if (!w.polynomial.rank) return;
    spin_jacobi_kernel<<<w.batch,128,0,ctx.stream>>>(w, hole, ctx.err);
    spin_rayleigh_kernel<<<dim3(w.batch,w.d),128,0,ctx.stream>>>(w, hole, ctx.err);
    spin_basis_kernel<<<w.batch,128,0,ctx.stream>>>(w, ctx.err);
    spin_polynomial_kernel<<<w.batch,128,0,ctx.stream>>>(w.polynomial);
    if (w.exclusions)
        spin_exclusion_kernel<<<dim3(w.batch,w.d),128,0,ctx.stream>>>(w.polynomial);
    launch_check();
}

template<bool Left>
__global__ void spin_transform_kernel(SpinSVD w, const Z* matrix, DeviceError* err) {
    if (block_failed(err)) return;
    int d = w.d;
    size_t offset = size_t(blockIdx.x)*d*d;
    const Z* basis = (Left ? w.v : w.u) + offset;
    Z* weighted = w.weighted + offset;
    Z* tmp = w.temporary + offset;
    Z* out = (Left ? w.left : w.right) + offset;
    for (int k = threadIdx.x; k < d*d; k += blockDim.x) {
        int r = k % d, c = k / d;
        // B=V^H A_L^H J V, C=U^H J A_R U.
        weighted[k] = Left ? scale(conjz(matrix[c+size_t(r)*d]), c%2 ? -1.:1.)
                           : scale(matrix[k], r%2 ? -1.:1.);
    }
    __syncthreads();
    small_complex_mma(d,d,d,weighted,d,false,basis,d,false,tmp,d);
    small_complex_mma(d,d,d,basis,d,true,tmp,d,false,out,d);
    for (int k = threadIdx.x; k < d*d; k += blockDim.x)
        if (!finite_z(out[k])) error(err, 422, blockIdx.x, -1, k);
}

__global__ void spin_inserted_kernel(SpinSVD w, int rank) {
    int b = blockIdx.x, d = w.d;
    size_t offset = size_t(b)*d*d;
    const Z* left = w.left + offset;
    const Z* right = w.right + offset;
    const ExclusionDP& p = w.polynomial;
    const Scaled* lambda = p.lambda + size_t(b)*d;
    const Scaled* sigma = p.singular + size_t(b)*d;
    for (int i = threadIdx.x; i < d; i += blockDim.x) {
        ScaledComplex val{};
        Z bii = left[i+size_t(i)*d];
        val.add(bii, right[i+size_t(i)*d], lambda[i]*p.one(b,i,rank-1));
        for (int j = 0; j < d; ++j) if (i != j) {
            Scaled weight = sigma[i]*sigma[j]*p.two(b,i,j,rank-1);
            val.add(left[i+size_t(j)*d], right[j+size_t(i)*d], weight);
            if (rank > 1)
                val.add(bii, right[j+size_t(j)*d], lambda[i]*lambda[j]*p.two(b,i,j,rank-2));
        }
        w.partial[size_t(b)*d+i] = val;
    }
}

__global__ void spin_component_kernel(SpinSVD w, int rank, bool pure, ScaledComplex* sums) {
    int b = blockIdx.x;
    ScaledComplex value{};
    if (pure) value.re = w.polynomial.all[size_t(b)*(w.polynomial.rank+1)+rank];
    else for (int i = 0; i < w.d; ++i) value.add(w.partial[size_t(b)*w.d+i]);
    sums[b].add(value);
}

inline void add_spin_component(Context& ctx, const SpinSVD& w, int rank,
                               const Z* left, const Z* right, ScaledComplex* sums) {
    if (left) {
        spin_transform_kernel<true><<<w.batch,128,0,ctx.stream>>>(w, left, ctx.err);
        spin_transform_kernel<false><<<w.batch,128,0,ctx.stream>>>(w, right, ctx.err);
        spin_inserted_kernel<<<w.batch,128,0,ctx.stream>>>(w, rank);
    }
    spin_component_kernel<<<w.batch,1,0,ctx.stream>>>(w, rank, !left, sums);
    launch_check();
}

__global__ void spin_finish_kernel(int batch, const ScaledComplex* sums,
                                   dq_cuda_channel_desc desc, int width, int offset,
                                   double* out, DeviceError* err) {
    int b = blockIdx.x*blockDim.x + threadIdx.x;
    if (b >= batch) return;
    Scaled value = desc.component ? sums[b].im : sums[b].re;
    Scaled amplitude = Scaled::normalized(desc.scale);
    Scaled average = Scaled::normalized(.5/(desc.avg_spatial ? 2.*desc.ell + 1. : 1.));
    double result = (value * amplitude * amplitude * average).value();
    if (!isfinite(result)) error(err, 422, b, -1, offset);
    out[size_t(b)*3*width+offset] = result;
}
inline void finish_spin(Context& ctx, int batch, const ScaledComplex* sums,
                        const dq_cuda_channel_desc& desc, int width, int offset, double* out) {
    spin_finish_kernel<<<(batch+127)/128,128,0,ctx.stream>>>(batch,sums,desc,width,offset,
                                                              out,ctx.err);
    launch_check();
}
} // namespace dqcuda
