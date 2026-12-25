#pragma once
#include "cuda_common.cuh"

namespace dqcuda {
struct TransportState {
  Z *q, *v, *p, *s;
  // Per-chain: radius, logvol, pnorm, snorm, gain, linear, quadratic,
  // increment.
  double *scalars;
  Z *full = nullptr; // Optional per-chain packed [q,v] cache.
};
struct TransportWorkspace {
  Z *occ, *bv, *full, *qr, *vec, *inv, *trans, *d, *qa, *ax, *gram;
  Z *tmp, *pn, *sn, *upper, *wy_v, *wy_t, *wy_w, *products;
  double *local;
  size_t bytes;
  TransportWorkspace(void *base, int n, int batch) {
    Arena arena(base);
    size_t nn = size_t(n) * n * batch;
    occ = arena.take<Z>(2 * nn);
    bv = arena.take<Z>(2 * nn);
    full = arena.take<Z>(4 * nn);
    qr = arena.take<Z>(2 * nn);
    vec = arena.take<Z>(size_t(2) * n * batch);
    inv = arena.take<Z>(nn);
    trans = arena.take<Z>(2 * nn);
    d = arena.take<Z>(nn);
    qa = arena.take<Z>(2 * nn);
    ax = arena.take<Z>(nn);
    gram = arena.take<Z>(4 * nn);
    tmp = arena.take<Z>(nn);
    pn = arena.take<Z>(nn);
    sn = arena.take<Z>(nn);
    upper = arena.take<Z>(nn);
    wy_v = arena.take<Z>(2 * nn);
    wy_t = arena.take<Z>(nn);
    wy_w = arena.take<Z>(2 * nn);
    products = arena.take<Z>(4 * nn);
    local = arena.take<double>(size_t(6) * batch);
    bytes = arena.used;
  }
};
inline size_t transport_workspace_bytes(int n, int batch) {
  return TransportWorkspace(nullptr, n, batch).bytes;
}
__device__ inline double strict_radius(double a0, double a2, DeviceError *err,
                                       int b, int slice) {
  // Explicit RN operations preserve the reference's exact nextafter contract
  // even when ordinary matrix kernels are compiled with FMA contraction.
  double disc = nextafter_up(__dmul_rn(__dmul_rn(4.0, a0), a2));
  double den = __dadd_rn(1.0, __dsqrt_rn(fmax(0.0, __dsub_rn(1.0, disc))));
  double numerator = __dmul_rn(2.0 * (1.0 + 4.0 * DBL_EPSILON), a0);
  double rad = nextafter_up(__ddiv_rn(numerator, den));
  if (!(a0 >= 0 && a2 >= 0 && disc < 1.0 && rad < 1e-5 &&
        __dmul_rn(__dmul_rn(2.0, a2), rad) < 1.0)) {
    error(err, 110, b, slice, 0);
    return NAN;
  }
  return rad;
}
__global__ void radius_kernel(int count, const double *a0, const double *a2,
                              double *out, DeviceError *err, int slice) {
  int b = blockIdx.x * blockDim.x + threadIdx.x;
  if (b < count && !err->code)
    out[b] = strict_radius(a0[b], a2[b], err, b, slice);
}
inline void launch_radius(Context &c, int batch, const double *a0,
                          const double *a2, double *out, int slice = -1) {
  radius_kernel<<<(batch + 127) / 128, 128, 0, c.stream>>>(batch, a0, a2, out,
                                                           c.err, slice);
  launch_check();
}
__global__ void join_check_kernel(int n, int count, const double *sv,
                                  const double *scalev, const double *left,
                                  const double *right, DeviceError *err,
                                  int slice) {
  int b = blockIdx.x * blockDim.x + threadIdx.x;
  if (b >= count || err->code)
    return;
  double l = left[b], r = right[b], sc = scalev[b];
  double delta =
      __dmul_ru(__dadd_ru(__dadd_ru(__dadd_ru(32.0 * n * DBL_EPSILON, l), r),
                          __dmul_ru(l, r)),
                sc);
  if (!(l >= 0 && r >= 0 && sc >= 0 && isfinite(delta) &&
        isfinite(sv[size_t(b) * n + n - 1]) &&
        sv[size_t(b) * n + n - 1] > delta))
    error(err, 111, b, slice, 0);
}
inline void launch_join_check(Context &c, int n, int batch, const double *sv,
                              const double *scalev, const double *left,
                              const double *right, int slice = -1) {
  join_check_kernel<<<(batch + 127) / 128, 128, 0, c.stream>>>(
      n, batch, sv, scalev, left, right, c.err, slice);
  launch_check();
}
__global__ void transport_small_gemm(int m, int n, int k, int ta, int tb,
                                     const Z *aa, const Z *bb, Z *out,
                                     DeviceError *err) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x;
  extern __shared__ Z operands[];
  Z *a = operands, *v = a + m * k;
  for (int i = t; i < m * k; i += blockDim.x)
    a[i] = aa[size_t(b) * m * k + i];
  for (int i = t; i < k * n; i += blockDim.x)
    v[i] = bb[size_t(b) * k * n + i];
  __syncthreads();
  if (ta != 1 && tb != 1) {
    // Shared operands, register accumulators, direct packed global stores.
    small_complex_mma(m, n, k, a, ta ? k : m, ta == 2, v, tb ? n : k, tb == 2,
                      out + size_t(b) * m * n, m);
    return;
  }
  for (int ij = t; ij < m * n; ij += blockDim.x) {
    int i = ij % m, j = ij / m;
    Z sum = z(0);
    for (int p = 0; p < k; ++p) {
      Z av = ta ? a[p + k * i] : a[i + m * p],
        bv = tb ? v[j + n * p] : v[p + k * j];
      if (ta == 2)
        av = conjz(av);
      if (tb == 2)
        bv = conjz(bv);
      sum = add(sum, mul(av, bv));
    }
    out[size_t(b) * m * n + ij] = sum;
  }
}
inline void transport_product(Context &c, int half, cublasOperation_t ta,
                              cublasOperation_t tb, int m, int n, int k,
                              const Z *a, const Z *b, Z *out, int batch) {
  if (fused_frame(half)) {
    transport_small_gemm<<<
        batch, 128, sizeof(Z) * (size_t(m) * k + size_t(k) * n), c.stream>>>(
        m, n, k, ta == CUBLAS_OP_N ? 0 : (ta == CUBLAS_OP_C ? 2 : 1),
        tb == CUBLAS_OP_N ? 0 : (tb == CUBLAS_OP_C ? 2 : 1), a, b, out, c.err);
    launch_check();
  } else
    gemm(c, ta, tb, m, n, k, a, b, out, batch);
}
// A warp cooperates on each dot product; no thread owns a complete vector.
__device__ inline Z transport_warp_sum(Z value) {
  double re = warp_reduce<false>(value.x), im = warp_reduce<false>(value.y);
  return z(__shfl_sync(0xffffffffu, re, 0), __shfl_sync(0xffffffffu, im, 0));
}
__device__ inline void reflect_left(int m, int n, int first, const Z *v, Z *a) {
  int lane = threadIdx.x & 31, warp = threadIdx.x >> 5, warps = blockDim.x / 32;
  for (int col = first + warp; col < n; col += warps) {
    Z dot = z(0);
    for (int row = first + lane; row < m; row += 32)
      dot = add(dot, mul(conjz(v[row]), a[row + m * col]));
    dot = transport_warp_sum(dot);
    for (int row = first + lane; row < m; row += 32)
      a[row + m * col] = sub(a[row + m * col], scale(mul(v[row], dot), 2));
  }
  __syncthreads();
}
__device__ inline bool small_complete_qr(int n, Z *a, Z *f, Z *r, Z *v) {
  int m = 2 * n, t = threadIdx.x;
  __shared__ Z alpha;
  for (int i = t; i < m * m; i += blockDim.x)
    f[i] = z(i % m == i / m ? 1 : 0);
  __syncthreads();
  for (int k = 0; k < n; ++k) {
    double norm = block_frob(m - k, [=](int i) { return a[k + i + m * k]; });
    if (!(norm > 0 && isfinite(norm)))
      return false;
    if (!t) {
      Z x = a[k + m * k];
      double ax = absv(x);
      alpha = scale(ax == 0 ? z(1) : z(x.x / ax, x.y / ax), -norm);
    }
    __syncthreads();
    for (int i = k + t; i < m; i += blockDim.x)
      v[i] = i == k ? sub(a[i + m * k], alpha) : a[i + m * k];
    __syncthreads();
    double vn = block_frob(m - k, [=](int i) { return v[k + i]; });
    if (!(vn > 0 && isfinite(vn)))
      return false;
    for (int i = k + t; i < m; i += blockDim.x)
      v[i] = z(v[i].x / vn, v[i].y / vn);
    __syncthreads();
    reflect_left(m, n, k, v, a);
    int lane = t & 31, warp = t >> 5, warps = blockDim.x / 32;
    for (int row = warp; row < m; row += warps) {
      Z dot = z(0);
      for (int col = k + lane; col < m; col += 32)
        dot = add(dot, mul(f[row + m * col], v[col]));
      dot = transport_warp_sum(dot);
      for (int col = k + lane; col < m; col += 32)
        f[row + m * col] =
            sub(f[row + m * col], scale(mul(dot, conjz(v[col])), 2));
    }
    __syncthreads();
    for (int i = k + t; i < m; i += blockDim.x)
      a[i + m * k] = i == k ? alpha : z(0);
    __syncthreads();
  }
  for (int j = t; j < n; j += blockDim.x) {
    double mag = absv(a[j + m * j]);
    Z phase = z(a[j + m * j].x / mag, a[j + m * j].y / mag);
    for (int i = 0; i < m; ++i)
      f[i + m * j] = mul(f[i + m * j], phase);
    for (int col = 0; col < n; ++col)
      r[j + n * col] = col < j ? z(0) : mul(conjz(phase), a[j + m * col]);
    r[j + n * j] = z(mag);
  }
  __syncthreads();
  double bad = 0;
  for (int i = t; i < n * n; i += blockDim.x)
    if (!finite_z(r[i]))
      bad = 1;
  return block_max(bad) == 0;
}
__global__ void small_qr_kernel(int n, const Z *input, Z *full, Z *upper,
                                DeviceError *err, int slice,
                                size_t input_stride) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x, m = 2 * n;
  extern __shared__ Z storage[];
  Z *a = storage, *f = a + 2 * n * n, *r = f + 4 * n * n, *v = r + n * n;
  for (int i = t; i < m * n; i += blockDim.x)
    a[i] = input[size_t(b) * input_stride + i];
  __syncthreads();
  if (!small_complete_qr(n, a, f, r, v)) {
    if (!t)
      error(err, 112, b, slice, 0);
    return;
  }
  for (int i = t; i < m * m; i += blockDim.x)
    full[size_t(b) * m * m + i] = f[i];
  for (int i = t; i < n * n; i += blockDim.x)
    upper[size_t(b) * n * n + i] = r[i];
}
#ifndef DQCUDA_QR_BLOCK_B
#define DQCUDA_QR_BLOCK_B 8
#endif
constexpr int wy_width = DQCUDA_QR_BLOCK_B;
constexpr int wy_trailing_cols = 16;
static_assert(wy_width == 8 || wy_width == 16);
__host__ __device__ inline size_t wy_panel_bytes(int n) {
  size_t bytes=sizeof(Z)*2*size_t(n)*wy_width;
  return bytes<=32768 ? bytes : 0;
}
template <bool Shared>
__host__ __device__ inline size_t wy_bytes(int n) {
  int rest=n>wy_width ? n-wy_width : 0;
  int trail=rest<wy_trailing_cols ? rest : wy_trailing_cols;
  int extent=rest>2*trail ? rest : 2*trail;
  size_t scratch=wy_width*size_t(extent ? extent : 1);
  return sizeof(Z)*wy_width*wy_width + (Shared ? sizeof(Z)*(size_t(2)*n*n +
      (n<=24 ? size_t(n)*n : 0) + scratch) : wy_panel_bytes(n));
}
template <bool Shared>
__global__ void wy_factor_kernel(int n, const Z *input, Z *panel, Z *outv,
                                 Z *outt, Z *upper, Z *phases, Z *vectors,
                                 DeviceError *err, int slice,
                                 size_t input_stride) {
  if (block_failed(err)) return;
  int chain = blockIdx.x, tid = threadIdx.x, rows = 2*n;
  size_t offset = size_t(chain)*n*n;
  extern __shared__ Z packed_wy[];
  Z *diagonal=packed_wy, *storage=diagonal+wy_width*wy_width;
  Z *matrix = Shared ? storage : panel + 2*offset;
  bool local_factor=Shared && n<=24;
  Z *factor=local_factor ? matrix+rows*n : outt+offset, *result=upper+offset;
  Z *work=Shared ? matrix+rows*n+(local_factor ? n*n : 0) : vectors+2*offset;
  Z *dots=work;
  Z *phase = phases + size_t(chain)*rows;
  for (int idx=tid;idx<rows*n;idx+=blockDim.x)
    matrix[idx]=input[size_t(chain)*input_stride+idx];
  for (int idx=tid;idx<n*n;idx+=blockDim.x) factor[idx]=z(0);
  __syncthreads();
  for (int first=0;first<n;first+=wy_width) {
    int width=min(wy_width,n-first), end=first+width;
    bool stage=!Shared && wy_panel_bytes(n)!=0;
    Z *active=stage ? storage : matrix+rows*first;
    if (stage)
      for (int idx=tid;idx<rows*width;idx+=blockDim.x) active[idx]=matrix[rows*first+idx];
    for (int idx=tid;idx<wy_width*wy_width;idx+=blockDim.x) diagonal[idx]=z(0);
    __syncthreads();
    for (int col=first;col<end;++col) {
      Z *column=active+(col-first)*rows;
      int inner=col-first;
      if (tid<32) {
        double peak=0.;
        for (int row=col+tid;row<rows;row+=32) {
          Z value=column[row];
          peak=finite_z(value)?fmax(peak,fmax(fabs(value.x),fabs(value.y))):INFINITY;
        }
        peak=__shfl_sync(0xffffffffu,warp_reduce<true>(peak),0);
        bool valid=peak>0 && isfinite(peak);
        bool regular=peak>=DBL_MIN && peak<=0x1p1022;
        double reciprocal=regular ? 1./peak : 0., sum=0.;
        const auto normalized=[=](Z value) {
          return regular ? scale(value,reciprocal) : z(value.x/peak,value.y/peak);
        };
        for (int row=col+tid;valid && row<rows;row+=32) {
          Z value=normalized(column[row]);
          sum+=value.x*value.x+value.y*value.y;
        }
        double length=sqrt(__shfl_sync(0xffffffffu,warp_reduce<false>(sum),0)),norm=peak*length;
        if (valid && norm>0 && isfinite(norm)) {
          double tail_scale=0.;
          if (!tid) {
            Z head=column[col];
            double head_peak=fmax(fabs(head.x),fabs(head.y));
            Z unit=head_peak>0. ? z(head.x/head_peak,head.y/head_peak) : z(1.);
            unit=scale(unit,1./absv(unit));
            double leading=sqrt(.5*(1.+absv(normalized(head))/length));
            column[col]=scale(unit,leading);
            tail_scale=.5/(length*leading);
            phase[col]=scale(unit,-1.);
            result[col+n*col]=z(norm);
            diagonal[inner+wy_width*inner]=z(2);
          }
          tail_scale=__shfl_sync(0xffffffffu,tail_scale,0);
          for (int row=col+1+tid;row<rows;row+=32)
            column[row]=scale(normalized(column[row]),tail_scale);
        } else if (!tid) error(err,valid ? 127 : 126,chain,slice,col);
      }
      __syncthreads();
      if (diagonal[inner+wy_width*inner].x==0.) return;
      int lane=tid%32;
      for (int other=first+tid/32;other<end;other+=blockDim.x/32) {
        if (other==col) continue;
        Z *target=active+rows*(other-first), dot=z(0);
        for (int row=col+lane;row<rows;row+=32)
          dot=add(dot,mul(conjz(column[row]),target[row]));
        dot=transport_warp_sum(dot);
        if (other<col) {
          if (!lane) dots[other-first]=scale(conjz(dot),-2.);
        } else {
          for (int row=col+lane;row<rows;row+=32)
            target[row]=sub(target[row],scale(mul(column[row],dot),2.));
        }
      }
      __syncthreads();
      if (tid<inner) {
        Z sum=z(0);
        for (int idx=tid;idx<inner;++idx)
          sum=add(sum,mul(diagonal[tid+wy_width*idx],dots[idx]));
        diagonal[tid+wy_width*inner]=sum;
      }
      if (col+1==end) __syncthreads();
    }
    for (int idx=tid;idx<n*width;idx+=blockDim.x) {
      int row=idx%n,col=first+idx/n;
      Z *entry=active+row+rows*(col-first);
      if (row!=col) result[row+n*col]=row<col ? mul(conjz(phase[row]),*entry) : z(0);
      if (row<col) *entry=z(0);
      if (row>=first && row<end) factor[row+n*col]=diagonal[row-first+wy_width*(col-first)];
    }
    __syncthreads();
    if (stage)
      for (int idx=tid;idx<rows*width;idx+=blockDim.x) matrix[rows*first+idx]=active[idx];
    Z *reflectors=active+first;
    for (int base=end;base<n;base+=wy_trailing_cols) {
      int cols=min(wy_trailing_cols,n-base);
      Z *transformed=work+width*cols;
      Z *trail=matrix+rows*base+first;
      panel_product<true>(width,cols,rows-first,reflectors,rows,trail,rows,work,width);
      panel_product<true>(width,cols,width,diagonal,wy_width,work,width,transformed,width);
      panel_product<false,true>(rows-first,cols,width,reflectors,rows,transformed,width,trail,rows);
    }
    if (first) {
      Z *cross=factor+n*first;
      panel_product<true>(first,width,rows-first,matrix+first,rows,reflectors,rows,work,first);
      for (int row=tid;row<first;row+=blockDim.x) {
        for (int col=width-1;col>=0;--col) {
          Z dot=z(0);
          for (int idx=0;idx<=col;++idx)
            dot=add(dot,mul(work[row+first*idx],diagonal[idx+wy_width*col]));
          work[row+first*col]=scale(dot,-1.);
        }
      }
      __syncthreads();
      panel_product<>(first,width,first,factor,n,work,first,cross,n);
    }
  }
  double bad=0.;
  for (int idx=tid;idx<rows*n;idx+=blockDim.x) {
    outv[2*offset+idx]=matrix[idx];
    if (!finite_z(matrix[idx])) bad=1.;
  }
  for (int idx=tid;idx<n*n;idx+=blockDim.x) {
    if (local_factor) outt[offset+idx]=factor[idx];
    if (!finite_z(factor[idx]) || !finite_z(result[idx])) bad=1.;
  }
  bad=__syncthreads_or(bad!=0.);
  if (!tid && bad) error(err,128,chain,slice,0);
}
__global__ void qr_identity_kernel(int n, Z *full, DeviceError *err) {
  if (err->code)
    return;
  int b = blockIdx.x, m = 2 * n;
  for (int i = threadIdx.x; i < m * m; i += blockDim.x)
    full[size_t(b) * m * m + i] = z(i % m == i / m ? 1 : 0);
}
__global__ void qr_phase_kernel(int n, Z *full, const Z *phases,
                                DeviceError *err) {
  if (err->code)
    return;
  int b = blockIdx.x, m = 2 * n;
  for (int i = threadIdx.x; i < m * n; i += blockDim.x)
    full[size_t(b) * m * m + i] =
        mul(full[size_t(b) * m * m + i], phases[size_t(b) * m + i / m]);
}
inline void transport_qr(Context &c, int n, int batch, const Z *input, Z *full,
                         Z *upper, TransportWorkspace &w, int slice,
                         size_t input_stride = 0) {
  if (!input_stride)
    input_stride = size_t(2) * n * n;
  if (fused_frame(n)) {
    size_t bytes = sizeof(Z) * (size_t(7) * n * n + 2 * n);
    small_qr_kernel<<<batch, 128, bytes, c.stream>>>(
        n, input, full, upper, c.err, slice, input_stride);
    launch_check();
    return;
  }
  size_t bytes = wy_bytes<true>(n);
  if (n <= 48 && shared_fits(c, wy_factor_kernel<true>, bytes))
    wy_factor_kernel<true><<<batch, n<=20 ? 64 : 128, bytes, c.stream>>>(
        n, input, w.qr, w.wy_v, w.wy_t, upper, w.vec, w.trans, c.err, slice,
        input_stride);
  else
    wy_factor_kernel<false><<<batch, 256, wy_bytes<false>(n), c.stream>>>(
        n, input, w.qr, w.wy_v, w.wy_t, upper, w.vec, w.trans, c.err, slice,
        input_stride);
  launch_check();
  gemm(c, CUBLAS_OP_N, CUBLAS_OP_N, 2 * n, n, n, w.wy_v, w.wy_t, w.wy_w, batch);
  qr_identity_kernel<<<batch, 128, 0, c.stream>>>(n, full, c.err);
  launch_check();
  gemm(c, CUBLAS_OP_N, CUBLAS_OP_C, 2 * n, 2 * n, n, w.wy_w, w.wy_v, full,
       batch, -1., 1.);
  qr_phase_kernel<<<batch, 128, 0, c.stream>>>(n, full, w.vec, c.err);
  launch_check();
}

__global__ void transport_split_kernel(int n, const Z *__restrict__ full, Z *__restrict__ q,
                                       Z *__restrict__ v, DeviceError *err, Z *__restrict__ cache) {
  if (err->code)
    return;
  int b = blockIdx.x;
  for (int i = threadIdx.x; i < 2 * n * n; i += blockDim.x) {
    size_t first=size_t(b)*4*n*n+i, second=first+2*n*n, dst=size_t(b)*2*n*n+i;
    Z occupied=full[first], complement=full[second];
    q[dst]=occupied;
    v[dst]=complement;
    if (cache) {
      cache[first]=occupied;
      cache[second]=complement;
    }
  }
}
__global__ void transport_replace_q_kernel(int n, const Z *trial, Z *full,
                                           DeviceError *err) {
  if (err->code)
    return;
  int b = blockIdx.x;
  for (int i = threadIdx.x; i < 2 * n * n; i += blockDim.x)
    full[size_t(b) * 4 * n * n + i] = trial[size_t(b) * 2 * n * n + i];
}
__global__ void transport_init_kernel(int n, const Z *trial, TransportState st,
                                      const Z *gram, DeviceError *err,
                                      int slice) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x, m = 2 * n;
  size_t off = size_t(b) * m * m;
  double defect = block_frob(
      m * m,
      [=](int i) { return sub(gram[off + i], z(i % m == i / m ? 1 : 0)); },
      true);
  double slack = 64.0 * n * n * DBL_EPSILON;
  if (!(slack < 1e-3 && defect <= slack)) {
    if (!t)
      error(err, 113, b, slice, 0);
    return;
  }
  for (int i = t; i < 2 * n * n; i += blockDim.x)
    st.q[size_t(b) * 2 * n * n + i] = trial[size_t(b) * 2 * n * n + i];
  for (int i = t; i < n * n; i += blockDim.x) {
    st.p[size_t(b) * n * n + i] = z(0);
    st.s[size_t(b) * n * n + i] = z(0);
  }
  for (int i = t; i < 8; i += blockDim.x)
    st.scalars[size_t(b) * 8 + i] = 0;
}
inline void transport_init(Context &c, int n, int batch, const Z *trial,
                           TransportState &st, void *workspace,
                           int slice = -1) {
  TransportWorkspace w(workspace, n, batch);
  int m = 2 * n;
  transport_qr(c, n, batch, trial, w.full, w.upper, w, slice);
  transport_replace_q_kernel<<<batch, 128, 0, c.stream>>>(n, trial, w.full,
                                                          c.err);
  launch_check();
  transport_product(c, n, CUBLAS_OP_C, CUBLAS_OP_N, m, m, m, w.full, w.full,
                    w.gram, batch);
  transport_split_kernel<<<batch, 256, 0, c.stream>>>(n, w.full, st.q, st.v,
                                                      c.err, st.full);
  launch_check();
  transport_init_kernel<<<batch, 128, 0, c.stream>>>(n, trial, st, w.gram,
                                                     c.err, slice);
  launch_check();
}

// Synchronize each substitution row. The triangle may be shared or global;
// columns are independent, and no thread keeps a private N-vector.
__device__ inline void staged_inverse(int n, const Z *r, Z *x) {
  // For the common range each lane keeps at most two entries of one RHS.
  // Dependencies stay inside a warp; only the final publication needs a CTA
  // barrier. The larger fallback retains bounded storage for arbitrary N.
  if (n <= 64) {
    int lane = threadIdx.x & 31, warp = threadIdx.x >> 5,
        warps = blockDim.x / 32;
    for (int col = warp; col < n; col += warps) {
      Z x0 = z(0), x1 = z(0);
      for (int row = n - 1; row >= 0; --row) {
        Z dot = z(0);
        if (lane > row && lane < n)
          dot = mul(r[row + n * lane], x0);
        if (lane + 32 > row && lane + 32 < n)
          dot = add(dot, mul(r[row + n * (lane + 32)], x1));
        dot = transport_warp_sum(dot);
        Z value = z(0);
        if (!lane)
          value = cuCdiv(sub(z(row == col ? 1 : 0), dot), r[row + n * row]);
        value = z(__shfl_sync(0xffffffffu, value.x, 0),
                  __shfl_sync(0xffffffffu, value.y, 0));
        if (lane == (row & 31)) {
          if (row < 32)
            x0 = value;
          else
            x1 = value;
        }
      }
      if (lane < n)
        x[lane + n * col] = x0;
      if (lane + 32 < n)
        x[lane + 32 + n * col] = x1;
    }
    __syncthreads();
    return;
  }
  for (int row = n - 1; row >= 0; --row) {
    int lane = threadIdx.x & 31, warp = threadIdx.x >> 5,
        warps = blockDim.x / 32;
    for (int col = warp; col < n; col += warps) {
      Z dot = z(0);
      for (int j = row + 1 + lane; j < n; j += 32)
        dot = add(dot, mul(r[row + n * j], x[j + n * col]));
      dot = transport_warp_sum(dot);
      if (!lane)
        x[row + n * col] =
            cuCdiv(sub(z(row == col ? 1 : 0), dot), r[row + n * row]);
    }
    __syncthreads();
  }
}
template <bool Shared>
__global__ void triangular_inverse_kernel(int n, const Z *upper, Z *inverse,
                                          DeviceError *err, int slice, Z *scratch) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x;
  size_t nn = size_t(n) * n;
  extern __shared__ Z inverse_shared[];
  const Z *r = upper + size_t(b)*nn;
  Z *x = Shared ? inverse_shared : inverse + size_t(b)*nn;
  Z *product = Shared ? inverse_shared + nn : scratch + size_t(b)*nn;
  constexpr int leaf=8;
  double bad=0.;
  for (int col=t;col<n;col+=blockDim.x) {
    Z pivot=r[col+n*col];
    if (!finite_z(pivot) || (pivot.x==0. && pivot.y==0.)) bad=1.;
  }
  if (block_max(bad)!=0.) {
    if (!t) error(err,114,b,slice,0);
    return;
  }
  for (int idx=t;idx<n*n;idx+=blockDim.x) x[idx]=z(0);
  __syncthreads();
  for (int col=t;col<n;col+=blockDim.x) {
    for (int row=col;row>=col-col%leaf;--row) {
      Z value=z(row==col ? 1. : 0.);
      for (int inner=row+1;inner<=col;++inner)
        value=sub(value,mul(r[row+n*inner],x[inner+n*col]));
      Z pivot=r[row+n*row];
      x[row+n*col]=pivot.y==0. ? z(value.x/pivot.x,value.y/pivot.x) : cuCdiv(value,pivot);
    }
  }
  __syncthreads();
  for (int span=leaf;span<n;span*=2) {
    for (int first=0;first+span<n;first+=2*span) {
      int split=first+span, right=min(span,n-split);
      panel_product<>(span,right,right,r+first+n*split,n,x+split+n*split,n,product,span);
      panel_product<false,false,true>(span,right,span,x+first+n*first,n,product,span,x+first+n*split,n);
    }
  }
  double norm = block_frob(
      n * n, [=](int i) { return x[i]; }, true);
  if (!isfinite(norm)) {
    if (!t)
      error(err, 114, b, slice, 0);
    return;
  }
  if (Shared)
    for (int i = t; i < n * n; i += blockDim.x)
      inverse[size_t(b) * nn + i] = x[i];
}
__global__ void transverse_extract_kernel(int n, const Z *trans, Z *d,
                                          DeviceError *err) {
  if (err->code)
    return;
  int b = blockIdx.x;
  for (int ij = threadIdx.x; ij < n * n; ij += blockDim.x)
    d[size_t(b) * n * n + ij] =
        trans[size_t(b) * 2 * n * n + n + ij % n + 2 * n * (ij / n)];
}
__device__ inline void transport_coefficients(int n, double cols, double res,
                                              double kn, double bn, double an,
                                              double xn, const double *sc,
                                              double increment, double *lo) {
  double slack = 64.0 * n * n * DBL_EPSILON;
  double guard = __dadd_ru(1., __dmul_ru(8., slack));
  bn = __dmul_ru(bn, guard);
  an = __dmul_ru(an, guard);
  xn = __dmul_ru(xn, guard);
  double root_n = __dsqrt_ru(double(n));
  double mu = fmax(
      __dmul_ru(32.0 * n * DBL_EPSILON, bn),
      __dmul_ru(__dmul_ru(__dmul_ru(1.5, root_n), DBL_EPSILON),
                __dadd_ru(__dmul_ru(2 * n + 1., bn), __dmul_ru(n + 1., an))));
  double eta = __dmul_ru(__dmul_ru(__dadd_ru(cols, mu), guard), xn);
  double trans = __dmul_ru(__dmul_ru(4., slack), bn);
  res = __dmul_ru(
      __dadd_ru(res,
                __dmul_ru(__dmul_ru(__dmul_ru(4.0 * (n + 1) * DBL_EPSILON, an),
                                    root_n),
                          xn)),
      guard);
  double pad = 16.0 * (n + 1) * DBL_EPSILON;
  lo[0] = eta;
  lo[1] = __dadd_ru(__dadd_ru(eta, __dmul_ru(trans, xn)), res);
  lo[2] = __dmul_ru(__dadd_ru(__dmul_ru(kn, guard), trans), xn);
  double source = __dmul_ru(eta, __dadd_ru(1., slack));
  lo[3] =
      __dadd_ru(source, __dmul_ru(__dmul_ru(__dmul_ru(pad, bn), bn), sc[2]));
  lo[4] = __dadd_ru(
      source, __dmul_ru(__dmul_ru(__dmul_ru(__dmul_ru(pad, double(n)), xn), xn),
                        sc[3]));
  lo[5] = increment;
}
__device__ inline double history_padding(double norm,double delta,double previous,double guard) {
  return __dmul_ru(guard,__dmul_ru(previous,__dmul_ru(delta,__dadd_ru(__dmul_ru(2.,norm),delta))));
}
template<bool Bounded>
__device__ inline bool transport_layer_coefficients(int n,double cols,double res,double kn,double bn,
    double an,double xn,const double *sc,double increment,double *lo,const double *layer_error,int chain) {
  if constexpr (Bounded) {
    double ep=layer_error[chain];
    if (!(isfinite(ep) && ep>=0.)) return false;
    if (ep>0.) {
      double slack=64.*n*n*DBL_EPSILON;
      double frame=__dadd_ru(1.,__dmul_ru(2.,slack)), guard=__dadd_ru(1.,__dmul_ru(8.,slack));
      double occupied=__dmul_ru(frame,ep), projected=__dmul_ru(frame,occupied);
      double physical=__dadd_ru(bn,ep), inverse=__dmul_ru(guard,xn);
      transport_coefficients(n,__dadd_ru(cols,occupied),res,__dadd_ru(kn,projected),
                             physical,an,xn,sc,increment,lo);
      lo[1]=__dadd_ru(lo[1],__dmul_ru(projected,inverse));
      double transverse=__dadd_ru(projected,__dmul_ru(4.*slack,__dmul_ru(guard,physical)));
      lo[3]=__dadd_ru(lo[3],history_padding(__dmul_ru(guard,bn),transverse,sc[2],guard));
      double rho=lo[1];
      if (!(rho>=0. && rho<1.)) return false;
      double delta=__ddiv_ru(__dmul_ru(inverse,rho),__dsub_rd(1.,rho));
      lo[4]=__dadd_ru(lo[4],history_padding(inverse,delta,sc[3],guard));
      return true;
    }
  }
  transport_coefficients(n,cols,res,kn,bn,an,xn,sc,increment,lo);
  return true;
}
__device__ inline bool transport_update_scalars(int n, double pn, double sn,
                                                const double *lo, double *sc,
                                                DeviceError *err, int b,
                                                int slice) {
  double inflate = __dadd_ru(1., 64.0 * n * n * DBL_EPSILON);
  pn = __dmul_ru(pn, inflate);
  sn = __dmul_ru(sn, inflate);
  double gain = __dmul_ru(__dmul_ru(__dsqrt_ru(pn), __dsqrt_ru(sn)), inflate);
  if (!(lo[0] > 0 && isfinite(gain) && isfinite(lo[1]) && isfinite(lo[2]))) {
    error(err, 118, b, slice, 0);
    return false;
  }
  double g = fmax(sc[4], gain), lin = fmax(sc[5], __ddiv_ru(lo[1], lo[0])),
         quad = fmax(sc[6], __ddiv_ru(lo[2], lo[0]));
  double den = fmax(0.0, __dsub_rd(1., __dmul_ru(__dmul_ru(g, lin), inflate)));
  double a0 = __ddiv_ru(__dmul_ru(g, inflate), den);
  double a2 = __ddiv_ru(
      __dmul_ru(__dmul_ru(__dmul_ru(g, quad), inflate), inflate), den);
  double rad = strict_radius(a0, a2, err, b, slice);
  if (!isfinite(rad) || !isfinite(sc[1] + lo[5])) {
    error(err, 119, b, slice, 0);
    return false;
  }
  sc[0] = rad;
  sc[1] += lo[5];
  sc[2] = pn;
  sc[3] = sn;
  sc[4] = g;
  sc[5] = lin;
  sc[6] = quad;
  sc[7] = lo[5];
  return true;
}
template<bool Bounded>
__device__ __forceinline__ void transport_local_body(int n, const Z *layer, const Z *upper,
                                       const Z *inv, const Z *occ, const Z *qa,
                                       const Z *ax, const Z *trans,
                                       const Z *gram, TransportState st,
                                       double *local, DeviceError *err,
                                       int slice, size_t occupied_stride, const double *layer_error) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x, m = 2 * n;
  size_t off = size_t(b) * n * n;
  double defect = direct_frob_upper(m*m,[=](int idx) {
    Z entry=gram[4*off+idx];
    return z(abs_difference_upper(entry.x,idx%(m+1)==0 ? 1. : 0.),entry.y);
  });
  if (!(defect <= 64.0 * n * n * DBL_EPSILON)) {
    if (!t)
      error(err, 115, b, slice, 0);
    return;
  }
  const auto column_residual=[=](int idx) {
    Z left=occ[size_t(b)*occupied_stride+idx],right=qa[2*off+idx];
    return z(abs_difference_upper(left.x,right.x),abs_difference_upper(left.y,right.y));
  };
  const auto inverse_residual=[=](int idx) {
    Z entry=ax[off+idx];
    return z(abs_difference_upper(entry.x,idx%(n+1)==0 ? 1. : 0.),entry.y);
  };
  const auto transverse=[=](int idx){return trans[2*off+idx+n*(idx/n)];};
  const auto physical=[=](int idx){return layer[4*off+idx];};
  const auto triangular=[=](int idx){return upper[off+idx];};
  double sums[5]={};
  for (int idx=t;idx<m*m;idx+=blockDim.x) {
    sums[3]=accumulate_square_upper(sums[3],physical(idx));
    if (idx<m*n) sums[0]=accumulate_square_upper(sums[0],column_residual(idx));
    if (idx<n*n) {
      sums[1]=accumulate_square_upper(sums[1],inverse_residual(idx));
      sums[2]=accumulate_square_upper(sums[2],transverse(idx));
      sums[4]=accumulate_square_upper(sums[4],triangular(idx));
    }
  }
  __shared__ double partial[5][8];
  int lane=t%32,warp=t/32;
#pragma unroll
  for (int channel=0;channel<5;++channel) {
    double sum=warp_reduce<false,true>(sums[channel]);
    if (!lane) partial[channel][warp]=sum;
  }
  __syncthreads();
  if (warp<5) {
    double sum=warp_reduce<false,true>(lane<8 ? partial[warp][lane] : 0.);
    if (!lane) partial[warp][0]=sum;
  }
  __syncthreads();
  double cols=finish_square_upper(partial[0][0],m*n,column_residual);
  double res=finish_square_upper(partial[1][0],n*n,inverse_residual);
  double kn=finish_square_upper(partial[2][0],n*n,transverse);
  double bn=finish_square_upper(partial[3][0],m*m,physical);
  double an=finish_square_upper(partial[4][0],n*n,triangular);
  double xn = block_bound(n, n, inv + off, true);
  double inc = 0, bad = 0;
  for (int i = t; i < n; i += blockDim.x) {
    double pivot = absv(upper[off + i + n * i]);
    if (!(pivot > 0 && isfinite(pivot)))
      bad = 1;
    inc += log(pivot);
  }
  inc = block_sum(inc);
  bad = block_max(bad);
  if (!t) {
    double *lo = local + size_t(b) * 6;
    if (!transport_layer_coefficients<Bounded>(n,cols,res,kn,bn,an,xn,
            st.scalars+size_t(b)*8,inc,lo,layer_error,b)) {
      error(err,117,b,slice,0);
      return;
    }
    for (int i = 0; i < 6; ++i)
      if (!isfinite(lo[i]))
        bad = 1;
    if (bad)
      error(err, 117, b, slice, 0);
  }
}
__global__ void transport_local_kernel(int n,const Z *layer,const Z *upper,const Z *inv,
    const Z *occ,const Z *qa,const Z *ax,const Z *trans,const Z *gram,TransportState st,
    double *local,DeviceError *err,int slice,size_t stride) {
  transport_local_body<false>(n,layer,upper,inv,occ,qa,ax,trans,gram,st,local,err,slice,stride,nullptr);
}
__global__ void transport_local_bounded(int n,const Z *layer,const Z *upper,const Z *inv,
    const Z *occ,const Z *qa,const Z *ax,const Z *trans,const Z *gram,TransportState st,
    double *local,DeviceError *err,int slice,size_t stride,const double *layer_error) {
  transport_local_body<true>(n,layer,upper,inv,occ,qa,ax,trans,gram,st,local,err,slice,stride,layer_error);
}
__global__ void transport_finish_kernel(int n, const Z *pn, const Z *sn,
                                        TransportState st, const double *local,
                                        DeviceError *err, int slice) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x;
  size_t off = size_t(b) * n * n;
  const double *lo = local + size_t(b) * 6;
  for (int i = t; i < n * n; i += blockDim.x) {
    st.p[off + i] = add(pn[off + i], z(i % n == i / n ? lo[3] : 0));
    st.s[off + i] = add(sn[off + i], z(i % n == i / n ? lo[4] : 0));
  }
  __syncthreads();
  double pnorm = block_frob(
      n * n, [=](int i) { return st.p[off + i]; }, true);
  double snorm = block_frob(
      n * n, [=](int i) { return st.s[off + i]; }, true);
  if (!t)
    transport_update_scalars(n, pnorm, snorm, lo, st.scalars + size_t(b) * 8,
                             err, b, slice);
}
__device__ inline void small_square_product(int n, const Z *a, const Z *b,
                                            Z *out, bool ah = false,
                                            bool bh = false) {
  small_complex_mma(n, n, n, a, n, ah, b, n, bh, out, n);
}
// Peak dynamic allocation: 11*N*N+2*N complex values (44.5 KiB at N=16).
// BQ is formed once and retained through its measured residual. After that
// residual, BQ and QR-panel storage become the four cocycle work matrices.
// B, Q and V are each loaded once. BV stays shared across QR. The extra
// matrix permits all products and measured residuals to use FP64 MMA.
template<bool Bounded>
__device__ __forceinline__ void transport_small_body(int n, const Z *layers,
                                        TransportState st, Z *upper,
                                        DeviceError *err, int slice, const double *layer_error) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x, m = 2 * n;
  size_t nn = size_t(n) * n, off = size_t(b) * nn;
  extern __shared__ Z storage[];
  Z *f = storage, *occupied = f + 4 * nn, *panel = occupied + 2 * nn,
    *r = panel + 2 * nn, *bv = r + nn, *v = bv + 2 * nn;
  __shared__ double lo[6];
  __shared__ int good;
  for (int i = t; i < m * m; i += blockDim.x)
    f[i] = layers[4 * off + i];
  for (int i = t; i < m * n; i += blockDim.x)
    panel[i] = st.q[2 * off + i];
  __syncthreads();
  double bn = block_frob(
      m * m, [=](int i) { return f[i]; }, true);
  small_complex_mma(m, n, m, f, m, false, panel, m, false, occupied, m);
  for (int i = t; i < m * n; i += blockDim.x)
    panel[i] = st.v[2 * off + i];
  __syncthreads();
  small_complex_mma(m, n, m, f, m, false, panel, m, false, bv, m);
  for (int i = t; i < m * n; i += blockDim.x)
    panel[i] = occupied[i];
  __syncthreads();
  if (!small_complete_qr(n, panel, f, r, v)) {
    if (!t)
      error(err, 122, b, slice, 0);
    return;
  }
  for (int i = t; i < n * n; i += blockDim.x)
    upper[off + i] = r[i];
  small_complex_mma(m, n, n, f, m, false, r, n, false, panel, m);
  double cols = block_frob(
      m * n, [=](int ij) { return sub(occupied[ij], panel[ij]); }, true);
  // BQ has now been consumed: its two matrices plus the panel can hold F^H F.
  small_complex_mma(m, m, m, f, m, true, f, m, false, occupied, m);
  double defect = block_frob(
      m * m,
      [=](int ij) { return sub(occupied[ij], z(ij % m == ij / m ? 1 : 0)); },
      true);
  if (!(defect <= 64.0 * n * n * DBL_EPSILON)) {
    if (!t)
      error(err, 123, b, slice, 0);
    return;
  }
  double an = block_frob(
      n * n, [=](int i) { return r[i]; }, true);
  double inc = 0;
  for (int i = t; i < n; i += blockDim.x)
    inc += log(absv(r[i + n * i]));
  inc = block_sum(inc);
  Z *x = panel, *tmp = panel + nn, *d = bv, *p = occupied, *s = occupied + nn;
  staged_inverse(n, r, x);
  small_complex_mma(n, n, n, r, n, false, x, n, false, tmp, n);
  double res = block_frob(
      n * n, [=](int ij) { return sub(z(ij % n == ij / n ? 1 : 0), tmp[ij]); },
      true);
  double xn = block_bound(n, n, x, true);
  // The 2N-by-N transverse output spans tmp and the consumed R storage.
  small_complex_mma(m, n, m, f, m, true, bv, m, false, tmp, m);
  double kn = block_frob(
      n * n, [=](int i) { return tmp[i % n + m * (i / n)]; }, true);
  for (int ij = t; ij < n * n; ij += blockDim.x)
    d[ij] = tmp[n + ij % n + m * (ij / n)];
  __syncthreads();
  if (!t) {
    bool valid = transport_layer_coefficients<Bounded>(n,cols,res,kn,bn,an,xn,
               st.scalars+size_t(b)*8,inc,lo,layer_error,b);
    good = valid;
    if (!valid) error(err,117,b,slice,0);
    else for (int i = 0; i < 6; ++i)
      if (!isfinite(lo[i])) good = 0;
  }
  __syncthreads();
  if (!good) {
    if (!t)
      error(err, 124, b, slice, 0);
    return;
  }
  for (int i = t; i < n * n; i += blockDim.x) {
    p[i] = st.p[off + i];
    s[i] = st.s[off + i];
  }
  __syncthreads();
  small_square_product(n, d, p, tmp);
  small_square_product(n, tmp, d, p, false, true);
  small_square_product(n, x, s, tmp, true, false);
  small_square_product(n, tmp, x, s);
  for (int i = t; i < n; i += blockDim.x) {
    p[i + n * i] = add(p[i + n * i], z(lo[3]));
    s[i + n * i] = add(s[i + n * i], z(lo[4]));
  }
  __syncthreads();
  double pn = block_frob(
      n * n, [=](int i) { return p[i]; }, true);
  double sn = block_frob(
      n * n, [=](int i) { return s[i]; }, true);
  if (!t)
    good = transport_update_scalars(n, pn, sn, lo, st.scalars + size_t(b) * 8,
                                    err, b, slice);
  __syncthreads();
  if (!good)
    return;
  for (int i = t; i < m * n; i += blockDim.x) {
    st.q[2 * off + i] = f[i];
    st.v[2 * off + i] = f[m * n + i];
    if (st.full) {
      st.full[4 * off + i] = f[i];
      st.full[4 * off + m * n + i] = f[m * n + i];
    }
  }
  for (int i = t; i < n * n; i += blockDim.x) {
    st.p[off + i] = p[i];
    st.s[off + i] = s[i];
  }
}
__global__ void transport_small_advance(int n,const Z *layers,TransportState st,Z *upper,
                                        DeviceError *err,int slice) {
  transport_small_body<false>(n,layers,st,upper,err,slice,nullptr);
}
__global__ void transport_small_bounded(int n,const Z *layers,TransportState st,Z *upper,
                                        DeviceError *err,int slice,const double *layer_error) {
  transport_small_body<true>(n,layers,st,upper,err,slice,layer_error);
}
__global__ void transport_join_full(int n, const Z *q, const Z *v, Z *full,
                                    DeviceError *err);
inline void transport_transverse_product(Context &c, int n, int batch,
                                         const Z *basis, const Z *products,
                                         Z *out) {
  int m = 2 * n;
  long long nn = static_cast<long long>(n) * n;
  const Z one = z(1), zero = z(0);
  blas_check(cublasZgemmStridedBatched(
      c.blas, CUBLAS_OP_C, CUBLAS_OP_N, m, n, m, &one, basis, m, 4 * nn,
      products + 2 * nn, m, 4 * nn, &zero, out, m, 2 * nn, batch));
}
inline void transport_advance(Context &c, int n, int batch, const Z *layer,
                              TransportState &st, Z *upper, void *workspace,
                              int slice = -1, const double *layer_error = nullptr) {
  TransportWorkspace w(workspace, n, batch);
  int m = 2 * n;
  if (!upper)
    upper = w.upper;
  if (fused_frame(n)) {
    size_t bytes = sizeof(Z) * (size_t(11) * n * n + 2 * n);
    if (layer_error) {
      require(bytes<=32768 || shared_fits(c,transport_small_bounded,bytes),
              "insufficient shared memory for bounded small transport");
      transport_small_bounded<<<batch,128,bytes,c.stream>>>(n,layer,st,upper,c.err,slice,layer_error);
    } else {
      require(shared_fits(c,transport_small_advance,bytes),"insufficient shared memory for small transport");
      transport_small_advance<<<batch,128,bytes,c.stream>>>(n,layer,st,upper,c.err,slice);
    }
    launch_check();
    return;
  }
  const Z *old_full = st.full;
  if (!old_full) {
    transport_join_full<<<batch, 128, 0, c.stream>>>(n, st.q, st.v, w.gram,
                                                     c.err);
    launch_check();
    old_full = w.gram;
  }
  gemm(c, CUBLAS_OP_N, CUBLAS_OP_N, m, m, m, layer, old_full, w.products,
       batch);
  transport_qr(c, n, batch, w.products, w.full, upper, w, slice,
               size_t(4) * n * n);
  transport_product(c, n, CUBLAS_OP_C, CUBLAS_OP_N, m, m, m, w.full, w.full,
                    w.gram, batch);
  transport_transverse_product(c, n, batch, w.full, w.products, w.trans);
  transport_split_kernel<<<batch, 256, 0, c.stream>>>(n, w.full, st.q, st.v,
                                                      c.err, st.full);
  launch_check();
  size_t square=size_t(n)*n;
  size_t inverse_bytes = sizeof(Z) * (square + square/4);
  if (shared_fits(c, triangular_inverse_kernel<true>, inverse_bytes))
    triangular_inverse_kernel<true><<<batch, 128, inverse_bytes, c.stream>>>(
        n, upper, w.inv, c.err, slice, w.tmp);
  else
    triangular_inverse_kernel<false>
        <<<batch, 128, 0, c.stream>>>(n, upper, w.inv, c.err, slice, w.tmp);
  launch_check();
  transverse_extract_kernel<<<batch, 128, 0, c.stream>>>(n, w.trans, w.d,
                                                         c.err);
  launch_check();
  transport_product(c, n, CUBLAS_OP_N, CUBLAS_OP_N, m, n, n, st.q, upper, w.qa,
                    batch);
  transport_product(c, n, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, upper, w.inv, w.ax,
                    batch);
  if (layer_error)
    transport_local_bounded<<<batch,256,0,c.stream>>>(n,layer,upper,w.inv,w.products,w.qa,
        w.ax,w.trans,w.gram,st,w.local,c.err,slice,size_t(4)*n*n,layer_error);
  else
    transport_local_kernel<<<batch,256,0,c.stream>>>(n,layer,upper,w.inv,w.products,w.qa,
        w.ax,w.trans,w.gram,st,w.local,c.err,slice,size_t(4)*n*n);
  launch_check();
  transport_product(c, n, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, w.d, st.p, w.tmp,
                    batch);
  transport_product(c, n, CUBLAS_OP_N, CUBLAS_OP_C, n, n, n, w.tmp, w.d, w.pn,
                    batch);
  transport_product(c, n, CUBLAS_OP_C, CUBLAS_OP_N, n, n, n, w.inv, st.s, w.tmp,
                    batch);
  transport_product(c, n, CUBLAS_OP_N, CUBLAS_OP_N, n, n, n, w.tmp, w.inv, w.sn,
                    batch);
  transport_finish_kernel<<<batch, 128, 0, c.stream>>>(n, w.pn, w.sn, st,
                                                       w.local, c.err, slice);
  launch_check();
}

__global__ void transport_join_full(int n, const Z *q, const Z *v, Z *full,
                                    DeviceError *err) {
  if (err->code)
    return;
  int b = blockIdx.x;
  for (int i = threadIdx.x; i < 2 * n * n; i += blockDim.x) {
    full[size_t(b) * 4 * n * n + i] = q[size_t(b) * 2 * n * n + i];
    full[size_t(b) * 4 * n * n + 2 * n * n + i] = v[size_t(b) * 2 * n * n + i];
  }
}
__global__ void transport_rotation_prepare(int n, const Z *rot, const Z *gram,
                                           const TransportState src,
                                           TransportState dst, double *local,
                                           DeviceError *err, int slice) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x, m = 2 * n;
  size_t off = size_t(b) * m * m;
  double defect = block_frob(
      m * m,
      [=](int i) { return sub(gram[off + i], z(i % m == i / m ? 1 : 0)); },
      true);
  double slack = 64.0 * n * n * DBL_EPSILON;
  if (!(defect <= slack)) {
    if (!t)
      error(err, 120, b, slice, 0);
    return;
  }
  double norm = block_frob(
      m * m, [=](int i) { return rot[off + i]; }, true);
  if (!t) {
    double er =
        __dmul_ru(__dmul_ru(__dmul_ru(4.0 * (m + 1) * DBL_EPSILON, norm),
                            __dsqrt_ru(double(m))),
                  __dadd_ru(1., __dmul_ru(8., slack)));
    double *lo = local + size_t(b) * 6;
    lo[0] = er;
    lo[1] = __dmul_ru(2., er);
    lo[2] = er;
    double source = __dmul_ru(er, __dadd_ru(1., slack));
    lo[3] = __dadd_ru(source, __dmul_ru(slack, src.scalars[size_t(b) * 8 + 2]));
    lo[4] = __dadd_ru(source, __dmul_ru(slack, src.scalars[size_t(b) * 8 + 3]));
    lo[5] = 0;
  }
  for (int i = t; i < 8; i += blockDim.x)
    dst.scalars[size_t(b) * 8 + i] = src.scalars[size_t(b) * 8 + i];
}
inline void transport_rotate(Context &c, int n, int batch, const Z *rot,
                             const TransportState &src, TransportState &dst,
                             void *workspace, int slice = -1) {
  TransportWorkspace w(workspace, n, batch);
  int m = 2 * n;
  if (!fused_frame(n)) {
    const Z *old_full = src.full;
    if (!old_full) {
      transport_join_full<<<batch, 128, 0, c.stream>>>(n, src.q, src.v, w.gram,
                                                       c.err);
      launch_check();
      old_full = w.gram;
    }
    gemm(c, CUBLAS_OP_N, CUBLAS_OP_N, m, m, m, rot, old_full, w.full, batch);
  } else {
    transport_product(c, n, CUBLAS_OP_N, CUBLAS_OP_N, m, n, m, rot, src.q,
                      w.occ, batch);
    transport_product(c, n, CUBLAS_OP_N, CUBLAS_OP_N, m, n, m, rot, src.v, w.bv,
                      batch);
    transport_join_full<<<batch, 128, 0, c.stream>>>(n, w.occ, w.bv, w.full,
                                                     c.err);
    launch_check();
  }
  transport_product(c, n, CUBLAS_OP_C, CUBLAS_OP_N, m, m, m, w.full, w.full,
                    w.gram, batch);
  transport_rotation_prepare<<<batch, 128, 0, c.stream>>>(
      n, rot, w.gram, src, dst, w.local, c.err, slice);
  launch_check();
  copy(c, w.pn, src.p, size_t(batch) * n * n, cudaMemcpyDeviceToDevice);
  copy(c, w.sn, src.s, size_t(batch) * n * n, cudaMemcpyDeviceToDevice);
  transport_split_kernel<<<batch, 256, 0, c.stream>>>(n, w.full, dst.q, dst.v,
                                                      c.err, dst.full);
  launch_check();
  transport_finish_kernel<<<batch, 128, 0, c.stream>>>(n, w.pn, w.sn, dst,
                                                       w.local, c.err, slice);
  launch_check();
}
__global__ void layer_metric_kernel(int n, const Z *layer, Z *weighted,
                                    DeviceError *err) {
  if (err->code)
    return;
  int b = blockIdx.x, m = 2 * n;
  for (int i = threadIdx.x; i < m * m; i += blockDim.x)
    weighted[size_t(b) * m * m + i] =
        scale(layer[size_t(b) * m * m + i], (i % m) % 2 ? -1 : 1);
}
__global__ void layer_check_kernel(int n, const Z *layer, const Z *gram,
                                   DeviceError *err, int slice) {
  if (block_failed(err))
    return;
  int b = blockIdx.x, t = threadIdx.x, m = 2 * n;
  size_t off = size_t(b) * m * m;
  // Enclose the measured defect upward and the RHS scale downward. An
  // unrepresentable scale or a nonfinite entry must never make a vacuous test.
  double norm = block_frob_lower(m * m, [=](int i) { return layer[off + i]; });
  double defect = block_frob(
      m * m,
      [=](int i) {
        return sub(gram[off + i],
                   z(i % m == i / m ? ((i % m) % 2 ? -1 : 1) : 0));
      },
      true);
  double norm2 = __dmul_rd(norm, norm);
  double scale_check = __dmul_rn(norm, norm);
  double threshold = __dmul_rd(64.0 * m * DBL_EPSILON, norm2);
  if (!t && !(isfinite(scale_check) && isfinite(norm2) && isfinite(defect) &&
              defect <= threshold))
    error(err, 121, b, slice, 0);
}
inline void launch_check_layers(Context &c, int n, int batch, const Z *layer,
                                void *workspace, int slice = -1) {
  TransportWorkspace w(workspace, n, batch);
  int m = 2 * n;
  layer_metric_kernel<<<batch, 128, 0, c.stream>>>(n, layer, w.full, c.err);
  launch_check();
  transport_product(c, n, CUBLAS_OP_C, CUBLAS_OP_N, m, m, m, layer, w.full,
                    w.gram, batch);
  layer_check_kernel<<<batch, 128, 0, c.stream>>>(n, layer, w.gram, c.err,
                                                  slice);
  launch_check();
}
} // namespace dqcuda
