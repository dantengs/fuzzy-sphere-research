#pragma once
#include "measure_kernel.cuh"
#include "transport_kernel.cuh"
#include <cstdint>
#include <stdexcept>

namespace dqcuda {
// All allocations are supplied by the caller. Every matrix is packed
// column-major; effective[endpoint][2*operator+species][chain][matrix element].
struct CorrelatorWorkspace {
  int n, batch, modes, endpoints;
  size_t mat;
  Z *effective, *vev, *products, *zz, *yg, *yh, *base, *l0, *m0, *ll,
      *lhs, *rhs, *gt, *lt;
  static size_t bytes(int n, int b, int k, int e) {
    size_t d = 2 * size_t(n), m = d * d * b;
    return sizeof(Z) * (8 * size_t(e) * m + 4 * size_t(e) * b + 23 * m +
                        2 * size_t(b) * k * n * n + 2 * size_t(b) * k * k);
  }
  CorrelatorWorkspace(int nn, int b, int k, int e, void *storage)
      : n(nn), batch(b), modes(k), endpoints(e), mat(size_t(b) * 4 * nn * nn) {
    Z *p = static_cast<Z *>(storage);
    effective = p;
    p += 8 * size_t(e) * mat;
    vev = p;
    p += 4 * size_t(e) * b;
    products = p;
    p += 16 * mat;
    zz = p;
    p += mat;
    yg = p;
    p += mat;
    yh = p;
    p += mat;
    base = p;
    p += mat;
    l0 = p;
    p += mat;
    m0 = p;
    p += mat;
    ll = p;
    p += mat;
    lhs = p;
    p += size_t(b) * k * n * n;
    rhs = p;
    p += size_t(b) * k * n * n;
    gt = p;
    p += size_t(b) * k * k;
    lt = p;
  }
  Z *op(int endpoint, int group, int species) {
    return effective + (8 * size_t(endpoint) + 2 * group + species) * mat;
  }
  Z *mean(int endpoint, int group) {
    return vev + (4 * size_t(endpoint) + group) * batch;
  }
};
// All 128 lanes must call both scalar reductions, including inactive lanes.
// block_sum closes with a barrier, so its shared scratch can be reused here.
__device__ inline Z corr_block_sum(Z value) {
  double real = block_sum(value.x);
  double imag = block_sum(value.y);
  return z(real, imag);
}

// Tables are generated as contiguous V0, V2, V4 groups. Binary searches avoid
// scanning unrelated modes for every effective-operator matrix element.
__device__ inline int corr_group_begin(const dq_cuda_tables &t, int group) {
  int begin = 0, end = t.modes;
  while (begin < end) {
    int middle = begin + (end - begin) / 2;
    if (t.group[middle] < group)
      begin = middle + 1;
    else
      end = middle;
  }
  return begin;
}
__global__ void effective_matrix_kernel(dq_cuda_tables t, const Z *up,
                                        const Z *dn, int batch, Z *effective,
                                        DeviceError *err) {
  size_t idx = blockIdx.x * size_t(blockDim.x) + threadIdx.x,
         dm = size_t(4) * t.n * t.n, total = 4 * size_t(batch) * dm;
  if (idx >= total)
    return;
  int group = idx / (batch * dm), chain = (idx / dm) % batch, d = 2 * t.n,
      r = idx % d, c = (idx % dm) / d;
  int aa = c / 2, bb = r / 2, vr = 1 - (c & 1), vc = 1 - (r & 1);
  Z uc = z(0), dc = z(0);
  int source_group = group == 3 ? 0 : group;
  int begin = corr_group_begin(t, source_group);
  int end = corr_group_begin(t, source_group + 1);
  for (int mode = begin; mode < end; ++mode) {
    const double *coeff = t.pair + mode * t.n;
    const int *part = t.partner + mode * t.n;
    if (coeff[aa] == 0 || coeff[bb] == 0)
      continue;
    int ar = part[aa], br = part[bb];
    double wt = coeff[ar] * coeff[br] * (group == 3 ? t.stress[mode] : 1.);
    uc = add(
        uc,
        scale(up[size_t(chain) * dm + 2 * ar + vr + size_t(d) * (2 * br + vc)],
              wt));
    dc = add(
        dc,
        scale(dn[size_t(chain) * dm + 2 * ar + vr + size_t(d) * (2 * br + vc)],
              wt));
  }
  size_t off = (2 * size_t(group) * batch + chain) * dm + idx % dm;
  effective[off] = uc;
  effective[off + batch * dm] = dc;
  if (!finite_z(uc) || !finite_z(dc))
    error(err, 301, chain, -1, group);
}
__global__ void effective_mean_kernel(const Z *ops, const Z *dn, int d,
                                      int batch, Z *vev, DeviceError *err) {
  if (block_failed(err))
    return;
  int chain = blockIdx.x, group = blockIdx.y, tid = threadIdx.x;
  size_t dm = size_t(d) * d;
  Z value = z(0);
  const Z *a = ops + (2 * size_t(group) * batch + chain) * dm;
  const Z *b = dn + chain * dm;
  for (size_t k = tid; k < dm; k += blockDim.x)
    value = add(value, mul(a[k], b[k / d + size_t(d) * (k % d)]));
  value = corr_block_sum(value);
  if (!tid) {
    vev[group * batch + chain] = value;
    if (!finite_z(value))
      error(err, 302, chain, -1, group);
  }
}
inline void cache_effective(Context &c, const dq_cuda_tables &t,
                            CorrelatorWorkspace &w, int slot, const Z *up,
                            const Z *dn) {
  if (slot < 0 || slot >= w.endpoints)
    throw std::invalid_argument("effective endpoint slot");
  effective_matrix_kernel<<<(4 * w.mat + 127) / 128, 128, 0, c.stream>>>(
      t, up, dn, w.batch, w.op(slot, 0, 0), c.err);
  launch_check();
  effective_mean_kernel<<<dim3(w.batch, 4), 128, 0, c.stream>>>(
      w.op(slot, 0, 0), dn, 2 * t.n, w.batch, w.mean(slot, 0), c.err);
  launch_check();
}
__device__ inline Z corr_band(const Z *a, const dq_cuda_tables &t, int r, int c,
                              int ell, int off, int tr, bool metric = false) {
  int orb = r / 2, src = orb + (tr ? off : -off), base = tr ? orb : orb - off;
  if (src < 0 || src >= t.n || base < 0 || base >= t.n - off)
    return z(0);
  int rr = 2 * src + (r & 1);
  return scale(mel(a, 2 * t.n, rr, c), t.harm[(3 * ell + off) * t.n + base] *
                                           (metric ? msj(rr) * msj(c) : 1.));
}
__global__ void corr_bilinear_kernel(dq_cuda_tables t, int batch, const Z *u1,
                                     const Z *d1, const Z *u2, const Z *d2,
                                     const Z *hu, const Z *hd, const Z *gu,
                                     const Z *gd, double *out,
                                     DeviceError *err) {
  int chain = blockIdx.x, ell = blockIdx.y, tid = threadIdx.x, d = 2 * t.n;
  if (chain >= batch || ell >= 3 || (ell == 2 && t.n < 3))
    return;
  if (block_failed(err))
    return;
  size_t offset = size_t(chain) * d * d;
  u1 += offset;
  d1 += offset;
  u2 += offset;
  d2 += offset;
  hu += offset;
  hd += offset;
  gu += offset;
  gd += offset;
  Z flip = z(0), current = z(0), o1 = z(0), o2 = z(0), conn = z(0);
  for (int off = 0; off <= (t.avg ? min(t.n - 1, ell) : 0); ++off)
    for (int tr = 0; tr <= (off != 0); ++tr)
      for (int k = tid; k < d * d; k += blockDim.x) {
        int r = k % d, c = k / d;
        flip = add(flip, add(mul(corr_band(gu, t, r, c, ell, off, !tr, true),
                                 corr_band(hd, t, c, r, ell, off, tr)),
                             mul(corr_band(gd, t, r, c, ell, off, !tr, true),
                                 corr_band(hu, t, c, r, ell, off, tr))));
        if (ell)
          current =
              add(current, add(mul(corr_band(gu, t, r, c, ell, off, !tr),
                                   corr_band(hd, t, c, r, ell, off, tr)),
                               mul(corr_band(gd, t, r, c, ell, off, !tr),
                                   corr_band(hu, t, c, r, ell, off, tr))));
      }
  for (int r = tid; r < d; r += blockDim.x) {
    double wr = t.harm[3 * ell * t.n + r / 2] * (ell == 2 ? 1. : msj(r));
    int ds = ell == 2 ? 1 : -1;
    o1 = add(o1, scale(add(mel(u1, d, r, r), scale(mel(d1, d, r, r), ds)), wr));
    o2 = add(o2, scale(add(mel(u2, d, r, r), scale(mel(d2, d, r, r), ds)), wr));
  }
  for (int k = tid; k < d * d; k += blockDim.x) {
    int r = k % d, c = k / d;
    double wr = t.harm[3 * ell * t.n + r / 2] * (ell == 2 ? 1. : msj(r));
    conn = add(conn, scale(add(mul(mel(gu, d, r, c), mel(hu, d, c, r)),
                               mul(mel(gd, d, r, c), mel(hd, d, c, r))),
                           wr * t.harm[3 * ell * t.n + c / 2] *
                               (ell == 2 ? 1. : msj(c))));
  }
  // Every lane participates in all five reductions; the only earlier exits
  // depend on block-uniform indices or the collective guard.
  flip = corr_block_sum(flip);
  current = corr_block_sum(current);
  o1 = corr_block_sum(o1);
  o2 = corr_block_sum(o2);
  conn = corr_block_sum(conn);
  Z density = add(mul(o1, o2), conn);
  if (!finite_z(flip) || !finite_z(current) || !finite_z(o1) || !finite_z(o2) ||
      !finite_z(conn) || !finite_z(density))
    error(err, 303, chain, -1, ell);
  if (block_failed(err))
    return;
  if (tid)
    return;
  out += 60 * chain;
  out[ell] = cuCreal(flip) / (t.avg ? 2 * ell + 1 : 1);
  if (ell)
    out[2 + ell] = cuCreal(current) / (t.avg ? 2 * ell + 1 : 1);
  out[5 + ell] = cuCreal(density);
  out[25 + ell] = cuCreal(o2);
  out[45 + ell] = cuCreal(o1);
}
__global__ void tensor_metric_kernel(int d, size_t count, const Z *green, Z *zz) {
  size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
  if (i >= count)
    return;
  int r = i % d, c = (i / d) % d;
  zz[i] = scale(green[i], msj(r) * msj(c));
}
__global__ void tensor_prepare_kernel(dq_cuda_tables t, int batch,
                                      const Z *green, const Z *hole,
                                      Z *yg, Z *yh, int ell, int off,
                                      int tr) {
  size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x,
         dm = size_t(4) * t.n * t.n;
  if (i >= batch * dm)
    return;
  int d = 2 * t.n, r = i % d, c = (i % dm) / d;
  size_t base = i / dm * dm;
  yg[i] = corr_band(green + base, t, r, c, ell, off, !tr, true);
  yh[i] = corr_band(hole + base, t, r, c, ell, off, tr);
}
__global__ void tensor_reduce_kernel(int d, int batch, int ell, double divisor,
                                     const Z *base, const Z *l0, const Z *m0,
                                     const Z *ll, double *out,
                                     DeviceError *err) {
  int chain = blockIdx.x, tid = threadIdx.x;
  if (chain >= batch)
    return;
  if (block_failed(err))
    return;
  size_t dm = size_t(d) * d, offset = chain * dm;
  Z v = z(0);
  for (size_t k = tid; k < dm; k += blockDim.x) {
    size_t kt = k / d + d * (k % d);
    if (!ell)
      v = sub(v, mul(base[offset + k], base[offset + kt]));
    else
      v = sub(v, scale(add(mul(ll[offset + k], base[offset + kt]),
                           mul(l0[offset + k], m0[offset + kt])),
                       .5));
  }
  if (!tid) {
    Z tr = z(0), a = z(0), b = z(0), c = z(0);
    for (int r = 0; r < d; ++r) {
      size_t k = offset + r + d * r;
      tr = add(tr, base[k]);
      if (ell) {
        a = add(a, l0[k]);
        b = add(b, m0[k]);
        c = add(c, ll[k]);
      }
    }
    v = add(v, ell ? scale(add(mul(a, b), mul(c, tr)), .5) : mul(tr, tr));
  }
  v = corr_block_sum(v);
  if (!finite_z(v))
    error(err, 303, chain, -1, 8 + ell);
  if (!tid)
    out[60 * chain + 8 + ell] += v.x / divisor;
}
constexpr int HIGHER_CH = 7; // hook_21, t3, dt3, hook_31, t4, dt4, t5
__global__ void hook_metric_kernel(int d, size_t count, const Z *green, Z *g_ltz) {
  size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x;
  if (i >= count)
    return;
  int r = i % d;
  g_ltz[i] = scale(green[i], msj(r));
}
__global__ void hook_prepare_kernel(dq_cuda_tables t, int batch, const Z *green,
                                    Z *yg_rtz, Z *yg_raw, int off, int tr) {
  size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x,
         dm = size_t(4) * t.n * t.n;
  if (i >= batch * dm)
    return;
  int d = 2 * t.n, r = i % d, c = (i % dm) / d;
  size_t base = i / dm * dm;
  Z v = corr_band(green + base, t, r, c, 1, off, !tr, false);
  yg_raw[i] = v;
  yg_rtz[i] = scale(v, msj(c));
}
__global__ void higher_l0_reduce_kernel(int n, int batch, const Z *m00,
                                        const Z *m2, const Z *m3, Z *e_buf,
                                        Z *hess, Z *v_buf, Z *dots_buf,
                                        double *higher_out, DeviceError *err) {
  int chain = blockIdx.x, tid = threadIdx.x;
  if (chain >= batch)
    return;
  if (block_failed(err))
    return;
  int d = 2 * n;
  size_t dm = size_t(d) * d, off = chain * dm;
  Z p2 = z(0), p3 = z(0), p4 = z(0), p5 = z(0);
  for (size_t k = tid; k < dm; k += blockDim.x) {
    size_t kt = k / d + d * (k % d);
    Z a = m00[off + k], at = m00[off + kt];
    p2 = add(p2, mul(a, at));
    Z b = m2[off + k];
    p3 = add(p3, mul(b, at));
    if (n >= 4)
      p4 = add(p4, mul(b, m2[off + kt]));
    if (n >= 5)
      p5 = add(p5, mul(m3[off + k], m2[off + kt]));
  }
  p2 = corr_block_sum(p2);
  p3 = corr_block_sum(p3);
  if (n >= 4)
    p4 = corr_block_sum(p4);
  if (n >= 5)
    p5 = corr_block_sum(p5);
  __shared__ int need_hess;
  __shared__ Z s_e[5];
  if (!tid) {
    Z p1 = z(0);
    for (int r = 0; r < d; ++r)
      p1 = add(p1, m00[off + r + d * r]);
    Z p1_2 = mul(p1, p1);
    Z p1_3 = mul(p1_2, p1);
    Z e1 = p1;
    Z e2 = scale(sub(p1_2, p2), 0.5);
    Z e3 = scale(add(sub(p1_3, scale(mul(p1, p2), 3.)), scale(p3, 2.)), 1. / 6.);
    Z e4 = z(0), e5 = z(0);
    double ap1 = absv(p1), ap2 = absv(p2), ap3 = absv(p3);
    double ap1_2 = ap1 * ap1, ap1_3 = ap1_2 * ap1;
    int flag = !finite_z(e1) || !finite_z(e2) || !finite_z(e3) ||
               (ap1_3 + 3. * ap1 * ap2 + 2. * ap3 > 1e4 * (6. * absv(e3) + 1e-30));
    if (n >= 4) {
      Z p1_4 = mul(p1_2, p1_2);
      Z p2_2 = mul(p2, p2);
      e4 = scale(
          sub(add(add(sub(p1_4, scale(mul(p1_2, p2), 6.)), scale(mul(p1, p3), 8.)),
                  scale(p2_2, 3.)),
              scale(p4, 6.)),
          1. / 24.);
      double ap4 = absv(p4), ap1_4 = ap1_2 * ap1_2;
      double s4 = ap1_4 + 6. * ap1_2 * ap2 + 8. * ap1 * ap3 + 3. * ap2 * ap2 + 6. * ap4;
      flag = flag || !finite_z(e4) || (s4 > 1e4 * (24. * absv(e4) + 1e-30));
      if (n >= 5) {
        Z p1_5 = mul(p1_4, p1);
        Z tA = sub(p1_5, scale(mul(p1_3, p2), 10.));
        Z tB = add(scale(mul(p1_2, p3), 20.), scale(mul(p1, p2_2), 15.));
        Z tC = add(scale(mul(p1, p4), 30.), scale(mul(p2, p3), 20.));
        e5 = scale(add(sub(add(tA, tB), tC), scale(p5, 24.)), 1. / 120.);
        double ap5 = absv(p5);
        double s5 = ap1_4 * ap1 + 10. * ap1_3 * ap2 + 20. * ap1_2 * ap3 +
                    15. * ap1 * ap2 * ap2 + 30. * ap1 * ap4 + 20. * ap2 * ap3 +
                    24. * ap5;
        flag = flag || !finite_z(e5) || (s5 > 1e4 * (120. * absv(e5) + 1e-30));
      }
    }
    s_e[0] = e1;
    s_e[1] = e2;
    s_e[2] = e3;
    s_e[3] = e4;
    s_e[4] = e5;
    need_hess = flag;
  }
  __syncthreads();
  if (need_hess) {
    // Unitary Householder Hessenberg reduction H = Q^H M Q + exact degree-5
    // cofactor ring-buffer recurrence eliminates near-node Newton cancellation.
    Z *h = hess + off;
    Z *v = v_buf + off;
    Z *dots = dots_buf + off;
    for (size_t k = tid; k < dm; k += blockDim.x)
      h[k] = m00[off + k];
    __syncthreads();
    for (int col = 0; col < d - 2; ++col) {
      int m = d - 1 - col;
      double norm = block_frob(m, [&](int i) { return h[(col + 1 + i) + d * col]; });
      if (norm > 0. && isfinite(norm)) {
        Z x0 = h[(col + 1) + d * col];
        double ax0 = absv(x0);
        Z phase = ax0 == 0. ? z(1.) : z(x0.x / ax0, x0.y / ax0);
        Z alpha = scale(phase, -norm);
        for (int i = tid; i < m; i += blockDim.x)
          v[i] = i == 0 ? sub(x0, alpha) : h[(col + 1 + i) + d * col];
        __syncthreads();
        double vn = block_frob(m, [&](int i) { return v[i]; });
        if (vn > 0. && isfinite(vn)) {
          for (int i = tid; i < m; i += blockDim.x)
            v[i] = z(v[i].x / vn, v[i].y / vn);
          __syncthreads();
          if (!tid)
            h[(col + 1) + d * col] = alpha;
          for (int i = 1 + tid; i < m; i += blockDim.x)
            h[(col + 1 + i) + d * col] = z(0);
          // Left Householder update on columns col+1 .. d-1
          for (int j = col + 1 + tid; j < d; j += blockDim.x) {
            Z s = z(0);
            for (int i = 0; i < m; ++i)
              s = add(s, mul(conjz(v[i]), h[(col + 1 + i) + d * j]));
            dots[j] = scale(s, 2.);
          }
          __syncthreads();
          int ncols = d - 1 - col;
          for (int p = tid; p < m * ncols; p += blockDim.x) {
            int i = p % m, j = col + 1 + p / m;
            h[(col + 1 + i) + d * j] = sub(h[(col + 1 + i) + d * j], mul(v[i], dots[j]));
          }
          __syncthreads();
          // Right Householder update on all rows 0 .. d-1
          for (int i = tid; i < d; i += blockDim.x) {
            Z s = z(0);
            for (int j = 0; j < m; ++j)
              s = add(s, mul(h[i + d * (col + 1 + j)], v[j]));
            dots[i] = scale(s, 2.);
          }
          __syncthreads();
          for (int p = tid; p < d * m; p += blockDim.x) {
            int i = p % d, j = p / d;
            h[i + d * (col + 1 + j)] = sub(h[i + d * (col + 1 + j)], mul(dots[i], conjz(v[j])));
          }
          __syncthreads();
        }
      }
    }
    if (!tid) {
      int rmax = n < 5 ? n : 5;
      Z pk[6][6];
      for (int r = 0; r < 6; ++r)
        pk[0][r] = r == 0 ? z(1.) : z(0);
      for (int k = 1; k <= d; ++k) {
        const Z *prev = pk[(k - 1) % 6];
        Z cur[6];
        cur[0] = prev[0];
        Z diag = h[(k - 1) + d * (k - 1)];
        for (int r = 1; r <= rmax; ++r)
          cur[r] = add(prev[r], mul(diag, prev[r - 1]));
        Z subprod = z(1.);
        for (int i = k - 1; i >= 1; --i) {
          int deg = k - i + 1;
          if (deg > rmax)
            break;
          subprod = mul(subprod, scale(h[i + d * (i - 1)], -1.));
          Z coeff = mul(subprod, h[(i - 1) + d * (k - 1)]);
          const Z *pi = pk[(i - 1) % 6];
          for (int r = deg; r <= rmax; ++r)
            cur[r] = add(cur[r], mul(coeff, pi[r - deg]));
        }
        for (int r = 0; r <= rmax; ++r)
          pk[k % 6][r] = cur[r];
      }
      for (int r = 0; r < rmax; ++r)
        s_e[r] = pk[d % 6][r + 1];
    }
  }
  if (!tid) {
    Z e1 = s_e[0], e2 = s_e[1], e3 = s_e[2], e4 = s_e[3], e5 = s_e[4];
    e_buf[3 * chain + 0] = e1;
    e_buf[3 * chain + 1] = e2;
    e_buf[3 * chain + 2] = e3;
    if (!finite_z(e1) || !finite_z(e2) || !finite_z(e3))
      error(err, 307, chain, -1, 1);
    higher_out[HIGHER_CH * chain + 1] += 0.5 * e3.x;
    if (n >= 4) {
      if (!finite_z(e4))
        error(err, 307, chain, -1, 4);
      higher_out[HIGHER_CH * chain + 4] += 0.5 * e4.x;
      if (n >= 5) {
        if (!finite_z(e5))
          error(err, 307, chain, -1, 6);
        higher_out[HIGHER_CH * chain + 6] += 0.5 * e5.x;
      }
    }
  }
}
__global__ void higher_dt_reduce_kernel(int n, int batch, double divisor,
                                        const Z *m00, const Z *m2, const Z *m3,
                                        const Z *l0, const Z *m0, const Z *ll,
                                        const Z *mm_l0, const Z *mm_m0,
                                        const Z *m2_l0, const Z *m2_m0,
                                        const Z *e_buf, double *higher_out,
                                        DeviceError *err) {
  int chain = blockIdx.x, tid = threadIdx.x;
  if (chain >= batch)
    return;
  if (block_failed(err))
    return;
  int d = 2 * n;
  size_t dm = size_t(d) * d, off = chain * dm;
  Z c1 = z(0), c2 = z(0), c3 = z(0), a1 = z(0), b1 = z(0);
  Z d00 = z(0), d10 = z(0), d01 = z(0), d11 = z(0), d20 = z(0), d02 = z(0);
  for (size_t k = tid; k < dm; k += blockDim.x) {
    size_t kt = k / d + d * (k % d);
    Z b0 = m00[off + k], b2 = m2[off + k];
    Z llt = ll[off + kt], l0t = l0[off + kt], m0t = m0[off + kt];
    Z l0k = l0[off + k], mlk = mm_l0[off + k];
    c1 = add(c1, mul(b0, llt));
    c2 = add(c2, mul(b2, llt));
    a1 = add(a1, mul(b0, l0t));
    b1 = add(b1, mul(b0, m0t));
    d00 = add(d00, mul(l0k, m0t));
    d10 = add(d10, mul(mlk, m0t));
    d01 = add(d01, mul(l0k, mm_m0[off + kt]));
    if (n >= 5) {
      c3 = add(c3, mul(m3[off + k], llt));
      d11 = add(d11, mul(mlk, mm_m0[off + kt]));
      d20 = add(d20, mul(m2_l0[off + k], m0t));
      d02 = add(d02, mul(l0k, m2_m0[off + kt]));
    }
  }
  c1 = corr_block_sum(c1);
  c2 = corr_block_sum(c2);
  a1 = corr_block_sum(a1);
  b1 = corr_block_sum(b1);
  d00 = corr_block_sum(d00);
  d10 = corr_block_sum(d10);
  d01 = corr_block_sum(d01);
  if (n >= 5) {
    c3 = corr_block_sum(c3);
    d11 = corr_block_sum(d11);
    d20 = corr_block_sum(d20);
    d02 = corr_block_sum(d02);
  }
  if (!tid) {
    Z c0 = z(0), a0 = z(0), b0 = z(0), a2 = z(0), b2 = z(0);
    for (int r = 0; r < d; ++r) {
      size_t k = off + r + d * r;
      c0 = add(c0, ll[k]);
      a0 = add(a0, l0[k]);
      b0 = add(b0, m0[k]);
      if (n >= 5) {
        a2 = add(a2, m2_l0[k]);
        b2 = add(b2, m2_m0[k]);
      }
    }
    Z e1 = e_buf[3 * chain + 0], e2 = e_buf[3 * chain + 1], e3 = e_buf[3 * chain + 2];
    Z q0 = sub(mul(a0, b0), d00);
    Z q1 = sub(sub(add(mul(a1, b0), mul(a0, b1)), d10), d01);
    Z dt3 = sub(add(add(sub(mul(e2, c0), mul(e1, c1)), c2), mul(e1, q0)), q1);
    if (!finite_z(dt3))
      error(err, 307, chain, -1, 2);
    higher_out[HIGHER_CH * chain + 2] += 0.5 * dt3.x / divisor;
    if (n >= 5) {
      Z q2 = sub(sub(sub(add(add(mul(a2, b0), mul(a1, b1)), mul(a0, b2)), d20), d11), d02);
      Z dt4 = add(
          sub(add(sub(add(sub(mul(e3, c0), mul(e2, c1)), mul(e1, c2)), c3),
                  mul(e2, q0)),
              mul(e1, q1)),
          q2);
      if (!finite_z(dt4))
        error(err, 307, chain, -1, 5);
      higher_out[HIGHER_CH * chain + 5] += 0.5 * dt4.x / divisor;
    }
  }
}
__global__ void higher_hook_reduce_kernel(int n, int batch, double divisor,
                                          const Z *m00, const Z *m2,
                                          const Z *h10, const Z *h01,
                                          const Z *h11, const Z *mm_h10,
                                          const Z *mm_h01, const Z *e_buf,
                                          double *higher_out,
                                          DeviceError *err) {
  int chain = blockIdx.x, tid = threadIdx.x;
  if (chain >= batch)
    return;
  if (block_failed(err))
    return;
  int d = 2 * n;
  size_t dm = size_t(d) * d, off = chain * dm;
  Z hc1 = z(0), hc2 = z(0), ha1 = z(0), hb1 = z(0);
  Z hd00 = z(0), hd10 = z(0), hd01 = z(0);
  for (size_t k = tid; k < dm; k += blockDim.x) {
    size_t kt = k / d + d * (k % d);
    Z b0 = m00[off + k];
    Z h11t = h11[off + kt], h01t = h01[off + kt], h10k = h10[off + k];
    hc1 = add(hc1, mul(b0, h11t));
    hd00 = add(hd00, mul(h10k, h01t));
    if (n >= 4) {
      hc2 = add(hc2, mul(m2[off + k], h11t));
      ha1 = add(ha1, mul(b0, h10[off + kt]));
      hb1 = add(hb1, mul(b0, h01t));
      hd10 = add(hd10, mul(mm_h10[off + k], h01t));
      hd01 = add(hd01, mul(h10k, mm_h01[off + kt]));
    }
  }
  hc1 = corr_block_sum(hc1);
  hd00 = corr_block_sum(hd00);
  if (n >= 4) {
    hc2 = corr_block_sum(hc2);
    ha1 = corr_block_sum(ha1);
    hb1 = corr_block_sum(hb1);
    hd10 = corr_block_sum(hd10);
    hd01 = corr_block_sum(hd01);
  }
  if (!tid) {
    Z hc0 = z(0), ha0 = z(0), hb0 = z(0);
    for (int r = 0; r < d; ++r) {
      size_t k = off + r + d * r;
      hc0 = add(hc0, h11[k]);
      ha0 = add(ha0, h10[k]);
      hb0 = add(hb0, h01[k]);
    }
    Z e1 = e_buf[3 * chain + 0], e2 = e_buf[3 * chain + 1];
    Z q0 = sub(mul(ha0, hb0), hd00);
    Z h21 = add(sub(mul(e1, hc0), hc1), q0);
    if (!finite_z(h21))
      error(err, 307, chain, -1, 0);
    higher_out[HIGHER_CH * chain + 0] += 0.5 * h21.x / divisor;
    if (n >= 4) {
      Z q1 = sub(sub(add(mul(ha1, hb0), mul(ha0, hb1)), hd10), hd01);
      Z h31 = sub(add(add(sub(mul(e2, hc0), mul(e1, hc1)), hc2), mul(e1, q0)), q1);
      if (!finite_z(h31))
        error(err, 307, chain, -1, 3);
      higher_out[HIGHER_CH * chain + 3] += 0.5 * h31.x / divisor;
    }
  }
}
__global__ void higher_finite_kernel(const double *out, int batch,
                                     DeviceError *err) {
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k < HIGHER_CH * batch && !isfinite(out[k]))
    error(err, 307, k / HIGHER_CH, -1, k % HIGHER_CH);
}
__global__ void bubble_prepare_kernel(dq_cuda_tables t, int batch, const Z *up,
                                      const Z *dn, int vr, int vc, Z *lhs,
                                      Z *rhs) {
  size_t i = blockIdx.x * size_t(blockDim.x) + threadIdx.x,
         n2 = size_t(t.n) * t.n, per = size_t(t.modes) * n2;
  if (i >= batch * per)
    return;
  // Decompose each destination independently so both outputs are contiguous
  // across a warp, even though lhs and rhs have different leading dimensions.
  int chain = i / per, mode_l = i % per % t.modes;
  size_t ab_l = (i % per) / t.modes;
  int aa_l = ab_l / t.n, bb_l = ab_l % t.n, d = 2 * t.n;
  const double *coeff_l = t.pair + mode_l * t.n;
  const int *idx_l = t.partner + mode_l * t.n;
  lhs[i] =
      scale(dn[size_t(chain) * d * d + 2 * idx_l[aa_l] + 1 - vr +
               size_t(d) * (2 * bb_l + 1 - vc)],
            coeff_l[aa_l]);
  int mode_r = (i % per) / n2;
  size_t ab_r = i % n2;
  int aa_r = ab_r / t.n, bb_r = ab_r % t.n;
  const double *coeff_r = t.pair + mode_r * t.n;
  const int *idx_r = t.partner + mode_r * t.n;
  rhs[i] = scale(
      up[size_t(chain) * d * d + 2 * aa_r + vr + size_t(d) * (2 * idx_r[bb_r] + vc)],
      coeff_r[bb_r]);
}
constexpr int bubble_tile=16;
__global__ void bubble_small_product(int modes,int depth,const Z* left,const Z* right,
                                     Z* out,bool accumulate) {
  __shared__ Z product[bubble_tile*bubble_tile];
  int row=blockIdx.y*bubble_tile,col=blockIdx.z*bubble_tile;
  int rows=min(bubble_tile,modes-row),cols=min(bubble_tile,modes-col);
  size_t start=size_t(blockIdx.x)*modes*depth;
  small_complex_mma(rows,cols,depth,left+start+row,modes,false,right+start+size_t(col)*depth,
                    depth,false,product,bubble_tile);
  out+=size_t(blockIdx.x)*modes*modes+row+size_t(col)*modes;
  for(int idx=threadIdx.x;idx<rows*cols;idx+=blockDim.x) {
    int local_row=idx%rows,local_col=idx/rows,pos=local_row+modes*local_col;
    Z value=product[local_row+bubble_tile*local_col];
    out[pos]=accumulate?add(out[pos],value):value;
  }
}
inline void bubble(Context &c, const dq_cuda_tables &t, CorrelatorWorkspace &w,
                   const Z *up, const Z *dn, Z *out) {
  for (int vr = 0; vr < 2; ++vr)
    for (int vc = 0; vc < 2; ++vc) {
      bubble_prepare_kernel<<<(size_t(w.batch) * t.modes * t.n * t.n + 127) /
                                  128,
                              128, 0, c.stream>>>(t, w.batch, up, dn, vr, vc,
                                                  w.lhs, w.rhs);
      launch_check();
      bool accumulate=vr!=0 || vc!=0;
      if (fused_frame(t.n)) {
        int tiles=(t.modes+bubble_tile-1)/bubble_tile;
        bubble_small_product<<<dim3(w.batch,tiles,tiles),128,0,c.stream>>>(
            t.modes,t.n*t.n,w.lhs,w.rhs,out,accumulate);
        launch_check();
      } else {
        gemm(c,CUBLAS_OP_N,CUBLAS_OP_N,t.modes,t.modes,t.n*t.n,w.lhs,w.rhs,out,
             w.batch,1.,accumulate?1.:0.);
      }
    }
}
__global__ void corr_quartic_kernel(dq_cuda_tables t, int batch, const Z *v1,
                                    const Z *v2, const Z *products, const Z *gt,
                                    const Z *lt, double *out,
                                    DeviceError *err) {
  if (block_failed(err))
    return;
  int chain = blockIdx.x, index = blockIdx.y, row = index == 9 ? 3 : index / 3,
      col = index == 9 ? 3 : index % 3, d = 2 * t.n, tid = threadIdx.x;
  size_t dm = size_t(d) * d, mat = dm * batch;
  Z value = z(0);
  for (size_t k = tid; k < dm; k += blockDim.x) {
    size_t kt = k / d + d * (k % d);
    value =
        add(value, add(mul(products[(2 * row) * mat + chain * dm + k],
                           products[(8 + 2 * col) * mat + chain * dm + kt]),
                       mul(products[(2 * row + 1) * mat + chain * dm + k],
                           products[(9 + 2 * col) * mat + chain * dm + kt])));
  }
  int row_group = row == 3 ? 0 : row, col_group = col == 3 ? 0 : col;
  int row_begin = corr_group_begin(t, row_group);
  int col_begin = corr_group_begin(t, col_group);
  int row_count = corr_group_begin(t, row_group + 1) - row_begin;
  int col_count = corr_group_begin(t, col_group + 1) - col_begin;
  for (int k = tid; k < row_count * col_count; k += blockDim.x) {
    int a = row_begin + k % row_count, b = col_begin + k / row_count;
    Z v = mul(gt[size_t(chain) * t.modes * t.modes + a + t.modes * b],
              lt[size_t(chain) * t.modes * t.modes + b + t.modes * a]);
    value = add(value, scale(v, row == 3 ? t.stress[a] * t.stress[b] : 1.));
  }
  if (!tid)
    value = add(value, mul(v2[row * batch + chain], v1[col * batch + chain]));
  value = corr_block_sum(value);
  if (!finite_z(value))
    error(err, 303, chain, -1, 10 + index);
  if (!tid) {
    out[60 * chain + 10 + index] = value.x;
    if (row == col) {
      int idx = row == 3 ? 19 : 10 + row;
      out[60 * chain + 20 + idx] = cuCreal(v2[row * batch + chain]);
      out[60 * chain + 40 + idx] = cuCreal(v1[row * batch + chain]);
    }
  }
}
__global__ void corr_finite_kernel(const double *out, int batch,
                                   DeviceError *err) {
  int k = blockIdx.x * blockDim.x + threadIdx.x;
  if (k < 60 * batch && !isfinite(out[k]))
    error(err, 303, k / 60, -1, k % 60);
}

// Four effective operators share each Green matrix. For small matrices keep
// that operand in shared memory and consume it directly in the complex MMA
// helper; no secondary staging tile or per-operator launch is needed.
__global__ void corr_products_shared_kernel(int d, int batch, const Z *ops1,
                                            const Z *ops2, const Z *hu, const Z *hd,
                                            const Z *gu, const Z *gd, Z *products,
                                            DeviceError *err) {
  if (block_failed(err)) return;
  extern __shared__ Z green[];
  size_t dm = size_t(d) * d, mat = dm * batch, offset = blockIdx.x * dm;
  for (int type = 0; type < 4; ++type) {
    const Z *source = type == 0 ? gd : type == 1 ? gu : type == 2 ? hd : hu;
    for (size_t i = threadIdx.x; i < dm; i += blockDim.x)
      green[i] = source[offset + i];
    __syncthreads();
    const Z *operators = type < 2 ? ops2 : ops1;
    int species = type & 1, first = type < 2 ? 0 : 8;
    for (int op = 0; op < 4; ++op) {
      const Z *a = operators + (2 * op + species) * mat + offset;
      Z *out = products + (first + 2 * op + species) * mat + offset;
      small_complex_mma(d, d, d, a, d, false, green, d, false, out, d);
    }
    // The helper's closing barrier also protects the next shared Green load.
  }
}
inline void correlate(Context &c, const dq_cuda_tables &t,
                      CorrelatorWorkspace &w, int slot1, int slot2, const Z *u1,
                      const Z *d1, const Z *u2, const Z *d2, const Z *hu,
                      const Z *hd, const Z *gu, const Z *gd, double *out,
                      double *higher_out = nullptr) {
  int d = 2 * t.n;
  auto product = [&](const Z *left,const Z *right,Z *dest) {
    transport_product(c,t.n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,d,left,right,dest,w.batch);
  };
  cuda_check(
      cudaMemsetAsync(out, 0, size_t(w.batch) * 60 * sizeof(double), c.stream));
  if (higher_out)
    cuda_check(cudaMemsetAsync(higher_out, 0,
                               size_t(w.batch) * HIGHER_CH * sizeof(double),
                               c.stream));
  corr_bilinear_kernel<<<dim3(w.batch, 3), 128, 0, c.stream>>>(
      t, w.batch, u1, d1, u2, d2, hu, hd, gu, gd, out, c.err);
  launch_check();
  // Higher-order spin-raising channels reuse w.products[0..14] before the
  // pairing quartic contractions below overwrite w.products[0..15].
  Z *m2 = w.products + 0 * w.mat;
  Z *m3 = w.products + 1 * w.mat;
  Z *mm_l0 = w.products + 2 * w.mat;
  Z *mm_m0 = w.products + 3 * w.mat;
  Z *m2_l0 = w.products + 4 * w.mat;
  Z *m2_m0 = w.products + 5 * w.mat;
  Z *g_ltz = w.products + 6 * w.mat;
  Z *yg_rtz = w.products + 7 * w.mat;
  Z *yg_raw = w.products + 8 * w.mat;
  Z *h10 = w.products + 9 * w.mat;
  Z *h01 = w.products + 10 * w.mat;
  Z *h11 = w.products + 11 * w.mat;
  Z *mm_h10 = w.products + 12 * w.mat;
  Z *mm_h01 = w.products + 13 * w.mat;
  Z *e_buf = w.products + 14 * w.mat;
  Z *hess = w.products + 15 * w.mat;
  for (int spin = 0; spin < 2; ++spin) {
    const Z *green = spin ? gd : gu;
    const Z *hole = spin ? hu : hd;
    tensor_metric_kernel<<<(w.mat + 127) / 128, 128, 0, c.stream>>>(d, w.mat, green, w.zz);
    launch_check();
    product(w.zz, hole, w.base);
    tensor_reduce_kernel<<<w.batch, 128, 0, c.stream>>>(
        d, w.batch, 0, 1., w.base, w.l0, w.m0, w.ll, out, c.err);
    launch_check();
    if (higher_out && t.n >= 3) {
      product(w.base, w.base, m2);
      if (t.n >= 5)
        product(m2, w.base, m3);
      higher_l0_reduce_kernel<<<w.batch, 128, 0, c.stream>>>(
          t.n, w.batch, w.base, m2, m3, e_buf, hess, w.yg, w.yh, higher_out, c.err);
      launch_check();
      hook_metric_kernel<<<(w.mat + 127) / 128, 128, 0, c.stream>>>(
          d, w.mat, green, g_ltz);
      launch_check();
    }
    // The metric Green and unweighted product are invariant under the ell=1
    // band orientation and are reused for all magnetic components.
    constexpr int ell = 1;
    const double div1 = t.avg ? 2 * ell + 1 : 1;
    for (int off = 0; off <= (t.avg ? std::min(t.n - 1, ell) : 0); ++off)
      for (int tr = 0; tr <= (off != 0); ++tr) {
        tensor_prepare_kernel<<<(w.mat + 127) / 128, 128, 0, c.stream>>>(
            t, w.batch, green, hole, w.yg, w.yh, ell, off, tr);
        launch_check();
        product(w.yg, hole, w.l0);
        product(w.zz, w.yh, w.m0);
        product(w.yg, w.yh, w.ll);
        tensor_reduce_kernel<<<w.batch, 128, 0, c.stream>>>(
            d, w.batch, ell, div1, w.base, w.l0, w.m0, w.ll, out, c.err);
        launch_check();
        if (higher_out && t.n >= 3) {
          if (t.n >= 4) {
            product(w.base, w.l0, mm_l0);
            product(w.base, w.m0, mm_m0);
            if (t.n >= 5) {
              product(m2, w.l0, m2_l0);
              product(m2, w.m0, m2_m0);
            }
            higher_dt_reduce_kernel<<<w.batch, 128, 0, c.stream>>>(
                t.n, w.batch, div1, w.base, m2, m3, w.l0, w.m0, w.ll, mm_l0,
                mm_m0, m2_l0, m2_m0, e_buf, higher_out, c.err);
            launch_check();
          }
          hook_prepare_kernel<<<(w.mat + 127) / 128, 128, 0, c.stream>>>(
              t, w.batch, green, yg_rtz, yg_raw, off, tr);
          launch_check();
          product(yg_rtz, hole, h10);
          product(g_ltz, w.yh, h01);
          product(yg_raw, w.yh, h11);
          if (t.n >= 4) {
            product(w.base, h10, mm_h10);
            product(w.base, h01, mm_h01);
          }
          higher_hook_reduce_kernel<<<w.batch, 128, 0, c.stream>>>(
              t.n, w.batch, div1, w.base, m2, h10, h01, h11, mm_h10, mm_h01,
              e_buf, higher_out, c.err);
          launch_check();
        }
      }
  }
  if (higher_out) {
    higher_finite_kernel<<<(HIGHER_CH * w.batch + 127) / 128, 128, 0, c.stream>>>(
        higher_out, w.batch, c.err);
    launch_check();
  }
  bubble(c, t, w, gu, gd, w.gt);
  bubble(c, t, w, hu, hd, w.lt);
  size_t product_shared_bytes = size_t(d) * d * sizeof(Z);
  if (d <= 32 && shared_fits(c, corr_products_shared_kernel, product_shared_bytes)) {
    corr_products_shared_kernel<<<w.batch, 128, product_shared_bytes, c.stream>>>(
        d, w.batch, w.op(slot1, 0, 0), w.op(slot2, 0, 0), hu, hd, gu, gd,
        w.products, c.err);
    launch_check();
  } else {
    for (int op = 0; op < 4; ++op) {
      product(w.op(slot2, op, 0), gd,
           w.products + (2 * op) * w.mat);
      product(w.op(slot2, op, 1), gu,
           w.products + (2 * op + 1) * w.mat);
      product(w.op(slot1, op, 0), hd,
           w.products + (8 + 2 * op) * w.mat);
      product(w.op(slot1, op, 1), hu,
           w.products + (9 + 2 * op) * w.mat);
    }
  }
  corr_quartic_kernel<<<dim3(w.batch, 10), 128, 0, c.stream>>>(
      t, w.batch, w.mean(slot1, 0), w.mean(slot2, 0), w.products, w.gt, w.lt,
      out, c.err);
  launch_check();
  corr_finite_kernel<<<(60 * w.batch + 127) / 128, 128, 0, c.stream>>>(
      out, w.batch, c.err);
  launch_check();
}

// Initialize all four buffers to zero. The normalized mantissa is the common
// scale for numerator[chain][lag][60] and points[chain][time][20].
struct AccumulatorView {
  int batch, nlags, ntimes;
  double *weight_mant;
  int64_t *weight_exp;
  double *numerator;
  double *points;
  double *higher_num;
};
__device__ inline double corr_ldexp(double x, int64_t shift) {
  if (x == 0)
    return x;
  if (shift > INT_MAX)
    return copysign(INFINITY, x);
  if (shift < INT_MIN)
    return copysign(0., x);
  return ldexp(x, int(shift));
}
__global__ void begin_accumulation_kernel(AccumulatorView v,
                                          const double *weights,
                                          DeviceError *err) {
  if (block_failed(err))
    return;
  int chain = blockIdx.x, tid = threadIdx.x;
  __shared__ int64_t shift;
  if (!tid) {
    double weight = weights[chain], old = v.weight_mant[chain];
    int64_t olde = v.weight_exp[chain], newe = olde;
    double next = old;
    if (!isfinite(weight) || weight < 0) {
      error(err, 304, chain, -1, 0);
      shift = 0;
    } else {
      if (weight > 0) {
        int we;
        double wm = frexp(weight, &we);
        if (old == 0) {
          next = wm;
          newe = we;
        } else {
          double a = old, b = wm;
          int64_t ae = olde, be = we;
          if (be > ae) {
            double x = a;
            a = b;
            b = x;
            int64_t e = ae;
            ae = be;
            be = e;
          }
          if (be - ae >= -60) {
            int adjust;
            next = frexp(a + corr_ldexp(b, be - ae), &adjust);
            newe = ae + adjust;
          } else {
            next = a;
            newe = ae;
          }
        }
      }
      v.weight_mant[chain] = next;
      v.weight_exp[chain] = newe;
      shift = olde - newe;
    }
  }
  __syncthreads();
  for (int i = tid; i < v.nlags * 60; i += blockDim.x) {
    size_t k = size_t(chain) * v.nlags * 60 + i;
    v.numerator[k] = corr_ldexp(v.numerator[k], shift);
  }
  for (int i = tid; i < v.ntimes * 20; i += blockDim.x) {
    size_t k = size_t(chain) * v.ntimes * 20 + i;
    v.points[k] = corr_ldexp(v.points[k], shift);
  }
  if (v.higher_num) {
    for (int i = tid; i < v.nlags * HIGHER_CH; i += blockDim.x) {
      size_t k = size_t(chain) * v.nlags * HIGHER_CH + i;
      v.higher_num[k] = corr_ldexp(v.higher_num[k], shift);
    }
  }
}
inline void begin_accumulation(Context &c, AccumulatorView v,
                               const double *weights) {
  begin_accumulation_kernel<<<v.batch, 128, 0, c.stream>>>(v, weights, c.err);
  launch_check();
}
__device__ inline double corr_weighted(double value, double mant, int64_t shift,
                                       double factor) {
  if (value == 0 || mant == 0)
    return 0;
  int exponent;
  double m = frexp(value, &exponent);
  return corr_ldexp(m * mant * factor, shift + exponent);
}
__global__ void accumulate_pair_kernel(AccumulatorView v, const double *raw,
                                       const double *higher_raw,
                                       const double *weights, int lag,
                                       double inv_anchors, int point1,
                                       int point2, DeviceError *err) {
  if (atomicAdd(&err->code, 0) != 0)
    return;
  int chain = blockIdx.x, k = threadIdx.x;
  if (k >= 60)
    return;
  int we;
  double wm = frexp(weights[chain], &we);
  int64_t shift = int64_t(we) - v.weight_exp[chain];
  double term = corr_weighted(raw[60 * chain + k], wm, shift, inv_anchors);
  size_t idx = (size_t(chain) * v.nlags + lag) * 60 + k;
  double result = v.numerator[idx] + term;
  v.numerator[idx] = result;
  if (!isfinite(result))
    error(err, 305, chain, lag, k);
  if (v.higher_num && k < HIGHER_CH) {
    double hterm = corr_weighted(higher_raw[HIGHER_CH * chain + k], wm, shift, inv_anchors);
    size_t hidx = (size_t(chain) * v.nlags + lag) * HIGHER_CH + k;
    double hres = v.higher_num[hidx] + hterm;
    v.higher_num[hidx] = hres;
    if (!isfinite(hres))
      error(err, 308, chain, lag, k);
  }
  if (k < 20) {
    if (point1 >= 0) {
      idx = (size_t(chain) * v.ntimes + point1) * 20 + k;
      result = v.points[idx] +
               corr_weighted(raw[60 * chain + 40 + k], wm, shift, 1.);
      v.points[idx] = result;
      if (!isfinite(result))
        error(err, 306, chain, point1, k);
    }
    if (point2 >= 0) {
      idx = (size_t(chain) * v.ntimes + point2) * 20 + k;
      result = v.points[idx] +
               corr_weighted(raw[60 * chain + 20 + k], wm, shift, 1.);
      v.points[idx] = result;
      if (!isfinite(result))
        error(err, 306, chain, point2, k);
    }
  }
}
// Only the first pair containing an endpoint should pass its time index;
// every later occurrence passes -1. For start == end pass just point1.
inline void accumulate_pair(Context &c, AccumulatorView v, const double *raw,
                            const double *weights, int lag, double inv_anchors,
                            int point1 = -1, int point2 = -1,
                            const double *higher_raw = nullptr) {
  require(lag >= 0 && lag < v.nlags && point1 >= -1 && point1 < v.ntimes &&
              point2 >= -1 && point2 < v.ntimes &&
              !(point1 >= 0 && point1 == point2),
          "correlator accumulator index");
  require(std::isfinite(inv_anchors) && inv_anchors > 0,
          "correlator anchor weight");
  accumulate_pair_kernel<<<v.batch, 64, 0, c.stream>>>(
      v, raw, higher_raw, weights, lag, inv_anchors, point1, point2, c.err);
  launch_check();
}
} // namespace dqcuda
