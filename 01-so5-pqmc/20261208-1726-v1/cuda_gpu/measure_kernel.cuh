#pragma once
#include "cuda_common.cuh"

namespace dqcuda {
__device__ inline double msj(int r) { return (r & 1) ? -1. : 1.; }
__device__ inline Z mel(const Z *a, int d, int r, int c) {
  return a[r + size_t(d) * c];
}
__device__ inline Z mdn(const Z *u, int d, int r, int c) {
  return sub(z(r == c), scale(conjz(mel(u, d, c, r)), msj(r) * msj(c)));
}
// kind: 0 up, 1 down, 2 J(up-down), 3 J(I-up)J, 4 J(I-down)J.
__device__ inline Z mid_element(const Z *u, int d, int r, int c, int kind) {
  if (kind == 0)
    return mel(u, d, r, c);
  Z dn = mdn(u, d, r, c);
  if (kind == 1)
    return dn;
  if (kind == 2)
    return scale(sub(mel(u, d, r, c), dn), msj(r));
  return scale(sub(z(r == c), kind == 3 ? mel(u, d, r, c) : dn),
               msj(r) * msj(c));
}
__device__ inline Z mid_band(const Z *u, const dq_cuda_tables &t, int r, int c,
                             int kind, int ell, int off, int tr) {
  int orb = r / 2, src = orb + (tr ? off : -off), base = tr ? orb : orb - off;
  if (src < 0 || src >= t.n || base < 0 || base >= t.n - off)
    return z(0);
  return scale(mid_element(u, 2 * t.n, 2 * src + (r & 1), c, kind),
               t.harm[(3 * ell + off) * t.n + base]);
}
__device__ inline Z mid_charge(const Z *u, int d, int r, int c) {
  return add(add(mel(u, d, 2 * r, 2 * c), mel(u, d, 2 * r + 1, 2 * c + 1)),
             add(mdn(u, d, 2 * r, 2 * c), mdn(u, d, 2 * r + 1, 2 * c + 1)));
}
__global__ void midpoint_kernel(dq_cuda_tables t, const Z *rho, int batch,
                                double *out, double *angular,
                                DeviceError *err) {
  int chain = blockIdx.x, component = blockIdx.y, tid = threadIdx.x,
      d = 2 * t.n;
  if (chain >= batch)
    return;
  const Z *u = rho + size_t(chain) * d * d;
  Z result = z(0);
  if (component == 0) {
    for (int idx = tid; idx < t.quartets; idx += blockDim.x) {
      const int *ids = t.quart + 4 * idx;
      int a = ids[0], b = ids[1], c = ids[2], dd = ids[3];
      Z density = mul(mid_charge(u, d, c, a), mid_charge(u, d, dd, b)),
        pair = z(0);
      for (int vr = 0; vr < 2; ++vr)
        for (int vc = 0; vc < 2; ++vc) {
          density = sub(density, add(mul(mel(u, d, 2 * dd + vr, 2 * a + vc),
                                         mel(u, d, 2 * c + vc, 2 * b + vr)),
                                     mul(mdn(u, d, 2 * dd + vr, 2 * a + vc),
                                         mdn(u, d, 2 * c + vc, 2 * b + vr))));
          pair = add(pair, mul(mel(u, d, 2 * c + vr, 2 * a + vc),
                               mdn(u, d, 2 * dd + 1 - vr, 2 * b + 1 - vc)));
        }
      result =
          add(result, scale(sub(density, scale(pair, t.coupling)), t.cw[idx]));
    }
  } else if (component == 1) {
    for (int k = tid; k < d * d; k += blockDim.x) {
      int r = k % d, c = k / d;
      result = sub(result, scale(add(mul(mel(u, d, r, c), mel(u, d, c, r)),
                                     mul(mdn(u, d, r, c), mdn(u, d, c, r))),
                                 msj(r) * msj(c)));
    }
    if (tid == 0) {
      Z mean = z(0);
      for (int r = 0; r < d; ++r)
        mean = add(mean, mid_element(u, d, r, r, 2));
      result = add(result, add(mul(mean, mean), z(d)));
    }
    result = scale(result, 1. / (t.n * t.n));
  } else {
    int ell = component >= 8 ? component - 8 : (component - 2) % 3;
    bool perp = component >= 5 && component < 8, avg = t.avg && component < 8;
    int maxoff = avg ? min(t.n - 1, ell) : 0;
    for (int off = 0; off <= maxoff; ++off)
      for (int tr = 0; tr <= (off != 0); ++tr) {
        for (int k = tid; k < d * d; k += blockDim.x) {
          int r = k % d, c = k / d;
          result = add(
              result, add(mul(mid_band(u, t, r, c, perp ? 4 : 3, ell, off, !tr),
                              mid_band(u, t, c, r, 0, ell, off, tr)),
                          mul(mid_band(u, t, r, c, perp ? 3 : 4, ell, off, !tr),
                              mid_band(u, t, c, r, 1, ell, off, tr))));
        }
        if (!perp && tid == 0) {
          Z a = z(0), b = z(0);
          for (int r = 0; r < d; ++r) {
            a = add(a, mid_band(u, t, r, r, 2, ell, off, tr));
            b = add(b, mid_band(u, t, r, r, 2, ell, off, !tr));
          }
          result = add(result, mul(a, b));
        }
      }
    result = scale(result, 1. / ((avg ? 2 * ell + 1 : 1) * t.n * t.n));
  }
  if (!finite_z(result))
    error(err, 300, chain, -1, component);
  __shared__ double partial[128];
  partial[tid] = cuCreal(result);
  __syncthreads();
  for (int stride = 64; stride; stride /= 2) {
    if (tid < stride)
      partial[tid] += partial[tid + stride];
    __syncthreads();
  }
  if (!tid) {
    if (!isfinite(partial[0]))
      error(err, 300, chain, -1, component);
    if (component < 8)
      out[8 * chain + component] = partial[0];
    else
      angular[2 * chain + component - 8] = partial[0];
  }
}
inline size_t midpoint_workspace_bytes(int, int) { return 0; }
inline void midpoint(Context &c, const dq_cuda_tables &t, const Z *rho,
                     int batch, double *out, double *angular = nullptr) {
  midpoint_kernel<<<dim3(batch, angular ? 10 : 8), 128, 0, c.stream>>>(
      t, rho, batch, out, angular, c.err);
  launch_check();
}
} // namespace dqcuda
