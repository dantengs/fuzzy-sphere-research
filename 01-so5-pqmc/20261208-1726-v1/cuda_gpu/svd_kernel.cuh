#pragma once
#include "cuda_common.cuh"
#include <cfloat>
#include <cmath>

namespace dqcuda {
// Direct two-sided complex Householder reduction. No normal equations are
// formed: the real bidiagonal is diagonalized by implicit Golub--Kahan QR.
inline size_t svd_workspace_bytes(int n, int batch) {
  return n <= 48 ? sizeof(Z) : size_t(batch) * sizeof(Z) * (size_t(n)*n + 3*n);
}

__device__ inline double svd_shift(double a, double b, double c) {
  double sc = fmax(fabs(a), fmax(fabs(b), fabs(c)));
  if (sc == 0)
    return 0;
  a = fabs(a) / sc;
  b = fabs(b) / sc;
  c = fabs(c) / sc;
  double h = a * a + b * b + c * c;
  double disc = fast_hypot(a * a + b * b - c * c, 2 * b * c);
  return sc * (a * c / sqrt(0.5 * (h + disc)));
}

__device__ inline bool bidiagonal_qr(int n, double *d, double *e) {
  // e[0]=0 and e[j] is the superdiagonal connecting d[j-1],d[j].
  // LAPACK DBDSQR strategy: orient each unreduced block so |d[l]| >= |d[k]|,
  // apply Wilkinson shift whenever shift > sqrt(eps) * |d[l]| for cubic
  // convergence even at large condition numbers, and use the factored
  // Demmel-Kahan zero-shift step when shift <= sqrt(eps) * |d[l]| to preserve
  // full relative accuracy of tiny singular values.
  for (int k = n - 1; k >= 0; --k) {
    bool done = false;
    for (int it = 0; it < 256 * n + 32; ++it) {
      int l = k;
      bool cancel = false;
      const double defl_tol = it < 64 ? DBL_EPSILON : 8.0 * DBL_EPSILON;
      for (; l >= 0; --l) {
        if (l == 0 ||
            fabs(e[l]) <= defl_tol * (fabs(d[l - 1]) + fabs(d[l]))) {
          e[l] = 0;
          break;
        }
        if (d[l - 1] == 0) {
          cancel = true;
          break;
        }
      }
      if (cancel) {
        double c = 0, s = 1;
        for (int i = l; i <= k; ++i) {
          double f = s * e[i];
          e[i] *= c;
          if (f == 0)
            break;
          double g = d[i], h = fast_hypot(f, g);
          d[i] = h;
          c = g / h;
          s = -f / h;
        }
      }
      if (l == k) {
        d[k] = fabs(d[k]);
        done = true;
        break;
      }
      // Orient active block [l..k] so |d[l]| >= |d[k]| via B -> P B^T P
      // (orthogonal equivalence preserving all singular values identically).
      if (fabs(d[k]) > fabs(d[l])) {
        for (int i = 0; i < (k - l + 1) / 2; ++i) {
          double tmp = d[l + i];
          d[l + i] = d[k - i];
          d[k - i] = tmp;
        }
        for (int i = 0; i < (k - l) / 2; ++i) {
          double tmp = e[l + 1 + i];
          e[l + 1 + i] = e[k - i];
          e[k - i] = tmp;
        }
      }
      double lo = fabs(d[l]), mu = lo;
      for (int j = l + 1; j <= k; ++j) {
        double den = mu + fabs(e[j]);
        mu = den == 0 ? 0 : fabs(d[j]) * (mu / den);
        lo = fmin(lo, mu);
      }
      double shift = svd_shift(d[k - 1], e[k], d[k]);
      // Use the factored zero-shift step when shift^2/d[l]^2 <= eps or when a
      // much smaller interior singular value (lo < 1e-6 * shift) needs protection
      // before Wilkinson shifts are applied (capped at 32*n sweeps to prevent stalls).
      const bool protect_tiny = (it < 32 * n) && (lo < 1.0e-6 * shift);
      if (shift == 0 || shift <= 1.4901161193847656e-8 * fabs(d[l]) || protect_tiny) {
        // The factored zero-shift recurrence avoids the subtractive
        // cancellation of a generic implicit QR step at small sigma.
        double c = 1, oldc = 1, olds = 0;
        for (int j = l; j < k; ++j) {
          double aa = d[j] * c, bb = e[j + 1], rr = fast_hypot(aa, bb);
          c = rr == 0 ? 1 : aa / rr;
          double s = rr == 0 ? 0 : bb / rr;
          if (j > l)
            e[j] = olds * rr;
          aa = oldc * rr;
          bb = d[j + 1] * s;
          rr = fast_hypot(aa, bb);
          oldc = rr == 0 ? 1 : aa / rr;
          olds = rr == 0 ? 0 : bb / rr;
          d[j] = rr;
        }
        double h = d[k] * c;
        d[k] = h * oldc;
        e[k] = h * olds;
        e[l] = 0;
        if (!isfinite(d[k]) || !isfinite(e[k]))
          return false;
        continue;
      }
      double x = d[l];
      double f = x;
      if (shift != 0 && x != 0)
        f = (fabs(x) - shift) * (copysign(1.0, x) + shift / x);
      double c = 1, s = 1;
      for (int j = l; j < k; ++j) {
        int i = j + 1;
        double g = e[i], y = d[i], h = s * g;
        g *= c;
        double zz = fast_hypot(f, h);
        e[j] = zz;
        c = zz == 0 ? 1 : f / zz;
        s = zz == 0 ? 0 : h / zz;
        f = x * c + g * s;
        g = g * c - x * s;
        h = y * s;
        y *= c;
        zz = fast_hypot(f, h);
        d[j] = zz;
        c = zz == 0 ? 1 : f / zz;
        s = zz == 0 ? 0 : h / zz;
        f = c * g + s * y;
        x = c * y - s * g;
      }
      e[l] = 0;
      e[k] = f;
      d[k] = x;
      if (!isfinite(f) || !isfinite(x))
        return false;
    }
    if (!done)
      return false;
  }
  for (int i = 1; i < n; ++i) {
    double v = d[i];
    int j = i;
    while (j > 0 && d[j - 1] < v) {
      d[j] = d[j - 1];
      --j;
    }
    d[j] = v;
  }
  return true;
}

// Dot products for the left transformation use one warp per column. For the
// right transformation eight neighboring rows share a warp, with four lanes
// accumulating different columns of each row. Updates in both cases write
// contiguous column-major addresses across the CTA.
__device__ inline void svd_left(int n,int k,Z* a,const Z* v,Z* dots) {
    const int lane=threadIdx.x&31,warp=threadIdx.x/32;
    for(int j=k+1+warp;j<n;j+=blockDim.x/32) {
        Z s=z(0);
        for(int i=k+lane;i<n;i+=32) s=add(s,mul(conjz(v[i]),a[i+n*j]));
        s=z(warp_reduce<false>(s.x),warp_reduce<false>(s.y));
        if(!lane) dots[j]=s;
    }
    __syncthreads();
    const int rows=n-k,cols=n-k-1;
    for(int p=threadIdx.x;p<rows*cols;p+=blockDim.x) {
        int i=k+p%rows,j=k+1+p/rows;
        a[i+n*j]=sub(a[i+n*j],scale(mul(v[i],dots[j]),2.));
    }
    __syncthreads();
}

__device__ inline void svd_right(int n,int k,Z* a,const Z* v,Z* dots) {
    const int lane=threadIdx.x&31,warp=threadIdx.x/32;
    for(int first=k+1+8*warp;first<n;first+=8*(blockDim.x/32)) {
        int i=first+(lane&7);
        Z s=z(0);
        if(i<n) for(int j=k+1+lane/8;j<n;j+=4) s=add(s,mul(a[i+n*j],v[j]));
        for(int d=16;d>=8;d/=2) {
            s.x+=__shfl_down_sync(0xffffffffu,s.x,d);
            s.y+=__shfl_down_sync(0xffffffffu,s.y,d);
        }
        if(lane<8 && i<n) dots[i]=s;
    }
    __syncthreads();
    const int size=n-k-1;
    for(int p=threadIdx.x;p<size*size;p+=blockDim.x) {
        int i=k+1+p%size,j=k+1+p/size;
        a[i+n*j]=sub(a[i+n*j],scale(mul(dots[i],conjz(v[j])),2.));
    }
    __syncthreads();
}

// Reduce a column or conjugated row to its first coordinate. Reading the
// source twice permits exponent-safe normalization without a reciprocal.
template<bool Right>
__device__ inline double svd_reflector(int n,int k,const Z* a,Z* v) {
    const int start=Right?k+1:k;
    auto element=[=](int i) {
        return Right?conjz(a[k+n*(start+i)]):a[start+i+n*k];
    };
    double norm=block_frob(n-start,element);
    if(norm==0. || !isfinite(norm)) return norm;
    Z first=element(0);
    double abs_first=absv(first);
    Z phase=abs_first==0.?z(1.):z(first.x/abs_first,first.y/abs_first);
    Z alpha=scale(phase,-norm);
    for(int i=threadIdx.x;i<n-start;i+=blockDim.x)
        v[start+i]=i==0?sub(first,alpha):element(i);
    __syncthreads();
    double vn=block_frob(n-start,[=](int i){return v[start+i];});
    if(!(vn>0.) || !isfinite(vn)) return INFINITY;
    for(int i=start+threadIdx.x;i<n;i+=blockDim.x)
        v[i]=z(v[i].x/vn,v[i].y/vn);
    __syncthreads();
    return absv(alpha);
}

template<bool SharedMatrix,bool SharedVectors>
__global__ void svd_kernel(int n,const Z* inputs,double* output,Z* workspace,
                           DeviceError* err,int slice,const int* subset=nullptr,
                           const int* active=nullptr,int mask_period=0) {
    if(block_failed(err)) return;
    int b=blockIdx.x;
    // Masks are immutable throughout this launch. Every lane in a CTA takes
    // the same branch, before touching inputs, scratch or spectrum outputs.
#ifdef DQCUDA_PROFILE_CERTS
    profile_certificate(err,subset?(subset[b]?FallbackSvd:CertifiedWithoutSvd):UnconditionalSvd);
#endif
    if(subset && !subset[b]) return;
    if(active && !active[mask_period?b%mask_period:b]) return;
    const Z* input=inputs+size_t(b)*n*n;
    double* out=output+size_t(b)*n;
    if(n==1) {
        if(!threadIdx.x) {
            double s=hypot(input[0].x,input[0].y);
            if(!isfinite(s)) error(err,100,b,slice,0);
            else out[0]=s;
        }
        return;
    }
    extern __shared__ Z svd_shared[];
    size_t square=size_t(n)*n;
    Z* a;
    Z* v;
    if constexpr(SharedMatrix) {a=svd_shared;v=a+square;}
    else {
        a=workspace+size_t(b)*(square+3*n);
        v=SharedVectors?svd_shared:a+square;
    }
    Z* dots=v+n;
    double* d=reinterpret_cast<double*>(dots+n);
    double* e=d+n;
    double magnitude=0.;
    for(int i=threadIdx.x;i<n*n;i+=blockDim.x) {
        Z x=input[i];
        magnitude=finite_z(x)?fmax(magnitude,fmax(fabs(x.x),fabs(x.y))):INFINITY;
    }
    magnitude=block_max(magnitude);
    if(!isfinite(magnitude)) {if(!threadIdx.x) error(err,100,b,slice,0);return;}
    if(magnitude==0.) {
        for(int i=threadIdx.x;i<n;i+=blockDim.x) out[i]=0.;
        return;
    }
    for(int i=threadIdx.x;i<n*n;i+=blockDim.x)
        a[i]=z(input[i].x/magnitude,input[i].y/magnitude);
    if(!threadIdx.x) e[0]=0.;
    __syncthreads();
    for(int k=0;k<n;++k) {
        double diag=svd_reflector<false>(n,k,a,v);
        if(!isfinite(diag)) {if(!threadIdx.x) error(err,102,b,slice,k);return;}
        if(!threadIdx.x) d[k]=diag;
        if(diag!=0.) svd_left(n,k,a,v,dots);
        if(k+1<n) {
            double sup=svd_reflector<true>(n,k,a,v);
            if(!isfinite(sup)) {if(!threadIdx.x) error(err,102,b,slice,k);return;}
            if(!threadIdx.x) e[k+1]=sup;
            if(sup!=0.) svd_right(n,k,a,v,dots);
        }
    }
    __shared__ int converged;
    if(!threadIdx.x) converged=bidiagonal_qr(n,d,e);
    __syncthreads();
    if(!converged) {if(!threadIdx.x) error(err,101,b,slice,n);return;}
    for(int i=threadIdx.x;i<n;i+=blockDim.x) {
        double value=d[i]*magnitude;
        if(!isfinite(value) || value<0.) error(err,102,b,slice,i);
        else out[i]=value;
    }
}

inline void launch_svd_subset(Context& ctx,int n,int batch,const Z* input,double* values,
                              void* workspace,const int* subset,int slice=-1,
                              const int* active=nullptr,int mask_period=0) {
    size_t vectors=3*size_t(n)*sizeof(Z);
    Z* global=static_cast<Z*>(workspace);
    if(n<=48) {
        size_t bytes=size_t(n)*n*sizeof(Z)+vectors;
        svd_kernel<true,true><<<batch,128,bytes,ctx.stream>>>(
            n,input,values,global,ctx.err,slice,subset,active,mask_period);
    } else if(shared_fits(ctx,svd_kernel<false,true>,vectors)) {
        svd_kernel<false,true><<<batch,128,vectors,ctx.stream>>>(
            n,input,values,global,ctx.err,slice,subset,active,mask_period);
    } else {
        svd_kernel<false,false><<<batch,128,0,ctx.stream>>>(
            n,input,values,global,ctx.err,slice,subset,active,mask_period);
    }
    launch_check();
}
// Preserve the full-spectrum public entry point for MALA and primitive tests.
inline void launch_svd(Context& ctx,int n,int batch,const Z* input,double* values,
                       void* workspace,int slice=-1) {
    launch_svd_subset(ctx,n,batch,input,values,workspace,nullptr,slice);
}
} // namespace dqcuda
