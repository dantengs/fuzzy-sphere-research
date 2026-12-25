#pragma once
#include "engine.h"
#include <cuda_runtime.h>
#include <cublas_v2.h>
#include <cuComplex.h>
#include <algorithm>
#include <cfloat>
#include <climits>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstring>
#include <limits>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace dqcuda {
using Z = cuDoubleComplex;
static_assert(sizeof(Z) == 2 * sizeof(double), "complex ABI");
// Crossover between the fused one-CTA kernels and the batched cuBLAS paths.
// fused_frame(N): N <= DQCUDA_FUSED_FRAME_MAX advances the 2N-by-2N frame in
//   transport_small_advance; larger N use the packed cuBLAS product plus the
//   compact-WY QR (transport_kernel.cuh).
// fused_exponential(d): d <= DQCUDA_FUSED_EXPM_MAX uses expm_small_kernel;
//   larger d use the batched Taylor-36 default (expm_kernel.cuh).
// A100 job 21197109.0: batched wins starting at N=12 (physical d=24).
// A/B: -DDQCUDA_FUSED_N16 restores the v3 dispatch (fused through N=16/d=32);
// either threshold may also be set explicitly. -DDQCUDA_CUBLAS_N16 (the v3
// opt-in) is accepted; batched N=16 is already the default.
#ifndef DQCUDA_FUSED_FRAME_MAX
#ifdef DQCUDA_FUSED_N16
#define DQCUDA_FUSED_FRAME_MAX 16
#else
#define DQCUDA_FUSED_FRAME_MAX 11
#endif
#endif
#ifndef DQCUDA_FUSED_EXPM_MAX
#ifdef DQCUDA_FUSED_N16
#define DQCUDA_FUSED_EXPM_MAX 32
#else
#define DQCUDA_FUSED_EXPM_MAX 23
#endif
#endif
inline bool fused_frame(int n) { return n<=DQCUDA_FUSED_FRAME_MAX; }
inline bool fused_exponential(int d) { return d<=DQCUDA_FUSED_EXPM_MAX; }
struct DeviceError { int code, chain, slice, detail; };
enum CertificateCount { CertifiedWithoutSvd, FallbackSvd, UnconditionalSvd,
                        ExactCacheHit, PerturbedCacheHit, CertificateCountSize };
struct DeviceStatus {
    DeviceError error;
#ifdef DQCUDA_PROFILE_CERTS
    unsigned long long count[CertificateCountSize];
#endif
};
__device__ inline void profile_certificate(DeviceError* error,CertificateCount which) {
#ifdef DQCUDA_PROFILE_CERTS
    if (!threadIdx.x)
        atomicAdd(&reinterpret_cast<DeviceStatus*>(error)->count[which],1ULL);
#else
    (void)error;
    (void)which;
#endif
}
__host__ __device__ inline Z z(double a, double b=0) { return make_cuDoubleComplex(a,b); }
__host__ __device__ inline Z add(Z a,Z b) { return z(a.x+b.x,a.y+b.y); }
__host__ __device__ inline Z sub(Z a,Z b) { return z(a.x-b.x,a.y-b.y); }
__host__ __device__ inline Z conjz(Z a) { return z(a.x,-a.y); }
__host__ __device__ inline Z mul(Z a,Z b) { return cuCmul(a,b); }
__host__ __device__ inline Z scale(Z a,double b) { return z(a.x*b,a.y*b); }
__device__ inline double nextafter_up(double x) {
    if (isnan(x) || x == INFINITY) return x;
    if (x == -INFINITY) return -DBL_MAX;
    if (x == 0.) return __longlong_as_double(1LL);
    const long long bits = __double_as_longlong(x);
    return __longlong_as_double(x > 0. ? bits + 1 : bits - 1);
}
__device__ inline double fast_hypot(double a, double b) {
    a = fabs(a);
    b = fabs(b);
    if (isnan(a) || isnan(b)) return NAN;
    if (isinf(a) || isinf(b)) return INFINITY;
    if (a < b) { double temp = a; a = b; b = temp; }
    if (a == 0.) return 0.;
    double ratio = b / a;
    return a * sqrt(1. + ratio * ratio);
}
__device__ inline double absv(Z a) { return fast_hypot(a.x,a.y); }
__device__ inline bool finite_z(Z a) { return isfinite(a.x) && isfinite(a.y); }

#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
__device__ __forceinline__ void mma_884(double a,double b,double& c0,double& c1) {
    asm("mma.sync.aligned.m8n8k4.row.col.f64.f64.f64.f64 "
        "{%0, %1}, {%2}, {%3}, {%0, %1};"
        : "+d"(c0), "+d"(c1) : "d"(a), "d"(b));
}
#endif

// C = op(A) op(B), with physical column strides unchanged by conjugate
// transposition. All CTA threads participate. C must be disjoint from A/B.
__device__ inline void small_complex_mma(int m,int n,int k,const Z* a,int lda,bool adj_a,
                                        const Z* b,int ldb,bool adj_b,Z* out,int ldc) {
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    if (m>=8 && n>=8 && k>=4) {
        const int lane=threadIdx.x&31, group=lane>>2, member=lane&3;
        const int row_tiles=(m+7)/8, tiles=row_tiles*((n+7)/8);
        for (int tile=threadIdx.x>>5;tile<tiles;tile+=blockDim.x>>5) {
            int row=8*(tile%row_tiles)+group, cbase=8*(tile/row_tiles);
            int col=cbase+group;
            double r0=0.,r1=0.,i0=0.,i1=0.;
            for (int p=0;p<k;p+=4) {
                int inner=p+member;
                Z av=z(0),bv=z(0);
                if (row<m && inner<k) av=adj_a?conjz(a[inner+row*lda]):a[row+inner*lda];
                if (col<n && inner<k) bv=adj_b?conjz(b[col+inner*ldb]):b[inner+col*ldb];
                mma_884(av.x,bv.x,r0,r1);
                mma_884(-av.y,bv.y,r0,r1);
                mma_884(av.x,bv.y,i0,i1);
                mma_884(av.y,bv.x,i0,i1);
            }
            col=cbase+2*member;
            if (row<m && col<n) out[row+col*ldc]=z(r0,i0);
            if (row<m && col+1<n) out[row+(col+1)*ldc]=z(r1,i1);
        }
        __syncthreads();
        return;
    }
#endif
    for (int i=threadIdx.x;i<m*n;i+=blockDim.x) {
        int row=i%m,col=i/m;
        Z acc=z(0);
        for (int p=0;p<k;++p) {
            Z av=adj_a?conjz(a[p+row*lda]):a[row+p*lda];
            Z bv=adj_b?conjz(b[col+p*ldb]):b[p+col*ldb];
            acc=add(acc,mul(av,bv));
        }
        out[row+col*ldc]=acc;
    }
    __syncthreads();
}
// Block updates allow a partial tile, and optionally accumulate -AB into C.
// Left/right are disjoint from C. All CTA threads reach the closing barrier.
template<bool AdjointLeft=false, bool Subtract=false, bool Negative=false>
__device__ inline void panel_product(int rows,int cols,int depth,const Z* left,int lda,
                                     const Z* right,int ldb,Z* dest,int ldc) {
    const auto store=[=](int row,int col,Z value) {
        Z* entry=dest+row+col*ldc;
        if constexpr (Subtract) *entry=sub(*entry,value);
        else if constexpr (Negative) *entry=scale(value,-1.);
        else *entry=value;
    };
#if defined(__CUDA_ARCH__) && __CUDA_ARCH__ >= 800
    int lane=threadIdx.x%32,group=lane/4,member=lane%4,row_tiles=(rows+7)/8;
    for (int tile=threadIdx.x/32;tile<row_tiles*((cols+7)/8);tile+=blockDim.x/32) {
        int row=8*(tile%row_tiles)+group,base=8*(tile/row_tiles),col=base+group;
        double real0=0.,real1=0.,imag0=0.,imag1=0.;
        for (int start=0;start<depth;start+=4) {
            int inner=start+member;
            Z av=z(0),bv=z(0);
            if (row<rows && inner<depth) av=AdjointLeft?conjz(left[inner+row*lda]):left[row+inner*lda];
            if (col<cols && inner<depth) bv=right[inner+col*ldb];
            mma_884(av.x,bv.x,real0,real1); mma_884(-av.y,bv.y,real0,real1);
            mma_884(av.x,bv.y,imag0,imag1); mma_884(av.y,bv.x,imag0,imag1);
        }
        col=base+2*member;
        if (row<rows && col<cols) store(row,col,z(real0,imag0));
        if (row<rows && col+1<cols) store(row,col+1,z(real1,imag1));
    }
#else
    for (int idx=threadIdx.x;idx<rows*cols;idx+=blockDim.x) {
        int row=idx%rows,col=idx/rows;
        Z sum=z(0);
        for (int inner=0;inner<depth;++inner) {
            Z av=AdjointLeft?conjz(left[inner+row*lda]):left[row+inner*lda];
            sum=add(sum,mul(av,right[inner+col*ldb]));
        }
        store(row,col,sum);
    }
#endif
    __syncthreads();
}
// Every caller launches a whole number of warps and all lanes participate.
// The closing barrier protects the broadcast from reuse in the next reduction.
template<bool Max, bool Upper = false, bool Down = false>
__device__ inline double warp_reduce(double v) {
    for (int d=16; d; d/=2) {
        double w=__shfl_down_sync(0xffffffffu,v,d);
        if constexpr (Max) v=fmax(v,w);
        else if constexpr (Upper) v=__dadd_ru(v,w);
        else if constexpr (Down) v=__dadd_rd(v,w);
        else v+=w;
    }
    return v;
}
template<bool Max, bool Upper = false, bool Down = false>
__device__ inline double block_reduce(double v) {
    __shared__ double partial[32];
    int lane=threadIdx.x&31, warp=threadIdx.x>>5;
    v=warp_reduce<Max,Upper,Down>(v);
    if (!lane) partial[warp]=v;
    __syncthreads();
    if (!warp) {
        double x=lane<int(blockDim.x/32)?partial[lane]:(Max?-INFINITY:0.);
        x=warp_reduce<Max,Upper,Down>(x);
        if (!lane) partial[0]=x;
    }
    __syncthreads();
    double value=partial[0];
    __syncthreads();
    return value;
}
__device__ inline double block_max(double v) { return block_reduce<true>(v); }
__device__ inline double block_sum(double v) { return block_reduce<false>(v); }
__device__ inline double block_sum_down(double v) { return block_reduce<false,false,true>(v); }

// A tolerance proportional to a norm uses the LOWER enclosure on its RHS.
template<class Getter>
__device__ inline double block_frob_lower(int count,Getter get) {
    double peak=0.;
    for (int i=threadIdx.x;i<count;i+=blockDim.x) {
        Z x=get(i);
        peak=finite_z(x)?fmax(peak,fmax(fabs(x.x),fabs(x.y))):INFINITY;
    }
    peak=block_max(peak);
    if (peak==0. || !isfinite(peak)) return peak;
    double sum=0.;
    for (int i=threadIdx.x;i<count;i+=blockDim.x) {
        Z x=get(i);
        double a=__ddiv_rd(fabs(x.x),peak),b=__ddiv_rd(fabs(x.y),peak);
        sum=__dadd_rd(sum,__dadd_rd(__dmul_rd(a,a),__dmul_rd(b,b)));
    }
    return __dmul_rd(peak,__dsqrt_rd(block_sum_down(sum)));
}

// In certificate mode every nonnegative operation (including both divisions)
// rounds upward. This encloses the exact norm of the supplied binary64 entries
// even for long reductions, where a final fixed number of ulps is insufficient.
template<class Getter>
__device__ inline double block_frob(int count,Getter get,bool upper=false) {
    double peak=0.;
    for (int i=threadIdx.x;i<count;i+=blockDim.x) {
        Z x=get(i);
        peak=finite_z(x)?fmax(peak,fmax(fabs(x.x),fabs(x.y))):INFINITY;
    }
    peak=block_max(peak);
    if (peak==0. || !isfinite(peak)) return peak;
    // One reciprocal per lane replaces two divisions per entry in the
    // normal range. At the exponent limits divide components directly.
    const bool regular=peak>=DBL_MIN && peak<=0x1p1022;
    const double inv=regular?(upper?__ddiv_ru(1.,peak):1./peak):0.;
    double sum=0.;
    for (int i=threadIdx.x;i<count;i+=blockDim.x) {
        Z x=get(i);
        if (upper) {
            double a=regular?__dmul_ru(fabs(x.x),inv):__ddiv_ru(fabs(x.x),peak);
            double b=regular?__dmul_ru(fabs(x.y),inv):__ddiv_ru(fabs(x.y),peak);
            sum=__dadd_ru(sum,__dadd_ru(__dmul_ru(a,a),__dmul_ru(b,b)));
        } else {
            double a=regular?x.x*inv:x.x/peak,b=regular?x.y*inv:x.y/peak;
            sum+=a*a+b*b;
        }
    }
    if (upper) return __dmul_ru(peak,__dsqrt_ru(block_reduce<false,true>(sum)));
    return peak*sqrt(block_sum(sum));
}
// One read on the ordinary path. An overflow or a subnormal squared norm
// takes the scaled path; nonfinite entries are never dropped by a reduction.
template<class Getter>
__device__ inline double direct_frob_upper(int count,Getter get) {
    double sum=0.;
    for (int idx=threadIdx.x;idx<count;idx+=blockDim.x) {
        Z value=get(idx);
        sum=finite_z(value)?__dadd_ru(sum,__dadd_ru(__dmul_ru(value.x,value.x),
                                                   __dmul_ru(value.y,value.y))):INFINITY;
    }
    sum=block_reduce<false,true>(sum);
    if (sum==0. || (sum>=DBL_MIN && isfinite(sum))) return __dsqrt_ru(sum);
    return block_frob(count,get,true);
}
__device__ inline double abs_difference_upper(double left,double right) {
    return left>=right?__dsub_ru(left,right):__dsub_ru(right,left);
}
__device__ inline double accumulate_square_upper(double sum,Z value) {
    return finite_z(value)?__dadd_ru(sum,__dadd_ru(__dmul_ru(value.x,value.x),
                                                  __dmul_ru(value.y,value.y))):INFINITY;
}
template<class Getter>
__device__ inline double finish_square_upper(double sum,int count,Getter get) {
    if (sum==0. || (sum>=DBL_MIN && isfinite(sum))) return __dsqrt_ru(sum);
    return block_frob(count,get,true);
}
__device__ inline double abs_upper(Z x) {
    if (!finite_z(x)) return INFINITY;
    double a=fmax(fabs(x.x),fabs(x.y)), b=fmin(fabs(x.x),fabs(x.y));
    if (b==0.) return a;
    double q=__ddiv_ru(b,a);
    return __dmul_ru(a,__dsqrt_ru(__dadd_ru(1.,__dmul_ru(q,q))));
}
__device__ inline double block_bound(int rows,int cols,const Z* a,bool upper=true) {
    double col_max=0.,row_max=0.;
    for (int col=threadIdx.x;col<cols;col+=blockDim.x) {
        double col_sum=0.;
        for (int r=0;r<rows;++r) {
            Z v=a[r+col*rows];
            col_sum=upper?__dadd_ru(col_sum,abs_upper(v)):col_sum+absv(v);
        }
        col_max=fmax(col_max,col_sum);
    }
    for (int r=threadIdx.x;r<rows;r+=blockDim.x) {
        double row_sum=0.;
        for (int col=0;col<cols;++col) {
            Z v=a[r+col*rows];
            row_sum=upper?__dadd_ru(row_sum,abs_upper(v)):row_sum+absv(v);
        }
        row_max=fmax(row_max,row_sum);
    }
    double one=block_max(col_max),inf=block_max(row_max);
    double fro=block_frob(rows*cols,[=](int i){return a[i];},upper);
    if (!isfinite(fro)) {
        // A finite matrix may have an unrepresentable Frobenius norm.
        // Conservatively reject it, including all nonfinite input matrices.
        return INFINITY;
    }
    double bound=upper?__dmul_ru(__dsqrt_ru(one),__dsqrt_ru(inf)):sqrt(one)*sqrt(inf);
    return fmin(fro,bound);
}
__device__ inline void error(DeviceError *e,int code,int chain,int slice,int detail) {
    if (atomicCAS(&e->code,0,code)==0) {
        e->chain=chain; e->slice=slice; e->detail=detail;
    }
}
// At a barrier-containing block entry use a collective vote or a shared
// snapshot. The diagnostic can be set by a different block at any time.
__device__ inline bool block_failed(DeviceError *e) {
    return __syncthreads_or(threadIdx.x == 0 && atomicAdd(&e->code,0) != 0);
}
inline void require(bool good,const char *what) {
    if (!good) throw std::invalid_argument(what);
}
inline void cuda_check(cudaError_t status) {
    if (status!=cudaSuccess) throw std::runtime_error(cudaGetErrorString(status));
}
inline void launch_check() { cuda_check(cudaGetLastError()); }
inline void blas_check(cublasStatus_t status) {
    if (status!=CUBLAS_STATUS_SUCCESS)
        throw std::runtime_error("cuBLAS status "+std::to_string(static_cast<int>(status)));
}
inline size_t product(size_t a,size_t b) {
    if (b && a>SIZE_MAX/b) throw std::length_error("workspace size overflow");
    return a*b;
}
inline size_t plus(size_t a,size_t b) {
    if (a>SIZE_MAX-b) throw std::length_error("workspace size overflow");
    return a+b;
}
struct Allocation {
    void *p=nullptr;
    explicit Allocation(size_t bytes) { if (bytes) cuda_check(cudaMalloc(&p,bytes)); }
    ~Allocation() { if(p) cudaFree(p); }
    Allocation(const Allocation&)=delete;
    Allocation& operator=(const Allocation&)=delete;
};
struct Context {
    struct KernelLimit { const void* kernel; size_t dynamic; };
    std::vector<KernelLimit> limits;
    int optin_bytes=0;
    cudaStream_t stream=nullptr;
    cublasHandle_t blas=nullptr;
    DeviceError *err=nullptr;
    Context() {
        try {
            int device=0;
            cuda_check(cudaGetDevice(&device));
            cuda_check(cudaDeviceGetAttribute(&optin_bytes,cudaDevAttrMaxSharedMemoryPerBlockOptin,device));
            cuda_check(cudaStreamCreateWithFlags(&stream,cudaStreamNonBlocking));
            blas_check(cublasCreate(&blas));
            blas_check(cublasSetStream(blas,stream));
            // Keep all complex products in FP64. cuBLAS selects its kernel
            // from the shape, alignment and architecture.
            blas_check(cublasSetMathMode(blas,CUBLAS_DEFAULT_MATH));
            cuda_check(cudaMalloc(reinterpret_cast<void**>(&err),sizeof(DeviceStatus)));
            cuda_check(cudaMemsetAsync(err,0,sizeof(DeviceStatus),stream));
        } catch (...) { release(); throw; }
    }
    void release() noexcept {
        if (blas) cublasDestroy(blas);
        if (err) cudaFree(err);
        if (stream) cudaStreamDestroy(stream);
    }
    ~Context() { release(); }
    Context(const Context&)=delete;
    Context& operator=(const Context&)=delete;
};
template<class Kernel>
inline bool shared_fits(Context& c,Kernel kernel,size_t bytes) {
    const void* key=reinterpret_cast<const void*>(kernel);
    for (auto item:c.limits) if (item.kernel==key) return bytes<=item.dynamic;
    cudaFuncAttributes attr{};
    cuda_check(cudaFuncGetAttributes(&attr,kernel));
    size_t limit=c.optin_bytes>int(attr.sharedSizeBytes)?size_t(c.optin_bytes)-attr.sharedSizeBytes:0;
    if (limit>size_t(attr.maxDynamicSharedSizeBytes))
        cuda_check(cudaFuncSetAttribute(kernel,cudaFuncAttributeMaxDynamicSharedMemorySize,int(limit)));
    c.limits.push_back({key,limit});
    return bytes<=limit;
}
inline void gemm(Context& c,cublasOperation_t ta,cublasOperation_t tb,int m,int n,int k,
                 const Z* a,const Z* b,Z* out,int batch,double alpha=1.,double beta=0.) {
    const Z one=z(alpha),zero=z(beta);
    blas_check(cublasZgemmStridedBatched(c.blas,ta,tb,m,n,k,&one,a,ta==CUBLAS_OP_N?m:k,
               static_cast<long long>(m)*k,b,tb==CUBLAS_OP_N?k:n,static_cast<long long>(k)*n,
               &zero,out,m,static_cast<long long>(m)*n,batch));
}
struct Arena {
    char *base;
    size_t used=0;
    explicit Arena(void *p=nullptr):base(static_cast<char*>(p)) {}
    template<class T> T* take(size_t count) {
        const size_t begin=plus(used,255)&~size_t(255);
        used=plus(begin,product(count,sizeof(T)));
        return base?reinterpret_cast<T*>(base+begin):nullptr;
    }
};
template<class T> inline void copy(Context &c,T* dst,const T* src,size_t count,cudaMemcpyKind kind) {
    if (!count) return;
    require(dst && src,"missing transfer buffer");
    cuda_check(cudaMemcpyAsync(dst,src,product(count,sizeof(T)),kind,c.stream));
}
template<class T> inline void zero(Context &c,T* dst,size_t count) {
    if (count) cuda_check(cudaMemsetAsync(dst,0,product(count,sizeof(T)),c.stream));
}
}
