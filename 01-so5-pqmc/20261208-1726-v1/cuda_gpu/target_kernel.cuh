#pragma once
#include "banded_kernel.cuh"
#include "expm_kernel.cuh"
#include "neumann.cuh"
#include "svd_kernel.cuh"
#include "transport_kernel.cuh"
#include <cfloat>
namespace dqcuda {
struct TargetTerm {
    const Z *left;
    const Z *right;
    const double *left_radius;
    const double *right_radius;
    const double *pref;
    const int *slice_index = nullptr;
};
struct PcnCacheView {
    Z *prior_overlap;
    double *prior_logabs;
    double *prior_lower;
    int *use;
    const Z *formed_overlap = nullptr;
    const double *raw_logabs = nullptr;
    const double *certified_lower = nullptr;
    const int *needs_svd = nullptr;
    int batch = 0, terms = 0;
};
struct TargetWorkspace {
    Z *prop, *overlap, *lu, *adjleft, *right, *solved, *kernel, *traces;
    double *sigma, *logw, *rawlog, *lower, *delta, *prob, *norm;
    int *piv, *singular, *needs_svd;
    void *svd;
};
inline size_t target_workspace_bytes(int n, int channels, int terms, int batch) {
    size_t nn = size_t(n) * n, b = batch, t = terms;
    return sizeof(Z) * b * nn * (6 * t + 8 + channels) + sizeof(double) * b * (t * (n + 5) + 1) +
           sizeof(int) * b * t * (n + 2) +
           std::max(svd_workspace_bytes(n, terms * batch),
                    neumann_workspace_bytes(n, terms * batch)) +
           512;
}
inline TargetWorkspace target_workspace(void *memory, int n, int channels, int terms, int batch) {
    unsigned char *p = static_cast<unsigned char *>(memory);
    size_t nn = size_t(n) * n, b = batch, t = terms;
    TargetWorkspace w{};
    auto complex = [&](size_t k) {
        Z *q = reinterpret_cast<Z *>(p);
        p += k * sizeof(Z);
        return q;
    };
    w.prop = complex(2 * nn * b * t);
    w.overlap = complex(nn * b * t);
    w.lu = complex(nn * b * t);
    w.adjleft = complex(2 * nn * b * t);
    w.right = complex(2 * nn * b);
    w.solved = complex(2 * nn * b);
    w.kernel = complex(4 * nn * b);
    w.traces = complex(nn * b * channels);
    auto real = [&](size_t k) {
        double *q = reinterpret_cast<double *>(p);
        p += k * sizeof(double);
        return q;
    };
    w.sigma = real(t * b * n);
    w.logw = real(t * b);
    w.rawlog = real(t * b);
    w.lower = real(t * b);
    w.delta = real(t * b);
    w.prob = real(t * b);
    w.norm = real(b);
    w.piv = reinterpret_cast<int *>(p);
    p += t * b * n * sizeof(int);
    w.singular = reinterpret_cast<int *>(p);
    p += t * b * sizeof(int);
    w.needs_svd = reinterpret_cast<int *>(p);
    p += t * b * sizeof(int);
    uintptr_t aligned = (reinterpret_cast<uintptr_t>(p) + 255) & ~uintptr_t(255);
    w.svd = reinterpret_cast<void *>(aligned);
    return w;
}
__global__ void target_norm_kernel(int d, const Z *layer, double *norm, DeviceError *err, int slice,
                                   const int *active = nullptr) {
    if (block_failed(err))
        return;
    int chain = blockIdx.x;
    if (active && !active[chain])
        return;
    layer += size_t(chain) * d * d;
    double value = block_frob(
        d * d, [=](int i) { return layer[i]; }, true);
    if (!threadIdx.x) {
        norm[chain] = value;
        if (!isfinite(value))
            error(err, 231, chain, slice, 0);
    }
}
__global__ void target_prepare_kernel(int n, int batch, int base, int term, TargetTerm input,
                                      const double *norm, double *delta, double *threshold,
                                      double *lower, int *needs_svd, const int *active,
                                      DeviceError *err, int slice) {
    bool failed = block_failed(err);
    int chain = blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= batch || failed)
        return;
    if (active && !active[chain]) {
        needs_svd[chain] = 0;
        return;
    }
    double lr = input.left_radius ? input.left_radius[chain % base] : 0.;
    double rr = input.right_radius ? input.right_radius[chain % base] : 0.;
    double pref = input.pref ? input.pref[chain % base] : 0.;
    double del = overlap_delta_up(n, norm[chain], lr, rr);
    if (!(lr >= 0. && rr >= 0. && norm[chain] >= 0. && isfinite(del) && isfinite(pref))) {
        error(err, 232, chain % base, slice, term);
        return;
    }
    delta[chain] = del;
    threshold[chain] = term ? fmax(__dmul_ru(0x1p-26, norm[chain]), del) : del;
    lower[chain] = 0.;
    needs_svd[chain] = 1;
}

__global__ void target_cache_probe_kernel(int n, int batch, int base, int terms, const Z *overlaps,
                                          const double *threshold, double *rawlog, double *lower,
                                          int *needs_svd, PcnCacheView cache, const int *active,
                                          DeviceError *err) {
    if (block_failed(err))
        return;
    int item = blockIdx.x, term = item / batch, chain = item % batch;
    if (term >= terms)
        return;
    bool enabled = !active || active[chain];
    if (!enabled || chain >= base) {
        if (!threadIdx.x)
            cache.use[item] = enabled;
        return;
    }
    size_t previous = size_t(term) * base + chain;
    // Resetting only prior_lower invalidates the cache. Do not read the other
    // buffers until this initialized certificate proves that a prior exists.
    bool eligible = isfinite(cache.prior_lower[previous]) &&
                    cache.prior_lower[previous] > threshold[item] &&
                    isfinite(cache.prior_logabs[previous]);
    if (!eligible) {
        if (!threadIdx.x)
            cache.use[item] = 1;
        return;
    }
    const Z *now = overlaps + size_t(item) * n * n;
    const Z *before = cache.prior_overlap + previous * n * n;
    bool different = false;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        different |= __double_as_longlong(now[i].x) != __double_as_longlong(before[i].x) ||
                     __double_as_longlong(now[i].y) != __double_as_longlong(before[i].y);
    bool hit = !__syncthreads_or(different);
    if (hit)
        profile_certificate(err, ExactCacheHit);
    double updated = cache.prior_lower[previous];
    if (!hit) {
        double difference = block_frob(
            n * n,
            [=](int i) {
                double rl = __dsub_rd(now[i].x, before[i].x), rh = __dsub_ru(now[i].x, before[i].x);
                double il = __dsub_rd(now[i].y, before[i].y), ih = __dsub_ru(now[i].y, before[i].y);
                return z(fmax(fabs(rl), fabs(rh)), fmax(fabs(il), fabs(ih)));
            },
            true);
        updated = __dsub_rd(updated, difference);
    }
    if (!threadIdx.x) {
        cache.use[item] = !hit;
        if (hit) {
            rawlog[item] = cache.prior_logabs[previous];
            lower[item] = cache.prior_lower[previous];
            needs_svd[item] = 0;
        } else if (isfinite(updated) && updated > threshold[item])
            lower[item] = updated;
    }
}
constexpr int adjoint_tile=16;
template<bool Frame>
__global__ void pack_adjoint_tiles(int rows,int cols,int base,const int* slice_index,
                                   const Z* input,Z* output,const Z* right,Z* repeated,
                                   const Z* source,Z* copy_out) {
    __shared__ Z tile[adjoint_tile][adjoint_tile+1];
    int row0=blockIdx.y*adjoint_tile,col0=blockIdx.z*adjoint_tile;
    int lane_row=threadIdx.x%adjoint_tile,lane_col=threadIdx.x/adjoint_tile;
    size_t entries=size_t(rows)*cols,chain=blockIdx.x%base;
    size_t cut=Frame && slice_index?size_t(*slice_index)*base:0;
    if (row0+lane_row<rows && col0+lane_col<cols)
        tile[lane_col][lane_row]=input[(cut+chain)*entries+row0+lane_row+(col0+lane_col)*rows];
    __syncthreads();
    if (col0+lane_row<cols && row0+lane_col<rows) {
        int local=col0+lane_row+(row0+lane_col)*cols;
        size_t dest=blockIdx.x*entries+local;
        output[dest]=conjz(tile[lane_row][lane_col]);
        if constexpr (Frame) {
            if (repeated) repeated[dest]=right[chain*entries+local];
            if (source) copy_out[dest]=source[dest];
        }
    }
}
inline dim3 adjoint_grid(int batch,int rows,int cols) {
    return dim3(batch,(rows+adjoint_tile-1)/adjoint_tile,(cols+adjoint_tile-1)/adjoint_tile);
}
__global__ void target_frames_kernel(int n, int base, int batch, TargetTerm term, Z *adj,
                                     Z *right, const Z *source, Z *destination) {
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    int d = 2 * n;
    if (i >= size_t(batch) * d * n)
        return;
    int b = int(i / (d * n)), j = int(i % (d * n)), r = j % n, c = j / n;
    size_t cut = term.slice_index ? size_t(*term.slice_index) * base : 0;
    const Z *src = term.left + (cut + b % base) * d * n;
    adj[i] = conjz(src[c + r * d]);
    if (right) right[i] = term.right[size_t(b % base) * d * n + j];
    if (source)
        destination[i] = source[i];
}
// One lane owns a chain; contiguous lanes traverse the batch together.
__device__ inline double target_log_upper(double value) {
    double result = log(value);
    // CUDA's double log is accurate within one ulp. Four directed ulps also
    // enclose the rounding of an exactly representable argument near 1.
    if (!isfinite(result))
        return result;
    for (int i = 0; i < 4; ++i)
        result = nextafter_up(result);
    return result;
}
__device__ inline double target_log_lower(double value) {
    double result = log(value);
    if (!isfinite(result))
        return result;
    for (int i = 0; i < 4; ++i)
        result = -nextafter_up(-result);
    return result;
}
template<class Left,class Right,class Result>
__device__ double wrap_residual(int rows,int cols,int inner,Left left,Right right,Result result) {
    double squared=0.;
    for(int idx=threadIdx.x;idx<rows*cols;idx+=blockDim.x) {
        int row=idx%rows,col=idx/rows;
        double rl=0.,rh=0.,il=0.,ih=0.;
        for(int k=0;k<inner;++k) {
            Z av=left(row,k),bv=right(k,col);
            rl=__fma_rd(-av.y,bv.y,__fma_rd(av.x,bv.x,rl));
            rh=__fma_ru(-av.y,bv.y,__fma_ru(av.x,bv.x,rh));
            il=__fma_rd(av.y,bv.x,__fma_rd(av.x,bv.y,il));
            ih=__fma_ru(av.y,bv.x,__fma_ru(av.x,bv.y,ih));
        }
        Z value=result(row,col);
        if (!(finite_z(value) && isfinite(rl) && isfinite(rh) && isfinite(il) && isfinite(ih))) {
            squared=INFINITY;
        } else {
            double re=fmax(__dsub_ru(value.x,rl),__dsub_ru(rh,value.x));
            double im=fmax(__dsub_ru(value.y,il),__dsub_ru(ih,value.y));
            squared=__dadd_ru(squared,__dadd_ru(__dmul_ru(re,re),__dmul_ru(im,im)));
        }
    }
    return __dsqrt_ru(block_reduce<false,true>(squared));
}
template<bool Adj>
__device__ double wrap_product_error(int rows,int cols,int inner,const Z* left,const Z* right,const Z* product) {
    return wrap_residual(rows,cols,inner,
        [=](int row,int k){return Adj?conjz(left[k+row*inner]):left[row+k*rows];},
        [=](int k,int col){return right[k+col*inner];},
        [=](int row,int col){return product[row+col*rows];});
}
struct RawTerm {const double *left,*right;double* margin;int* svd;};
struct RawInput : TargetTerm {RawTerm norms;const double* threshold;int* retry;};
__device__ inline double wrap_frame_radius(int n,double radius) {
    return __dmul_ru(__dadd_ru(1.,128.*n*n*DBL_EPSILON),radius);
}
__global__ void wrap_target_budget(int n,int base,int term,TargetTerm input,RawTerm norms,const Z* layers,
                                    const Z* adj,const Z* prop,const Z* ov,const double* norm,
                                    double* delta,double* threshold,double* lower,int* needs,DeviceError* err,int slice) {
    if (block_failed(err)) return;
    int lane=blockIdx.x,chain=lane%base,d=2*n;
    size_t nn=size_t(n)*n;
    layers+=4*nn*lane;adj+=2*nn*lane;prop+=2*nn*lane;ov+=nn*lane;
    const Z* right=input.right+2*nn*chain;
    double left_norm=norms.left?norms.left[chain]:block_bound(n,d,adj);
    double right_norm=norms.right?norms.right[chain]:block_bound(d,n,right);
    double first=wrap_product_error<false>(d,n,d,layers,right,prop);
    double second=wrap_product_error<false>(n,n,d,adj,prop,ov);
    if (!threadIdx.x) {
        double le=input.left_radius[chain],re=input.right_radius[chain],xn=norm[lane];
        if (!norms.left) le=wrap_frame_radius(n,le);
        if (!norms.right) re=wrap_frame_radius(n,re);
        double cross=__dadd_ru(__dmul_ru(le,right_norm),__dadd_ru(__dmul_ru(left_norm,re),__dmul_ru(le,re)));
        double budget=__dadd_ru(__dmul_ru(xn,cross),__dadd_ru(__dmul_ru(left_norm,first),second));
        double scale=__dmul_ru(left_norm,__dmul_ru(xn,right_norm));
        budget=__dadd_ru(budget,__dmul_ru(32.*n*DBL_EPSILON,scale));
        if (!(le>=0. && re>=0. && isfinite(scale) && isfinite(budget))) error(err,411,chain,slice,term);
        delta[lane]=budget;threshold[lane]=term?fmax(budget,__dmul_ru(0x1p-26,scale)):budget;
        lower[lane]=0.;needs[lane]=1;
    }
}
template<bool Raw>
__global__ void target_component_kernel(int n, int batch, int base, int term,
                                        std::conditional_t<Raw,RawInput,TargetTerm> input,
                                        const double *sigma, const int *singular, double *logw,
                                        const double *norm, double *delta, const double *bare,
                                        bool mala, double generator, DeviceError *err, int slice,
                                        const double *lower, const int *needs_svd, double *rawlog,
                                        const int *active) {
    bool failed = block_failed(err);
    int chain = blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= batch || failed || (active && !active[chain]))
        return;
    double lr = input.left_radius ? input.left_radius[chain % base] : 0.;
    double rr = input.right_radius ? input.right_radius[chain % base] : 0.;
    double pref = input.pref ? input.pref[chain % base] : 0.;
    double del = Raw ? delta[chain] : overlap_delta_up(n, norm[chain], lr, rr);
    if (!(lr >= 0. && rr >= 0. && norm[chain] >= 0. && isfinite(del) && isfinite(pref))) {
        error(err, 232, chain % base, slice, term);
        return;
    }
    bool certified = !mala && !needs_svd[chain];
    sigma += size_t(chain) * n;
    double minimum = certified ? lower[chain] : sigma[n - 1];
    if (!(isfinite(minimum) && minimum >= 0.)) {
        error(err, 240, chain % base, slice, term);
        return;
    }
    if (!certified)
        for (int i = 0; i < n; ++i) {
            if (!(isfinite(sigma[i]) && sigma[i] >= 0.)) {
                error(err, 240, chain % base, slice, term);
                return;
            }
        }
    double bridge_threshold;
    if constexpr (Raw) {
        bridge_threshold=input.threshold[chain];
        if (input.norms.margin) {
            input.norms.margin[chain]=__dsub_rd(minimum,bridge_threshold);
            input.norms.svd[chain]=!certified;
        }
    } else bridge_threshold=fmax(__dmul_ru(0x1p-26, norm[chain]), del);
    bool near_node = minimum <= bridge_threshold;
    if (certified && (!(minimum > (term ? bridge_threshold : del)) || !isfinite(rawlog[chain]))) {
        error(err, 241, chain % base, slice, term);
        return;
    }
    if (mala && singular[chain] && (term == 0 || !near_node)) {
        error(err, 239, chain % base, slice, term);
        return;
    }
    if constexpr (Raw) {
        if (!(minimum > del)) {
            atomicExch(input.retry,410);logw[chain]=0.;return;
        }
    }
    if (term == 0 && !(minimum > del)) {
        error(err, 233, chain % base, slice, term);
        return;
    }
    if (term && near_node) {
        double cofactor = 0.;
        for (int i = 0; i < n - 1; ++i)
            cofactor = __dadd_ru(cofactor, target_log_upper(__dadd_ru(sigma[i], del)));
        double determinant = __dadd_ru(cofactor, target_log_upper(__dadd_ru(minimum, del)));
        double offset = __dsub_ru(pref, bare[chain]);
        double logeps = target_log_lower(DBL_EPSILON);
        bool weight = __dadd_ru(offset, __dmul_ru(2., determinant)) <= logeps;
        double force_scale = __dmul_ru(__dmul_ru(2. * n, norm[chain]), generator);
        double force_bound = __dadd_ru(__dadd_ru(offset, determinant), cofactor);
        force_bound = __dadd_ru(force_bound, target_log_upper(force_scale));
        bool force = !mala || force_bound <= __dmul_rd(.5, logeps);
        if (!(weight && force)) {
            if constexpr (Raw) {atomicExch(input.retry,410);logw[chain]=0.;}
            else error(err, 234, chain % base, slice, term);
            return;
        }
    }
    double logabs = 0.;
    if (mala || certified)
        logabs = rawlog[chain];
    else {
        // Certification already computed the spectrum. Exact zeros map to
        // -infinity; no determinant floor or second cubic factorization is used.
        for (int i = 0; i < n; ++i)
            logabs += log(sigma[i]);
    }
    double value = 2. * logabs + pref;
    rawlog[chain] = logabs;
    delta[chain] = del;
    logw[chain] = value;
    if ((term == 0 && !isfinite(value)) || isnan(value) || value == INFINITY)
        error(err, 235, chain % base, slice, term);
}
__global__ void target_reduce_kernel(int n, int batch, int base, int terms, bool mala,
                                     const double *logw, const double *sigma, const double *delta,
                                     double *probability, double *logs, DeviceError *err, int slice,
                                     const int *active = nullptr) {
    bool failed = block_failed(err);
    int chain = blockIdx.x * blockDim.x + threadIdx.x;
    if (chain >= batch || failed || (active && !active[chain]))
        return;
    double largest = -INFINITY;
    for (int t = 0; t < terms; ++t)
        largest = fmax(largest, logw[size_t(t) * batch + chain]);
    double sum = 0.;
    for (int t = 0; t < terms; ++t)
        sum += exp(logw[size_t(t) * batch + chain] - largest);
    double total = largest + log(sum);
    logs[2 * chain] = logw[chain];
    logs[2 * chain + 1] = total;
    if (!isfinite(total)) {
        error(err, 236, chain % base, slice, 0);
        return;
    }
    for (int t = 0; t < terms; ++t) {
        size_t j = size_t(t) * batch + chain;
        double value = exp(logw[j] - total);
        probability[j] = value;
        if (mala && value > 0. && !(sigma[j * n + n - 1] > delta[j]))
            error(err, 237, chain % base, slice, t);
    }
}
__global__ void target_drift_init_kernel(size_t count, const double *fields, double *drift) {
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < count)
        drift[i] = -fields[i];
}
__global__ void target_drift_add_kernel(int nf, int batch, const double *prob, const Z *traces,
                                        double *drift, DeviceError *err, int slice) {
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i >= size_t(nf) * batch)
        return;
    int b = int(i / nf);
    if (prob[b] > 0)
        drift[i] += 2. * prob[b] * cuCreal(traces[i]);
    if (!isfinite(drift[i]))
        error(err, 238, b, slice, int(i % nf));
}
// base == batch normally; base == batch/2 repeats the same environments for pCN pairs.
template<bool Raw=false>
inline void target_core(Context &c, dq_cuda_tables tab, int base, int batch, const double *fields,
                        const Z *layers, const TargetTerm *terms, int nt, bool mala, double *logs,
                        double *drift, void *workspace, int slice, PcnCacheView *cache = nullptr,
                        const int *active = nullptr,const RawTerm* norms=nullptr,int* retry=nullptr) {
    require(!mala || (!cache && !active), "MALA requires the complete target batch");
    require(!cache || batch == 2 * base, "pCN cache requires a paired target batch");
    int n = tab.n, d = 2 * n, nf = n * n * tab.channels;
    size_t nn = size_t(batch) * n * n, dn = 2 * nn;
    TargetWorkspace w = target_workspace(workspace, n, tab.channels, nt, batch);
    target_norm_kernel<<<batch, 128, 0, c.stream>>>(d, layers, w.norm, c.err, slice, active);
    launch_check();
    for (int t = 0; t < nt; ++t) {
        if constexpr (!Raw) target_prepare_kernel<<<(batch + 127) / 128, 128, 0, c.stream>>>(
            n, batch, base, t, terms[t], w.norm, w.delta + size_t(t) * batch,
            w.prob + size_t(t) * batch, w.lower + size_t(t) * batch,
            w.needs_svd + size_t(t) * batch, active, c.err, slice);
        launch_check();
        int reuse = t;
        for (int j = 0; j < t; ++j)
            if (terms[j].right == terms[t].right) {
                reuse = j;
                break;
            }
        Z *repeated=reuse==t && base!=batch?w.right:nullptr;
        const Z *source=reuse==t?nullptr:w.prop+reuse*dn;
        if (n>=16 && n<=48)
            pack_adjoint_tiles<true><<<adjoint_grid(batch,d,n),256,0,c.stream>>>(
                d,n,base,terms[t].slice_index,terms[t].left,w.adjleft+t*dn,
                terms[t].right,repeated,source,w.prop+t*dn);
        else
            target_frames_kernel<<<int((dn+255)/256),256,0,c.stream>>>(
                n,base,batch,terms[t],w.adjleft+t*dn,repeated,source,w.prop+t*dn);
        launch_check();
        if (reuse == t)
            transport_product(c,n,CUBLAS_OP_N,CUBLAS_OP_N,d,n,d,layers,
                 base == batch ? terms[t].right : w.right, w.prop + t * dn, batch);
    }
    // Flatten (term, chain) once for the expensive overlap/factorization work.
    transport_product(c,n,CUBLAS_OP_N,CUBLAS_OP_N,n,n,d,w.adjleft,w.prop,w.overlap,nt*batch);
    if constexpr (Raw) for(int t=0;t<nt;++t) {
        size_t off=size_t(t)*batch;
        wrap_target_budget<<<batch,128,0,c.stream>>>(n,base,t,terms[t],norms[t],layers,w.adjleft+t*dn,
            w.prop+t*dn,w.overlap+t*nn,w.norm,w.delta+off,w.prob+off,w.lower+off,w.needs_svd+off,c.err,slice);
        launch_check();
    }
    if (mala) {
        launch_svd(c, n, nt * batch, w.overlap, w.sigma, w.svd, slice);
        lu_factor(c, n, nt * batch, w.overlap, w.lu, w.piv, w.rawlog, w.singular, slice);
    } else {
        const int *evaluate = active;
        int period = batch;
        if (cache) {
            cache->formed_overlap = w.overlap;
            cache->raw_logabs = w.rawlog;
            cache->certified_lower = w.lower;
            cache->needs_svd = w.needs_svd;
            cache->batch = batch;
            cache->terms = nt;
            target_cache_probe_kernel<<<nt * batch, 128, 0, c.stream>>>(
                n, batch, base, nt, w.overlap, w.prob, w.rawlog, w.lower, w.needs_svd, *cache,
                active, c.err);
            launch_check();
            evaluate = cache->use;
            period = 0;
        }
        launch_neumann(c, n, nt * batch, w.overlap, w.prob, w.lu, w.piv, w.rawlog, w.singular,
                       w.lower, w.needs_svd, w.svd, slice, evaluate, period,
                       cache ? w.lower : nullptr);
        launch_svd_subset(c, n, nt * batch, w.overlap, w.sigma, w.svd, w.needs_svd, slice, evaluate,
                          period);
    }
    for (int t = 0; t < nt; ++t) {
        std::conditional_t<Raw,RawInput,TargetTerm> component;
        if constexpr (Raw) component=RawInput{terms[t],norms[t],w.prob+size_t(t)*batch,retry};
        else component=terms[t];
        target_component_kernel<Raw><<<(batch + 127) / 128, 128, 0, c.stream>>>(
            n, batch, base, t, component, w.sigma + size_t(t) * batch * n,
            w.singular + size_t(t) * batch, w.logw + size_t(t) * batch, w.norm,
            w.delta + size_t(t) * batch, w.logw, mala, tab.generator_norm, c.err, slice,
            w.lower + size_t(t) * batch, w.needs_svd + size_t(t) * batch,
            w.rawlog + size_t(t) * batch, active);
        launch_check();
    }
    target_reduce_kernel<<<(batch + 127) / 128, 128, 0, c.stream>>>(
        n, batch, base, nt, mala, w.logw, w.sigma, w.delta, w.prob, logs, c.err, slice, active);
    launch_check();
    if (!mala)
        return;
    size_t count = size_t(batch) * nf;
    target_drift_init_kernel<<<int((count + 255) / 256), 256, 0, c.stream>>>(count, fields, drift);
    launch_check();
    for (int t = 0; t < nt; ++t) {
        int reuse = t;
        for (int j = 0; j < t; ++j)
            if (terms[j].right == terms[t].right) {
                reuse = j;
                break;
            }
        const double *active = w.prob + size_t(t) * batch;
        lu_solve(c, n, d, batch, w.lu + t * nn, w.piv + size_t(t) * batch * n, w.adjleft + t * dn,
                 w.solved, active, slice);
        transport_product(c,n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,n,w.prop+reuse*dn,w.solved,w.kernel,batch);
        band_traces(c, tab, batch, w.kernel, w.traces, slice);
        target_drift_add_kernel<<<int((count + 255) / 256), 256, 0, c.stream>>>(
            nf, batch, active, w.traces, drift, c.err, slice);
        launch_check();
    }
}
inline void target(Context &c, dq_cuda_tables tab, int batch, const double *fields, const Z *layers,
                   const TargetTerm *terms, int nt, bool mala, double *logs, double *drift,
                   void *workspace, int slice = -1, PcnCacheView *cache = nullptr,
                   const int *active = nullptr) {
    target_core(c, tab, batch, batch, fields, layers, terms, nt, mala, logs, drift, workspace,
                slice, cache, active);
}
inline size_t target_pair_workspace_bytes(int n, int channels, int terms, int batch) {
    return size_t(2) * batch * 4 * n * n * sizeof(Z) + size_t(4) * batch * sizeof(double) +
           target_workspace_bytes(n, channels, terms, 2 * batch) + 256;
}
__global__ void target_pair_pack_kernel(size_t count, const Z *old_layers, const Z *new_layers,
                                        Z *packed, const int *slice_index) {
    size_t i = size_t(blockIdx.x) * blockDim.x + threadIdx.x;
    if (i < count) {
        packed[i] = old_layers[(slice_index ? size_t(*slice_index) * count : 0) + i];
        packed[count + i] = new_layers[i];
    }
}
__global__ void target_pair_unpack_kernel(int batch, const double *logs, double *old_logs,
                                          double *new_logs) {
    int i = blockIdx.x * blockDim.x + threadIdx.x;
    if (i < 2 * batch) {
        old_logs[i] = logs[i];
        new_logs[i] = logs[2 * batch + i];
    }
}
template<bool Raw=false>
inline void target_pair(Context &c, dq_cuda_tables tab, int batch, const Z *old_layers,
                        const Z *new_layers, const TargetTerm *terms, int nt, double *old_logs,
                        double *new_logs, void *workspace, int slice = -1,
                        PcnCacheView *cache = nullptr, const int *active = nullptr,
                        const int *slice_index = nullptr,const RawTerm* norms=nullptr,int* retry=nullptr) {
    size_t count = size_t(batch) * 4 * tab.n * tab.n;
    Z *packed = static_cast<Z *>(workspace);
    double *logs = reinterpret_cast<double *>(packed + 2 * count);
    uintptr_t address = (reinterpret_cast<uintptr_t>(logs + 4 * batch) + 255) & ~uintptr_t(255);
    void *scratch = reinterpret_cast<void *>(address);
    target_pair_pack_kernel<<<int((count + 255) / 256), 256, 0, c.stream>>>(count, old_layers,
                                                                            new_layers, packed, slice_index);
    launch_check();
    // Preserve cached public outputs for any explicitly inactive paired lanes.
    if (active) {
        copy(c, logs, old_logs, 2 * size_t(batch), cudaMemcpyDeviceToDevice);
        copy(c, logs + 2 * batch, new_logs, 2 * size_t(batch), cudaMemcpyDeviceToDevice);
    }
    target_core<Raw>(c, tab, batch, 2 * batch, nullptr, packed, terms, nt, false, logs, nullptr, scratch,
                slice, cache, active,norms,retry);
    target_pair_unpack_kernel<<<(2 * batch + 255) / 256, 256, 0, c.stream>>>(batch, logs, old_logs,
                                                                             new_logs);
    launch_check();
}
__global__ void commit_pcn_kernel(int n, PcnCacheView cache, const uint8_t *selected,
                                  DeviceError *err) {
    if (block_failed(err))
        return;
    int base = cache.batch / 2, item = blockIdx.x, term = item / base, chain = item % base;
    size_t current = size_t(term) * cache.batch + chain + (selected[chain] ? base : 0);
    const Z *source = cache.formed_overlap + current * n * n;
    Z *destination = cache.prior_overlap + size_t(item) * n * n;
    for (int i = threadIdx.x; i < n * n; i += blockDim.x)
        destination[i] = source[i];
    if (!threadIdx.x) {
        cache.prior_logabs[item] = cache.raw_logabs[current];
        cache.prior_lower[item] = cache.needs_svd[current] ? 0. : cache.certified_lower[current];
    }
}
inline void commit_pcn(Context &c, int n, const PcnCacheView &cache, const uint8_t *selected) {
    require(cache.batch > 0 && cache.batch % 2 == 0 && cache.terms > 0, "invalid pCN cache view");
    commit_pcn_kernel<<<cache.terms *(cache.batch / 2), 128, 0, c.stream>>>(n, cache, selected,
                                                                            c.err);
    launch_check();
}
} // namespace dqcuda
