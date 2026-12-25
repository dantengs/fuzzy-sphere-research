#pragma once
#include "correlators_kernel.cuh"

namespace dqcuda {
// A plan record has three rows per time pair. Per-pair numerators are optional
// and share the chain weight exponent with the lag and unique-time reductions.
struct PlanAccumulatorView {
    int batch, width, npairs, nlags, ntimes;
    double *mantissa;
    int64_t *exponent;
    double *lags, *times, *pairs;
    size_t triple_stride=0;
    double* triples=nullptr;
};

__device__ inline void rescale_plan_rows(double* rows, size_t stride, int chain, int64_t shift) {
    if (!rows || !shift) return;
    rows += size_t(chain)*stride;
    for (size_t i=threadIdx.x; i<stride; i+=blockDim.x)
        rows[i]=corr_ldexp(rows[i],shift);
}

__global__ void begin_plan_record(PlanAccumulatorView v, const double* weights, DeviceError* err) {
    if (block_failed(err)) return;
    int chain=blockIdx.x;
    __shared__ int64_t shift;
    if (!threadIdx.x) {
        double weight=weights[chain], old=v.mantissa[chain];
        int64_t old_exp=v.exponent[chain];
        shift=0;
        if (!isfinite(weight) || weight<0.) error(err,304,chain,-1,0);
        else if (weight>0.) {
            int e,adjustment;
            double wm=frexp(weight,&e);
            int64_t base=(old!=0. && old_exp>e)?old_exp:e;
            double sum=corr_ldexp(wm,int64_t(e)-base)+corr_ldexp(old,old_exp-base);
            v.mantissa[chain]=frexp(sum,&adjustment);
            v.exponent[chain]=base+adjustment;
            shift=old_exp-v.exponent[chain];
        }
    }
    __syncthreads();
    size_t stride=size_t(3)*v.width;
    rescale_plan_rows(v.lags, v.nlags*stride, chain, shift);
    rescale_plan_rows(v.times, size_t(v.ntimes)*v.width, chain, shift);
    rescale_plan_rows(v.pairs, v.npairs*stride, chain, shift);
    rescale_plan_rows(v.triples, v.triple_stride, chain, shift);
}

__device__ inline void add_plan_value(double& dst, double value, double wm, int64_t shift,
                                      double factor, DeviceError* err, int chain, int pair, int col) {
    dst+=corr_weighted(value,wm,shift,factor);
    if (!isfinite(dst)) error(err,305,chain,pair,col);
}

__global__ void accumulate_plan_triple(PlanAccumulatorView v,const double* raw,const double* weights,
                                       int triple,int width,DeviceError* err) {
    if (block_failed(err)) return;
    int chain=blockIdx.x, we;
    double wm=frexp(weights[chain],&we);
    int64_t shift=int64_t(we)-v.exponent[chain];
    size_t stride=size_t(3)*width;
    auto* dst=v.triples+chain*v.triple_stride+size_t(triple)*stride;
    for (size_t k=threadIdx.x;k<stride;k+=blockDim.x)
        add_plan_value(dst[k],raw[chain*stride+k],wm,shift,1.,err,chain,triple,int(k));
}

__global__ void accumulate_plan_pair(PlanAccumulatorView v, const double* raw, const double* weights,
                                     int pair, int lag, double inv_anchors, int early, int late,
                                     DeviceError* err) {
    if (block_failed(err)) return;
    int chain=blockIdx.x, we;
    double wm=frexp(weights[chain],&we);
    int64_t shift=int64_t(we)-v.exponent[chain];
    size_t width=v.width, stride=3*width;
    raw+=chain*stride;
    for (size_t k=threadIdx.x; k<stride; k+=blockDim.x) {
        size_t idx=(size_t(chain)*v.nlags+lag)*stride+k;
        add_plan_value(v.lags[idx],raw[k],wm,shift,inv_anchors,err,chain,pair,int(k));
        if (v.pairs)
            add_plan_value(v.pairs[(size_t(chain)*v.npairs+pair)*stride+k],raw[k],
                           wm,shift,1.,err,chain,pair,int(k));
        if (k<width && early>=0)
            add_plan_value(v.times[(size_t(chain)*v.ntimes+early)*width+k],raw[2*width+k],
                           wm,shift,1.,err,chain,pair,int(k));
        if (k<width && late>=0)
            add_plan_value(v.times[(size_t(chain)*v.ntimes+late)*width+k],raw[width+k],
                           wm,shift,1.,err,chain,pair,int(k));
    }
}
}
