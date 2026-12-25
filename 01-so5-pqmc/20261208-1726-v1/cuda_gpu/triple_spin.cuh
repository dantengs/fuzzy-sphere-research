#pragma once
#include "spin_plan.cuh"

namespace dqcuda {
// A worker owns all subsets with a given first index (modulo workers).
// Lexicographic iteration needs neither a binomial-sized table nor an
// integer large enough to represent the number of combinations.
struct TriplePureWorkspace {
    int d, batch, max_ra, max_rb, workers;
    ScaledComplex *transformed, *qr;
    Scaled *elementary, *partials;
    int* chosen;

    TriplePureWorkspace(Arena& arena, int dimension, int chains, int large_rank, int small_rank)
        : d(dimension), batch(chains), max_ra(large_rank), max_rb(small_rank),
          workers(small_rank ? std::min(dimension,32) : 0) {
        size_t count = product(batch,workers);
        transformed = arena.take<ScaledComplex>(workers ? product(product(batch,d),d) : 0);
        qr = arena.take<ScaledComplex>(small_rank>1 ? product(product(count,small_rank),d) : 0);
        chosen = arena.take<int>(product(count,small_rank));
        elementary = arena.take<Scaled>(small_rank>2 ? product(count,large_rank+1) : 0);
        partials = arena.take<Scaled>(count);
    }
};

__device__ inline Scaled pure_neg(Scaled a) { return {-a.m,a.e}; }

// Error-free addition repeated in the chosen binary exponent. The residual
// also retains a term completely outside the leading mantissa's range.
struct PureSum {
    Scaled hi, lo;
    __device__ void add_term(Scaled x) {
        if (!x.m) return;
        if (!hi.m || hi.e<x.e || (hi.e==x.e && fabs(hi.m)<fabs(x.m))) {
            Scaled t=hi; hi=x; x=t;
        }
        Scaled s=hi;
        s+=x;
        Scaled lost=hi;
        lost+=pure_neg(s);
        lost+=x;
        lo+=lost;
        hi=s;
    }
    __device__ Scaled result() const { Scaled s=hi; s+=lo; return s; }
};

__device__ inline void pure_add_product(PureSum& sum, double a, double b) {
    if (!a || !b) return;
    Scaled x=Scaled::normalized(a), y=Scaled::normalized(b);
    double ab=x.m*y.m;
    sum.add_term(Scaled::normalized(ab,x.e+y.e));
    sum.add_term(Scaled::normalized(fma(x.m,y.m,-ab),x.e+y.e));
}

// B times the larger-rank hole's right singular vectors. Independent
// exponents per entry preserve a narrow residual in an otherwise huge
// column, including after cancellation inside a dot product.
__global__ void triple_pure_projection_kernel(int d,const Z* other,const Z* v,
                                             ScaledComplex* product_out,DeviceError* err) {
    int b=blockIdx.x;
    size_t offset=size_t(b)*d*d;
    for (size_t rc=size_t(blockIdx.y)*blockDim.x+threadIdx.x; rc<size_t(d)*d;
         rc+=size_t(gridDim.y)*blockDim.x) {
        int row=int(rc%d),col=int(rc/d);
        PureSum real{},imag{};
        for (int k=0; k<d; ++k) {
            Z a=other[offset+row+size_t(k)*d], u=v[offset+k+size_t(col)*d];
            pure_add_product(real,a.x,u.x);
            pure_add_product(real,-a.y,u.y);
            pure_add_product(imag,a.x,u.y);
            pure_add_product(imag,a.y,u.x);
        }
        ScaledComplex value{real.result(),imag.result()};
        if (!isfinite(value.re.m) || !isfinite(value.im.m)) error(err,422,b,-1,int(rc));
        product_out[offset+rc]=value;
    }
}

__device__ inline Scaled pure_warp_sum(Scaled x) {
    unsigned mask=0xffffffffu;
    int lane=threadIdx.x;
    for (int n=16;n;n/=2) {
        Scaled y{__shfl_down_sync(mask,x.m,n),__shfl_down_sync(mask,(long long)x.e,n)};
        if (lane+n<32) x+=y;
    }
    return {__shfl_sync(mask,x.m,0),__shfl_sync(mask,(long long)x.e,0)};
}

__device__ inline ScaledComplex pure_product(ScaledComplex a,ScaledComplex b,bool conjugate_a) {
    if (conjugate_a) a.im=pure_neg(a.im);
    ScaledComplex z{a.re*b.re,a.re*b.im};
    z.re+=pure_neg(a.im*b.im);
    z.im+=a.im*b.re;
    return z;
}

__device__ inline Scaled pure_squared(ScaledComplex x) {
    Scaled s=x.re*x.re;
    s+=x.im*x.im;
    return s;
}

// Compute a*b-c*e with compensated products after aligning their powers of
// two. In the cancellation case both mantissas remain normal. Equal products
// cancel exactly, including when either unscaled product over/underflows.
__device__ inline Scaled pure_difference(Scaled a,Scaled b,Scaled c,Scaled e) {
    if (!a.m || !b.m) return pure_neg(c*e);
    if (!c.m || !e.m) return a*b;
    int64_t ab=a.e+b.e, ce=c.e+e.e;
    if (ab-ce>60) return a*b;
    if (ce-ab>60) return pure_neg(c*e);
    int64_t common=ab>ce ? ab : ce;
    double x=ldexp(a.m,int(ab-common)), y=ldexp(c.m,int(ce-common));
    double rounded=y*e.m;
    return Scaled::normalized(fma(x,b.m,-rounded)+fma(-y,e.m,rounded),common);
}

__device__ inline Scaled pure_wedge_entry(ScaledComplex a,ScaledComplex b,
                                         ScaledComplex c,ScaledComplex e) {
    Scaled re=pure_difference(a.re,b.re,c.re,e.re);
    re+=pure_neg(pure_difference(a.im,b.im,c.im,e.im));
    Scaled im=pure_difference(a.re,b.im,c.re,e.im);
    im+=pure_difference(a.im,b.re,c.im,e.re);
    return pure_squared({re,im});
}

__device__ inline Scaled pure_wedge_volume(int d,const ScaledComplex* a,const ScaledComplex* b) {
    PureSum s{};
    for (int i=0; i<d; ++i)
        for (int j=i+1+threadIdx.x; j<d; j+=32)
            s.add_term(pure_wedge_entry(a[i],b[j],a[j],b[i]));
    return pure_warp_sum(s.result());
}

// Twice-reorthogonalized modified Gram--Schmidt. Both components of each
// work entry can have independent exponents. Only normalized fractions enter
// products, the square root, and the compensated exterior-product fallback.
__device__ inline Scaled pure_minor_volume(int d,int k,const int* chosen,
                                          const ScaledComplex* matrix,ScaledComplex* qr) {
    Scaled volume=Scaled::normalized(1.);
    for (int j=0; j<k; ++j) {
        const ScaledComplex* column=matrix+size_t(chosen[j])*d;
        ScaledComplex* current=k==1 ? nullptr : qr+size_t(j)*d;
        // Match the reference's power-of-two column normalization for its
        // near-parallel test. Exponent arithmetic keeps all original entries.
        int64_t largest=INT64_MIN;
        for (int i=threadIdx.x; i<d; i+=32) {
            ScaledComplex x=column[i];
            if (x.re.m && x.re.e>largest) largest=x.re.e;
            if (x.im.m && x.im.e>largest) largest=x.im.e;
        }
        for (int h=16;h;h/=2) {
            int64_t other=__shfl_down_sync(0xffffffffu,(long long)largest,h);
            if (other>largest) largest=other;
        }
        largest=__shfl_sync(0xffffffffu,(long long)largest,0);
        if (largest==INT64_MIN) return {};
        if (current) {
            for (int i=threadIdx.x; i<d; i+=32) {
                ScaledComplex x=column[i];
                if (x.re.m) x.re.e-=largest;
                if (x.im.m) x.im.e-=largest;
                current[i]=x;
            }
            __syncwarp();
        }
        for (int pass=0; pass<2; ++pass) for (int p=0; p<j; ++p) {
            const ScaledComplex* basis=qr+size_t(p)*d;
            ScaledComplex dot{};
            for (int i=threadIdx.x; i<d; i+=32)
                dot.add(pure_product(basis[i],current[i],true));
            dot.re=pure_warp_sum(dot.re);
            dot.im=pure_warp_sum(dot.im);
            for (int i=threadIdx.x; i<d; i+=32) {
                ScaledComplex projection=pure_product(basis[i],dot,false);
                ScaledComplex x=current[i];
                x.re+=pure_neg(projection.re);
                x.im+=pure_neg(projection.im);
                current[i]=x;
            }
            __syncwarp();
        }
        Scaled norm2{};
        for (int i=threadIdx.x; i<d; i+=32)
            norm2+=pure_squared(current ? current[i] : column[i]);
        norm2=pure_warp_sum(norm2);
        if (k==1) return norm2;
        if (k==2 && j==1 && norm2.value()<1e-16)
            return pure_wedge_volume(d,matrix+size_t(chosen[0])*d,column);
        if (!norm2.m) return {};
        Scaled factor=norm2;
        factor.e+=2*largest;
        volume=volume*factor;
        if (j+1<k) {
            int64_t half=norm2.e/2;
            double fraction=ldexp(norm2.m,int(norm2.e-2*half));
            Scaled inverse=Scaled::normalized(1./sqrt(fraction),-half);
            for (int i=threadIdx.x; i<d; i+=32) {
                ScaledComplex x=current[i];
                current[i]={x.re*inverse,x.im*inverse};
            }
            __syncwarp();
        }
    }
    return volume;
}

// Positive recurrence on the complement of any selected subset. Degrees are
// updated in descending tiles so an entry always reads the previous degree
// before any lane overwrites it.
__device__ inline Scaled pure_complement(const ExclusionDP& p,int b,int ra,int rb,
                                        const int* chosen,Scaled* elementary) {
    if (rb==1) return p.one(b,chosen[0],ra);
    if (rb==2) return p.two(b,chosen[0],chosen[1],ra);
    for (int k=threadIdx.x; k<=ra; k+=32) elementary[k]=Scaled::normalized(k==0);
    __syncwarp();
    int seen=0,next=0;
    const Scaled* lambda=p.lambda+size_t(b)*p.d;
    for (int i=0; i<p.d; ++i) {
        if (next<rb && chosen[next]==i) { ++next; continue; }
        ++seen;
        for (int top=min(seen,ra); top>0; top-=32) {
            int k=top-threadIdx.x;
            Scaled term{};
            if (k>0) term=elementary[k-1]*lambda[i];
            __syncwarp();
            if (k>0) elementary[k]+=term;
            __syncwarp();
        }
    }
    return elementary[ra];
}

__global__ void triple_pure_minors_kernel(TriplePureWorkspace w,ExclusionDP p,
                                         int ra,int rb,DeviceError* err) {
    if (block_failed(err)) return;
    int b=blockIdx.x,worker=blockIdx.y;
    size_t slot=size_t(b)*w.workers+worker;
    const ScaledComplex* matrix=w.transformed+size_t(b)*w.d*w.d;
    ScaledComplex* qr=rb>1 ? w.qr+slot*w.max_rb*w.d : nullptr;
    Scaled* elementary=rb>2 ? w.elementary+slot*(w.max_ra+1) : nullptr;
    int* chosen=w.chosen+slot*w.max_rb;
    PureSum sum{};
    for (int first=worker; first<=w.d-rb; first+=w.workers) {
        for (int j=threadIdx.x; j<rb; j+=32) chosen[j]=first+j;
        __syncwarp();
        for (;;) {
            Scaled weight=pure_complement(p,b,ra,rb,chosen,elementary);
            if (weight.m) {
                Scaled contribution=pure_minor_volume(w.d,rb,chosen,matrix,qr)*weight;
                if (!threadIdx.x) sum.add_term(contribution);
            }
            __syncwarp();
            int index=rb-1;
            if (!threadIdx.x) {
                while (index>0 && chosen[index]==w.d-rb+index) --index;
                if (index>0) {
                    ++chosen[index];
                    for (int j=index+1; j<rb; ++j) chosen[j]=chosen[j-1]+1;
                }
            }
            index=__shfl_sync(0xffffffffu,index,0);
            if (index==0) break;
            __syncwarp();
        }
    }
    if (!threadIdx.x) w.partials[slot]=sum.result();
}

__global__ void triple_pure_spin_sum_kernel(TriplePureWorkspace w,Scaled* sums) {
    int b=blockIdx.x;
    PureSum total{};
    for (int i=0;i<w.workers;++i) total.add_term(w.partials[size_t(b)*w.workers+i]);
    sums[b]+=total.result();
}

inline void triple_pure_spin(Context& c,const TriplePureWorkspace& w,const SpinSVD& prepared,
                             const Z* other_hole,int ra,int rb,Scaled* channel_sums) {
    require(ra>=rb && rb>0 && ra<=w.d-rb && ra<=w.max_ra && rb<=w.max_rb &&
            prepared.vectors && prepared.polynomial.rank>=ra &&
            (rb>2 || prepared.exclusions),"invalid pure triple workspace");
    int tiles=std::min(65535,1+(w.d*w.d-1)/128);
    triple_pure_projection_kernel<<<dim3(w.batch,tiles),128,0,c.stream>>>(
        w.d,other_hole,prepared.v,w.transformed,c.err);
    triple_pure_minors_kernel<<<dim3(w.batch,w.workers),32,0,c.stream>>>(
        w,prepared.polynomial,ra,rb,c.err);
    triple_pure_spin_sum_kernel<<<w.batch,1,0,c.stream>>>(w,channel_sums);
    launch_check();
}

__global__ void triple_pure_finish_kernel(int batch,const Scaled* sums,
                                         dq_cuda_triple_channel_desc desc,int width,int offset,
                                         double* out,DeviceError* err) {
    int b=blockIdx.x*blockDim.x+threadIdx.x;
    if (b>=batch) return;
    Scaled value=sums[b]*Scaled::normalized(.5)*Scaled::normalized(desc.scale);
    double result=desc.component ? 0. : value.value();
    if (!isfinite(result)) error(err,422,b,-1,offset);
    out[size_t(b)*3*width+offset]=result;
}
inline void finish_triple_pure(Context& c,int batch,const Scaled* sums,
                               const dq_cuda_triple_channel_desc& desc,int width,int offset,double* out) {
    triple_pure_finish_kernel<<<(batch+127)/128,128,0,c.stream>>>(batch,sums,desc,width,offset,out,c.err);
    launch_check();
}
} // namespace dqcuda
