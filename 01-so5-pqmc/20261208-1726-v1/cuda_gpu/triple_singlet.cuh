#pragma once
#include "spin_plan.cuh"
#include <array>

namespace dqcuda {
// Batch-major matrices, column-major within a chain. A narrow block has one
// binary exponent per chain. A wide block has independent real/imaginary
// exponents at every entry. Both representations reside in the caller's Arena.
struct SingletScale { int64_t exponent; bool wide; };
struct SingletBlockView {
    Z* dense{};
    ScaledComplex* entries{};
    SingletScale* scales{};
    void bind(Arena& a, int b, size_t elements) {
        dense=a.take<Z>(elements);
        entries=a.take<ScaledComplex>(elements);
        scales=a.take<SingletScale>(b);
    }
};
struct TripleSingletWorkspace {
    int d, batch, largest;
    std::array<int,4> ranks;
    SingletBlockView lu,ru,ld,rd,cross,work[4];
    int* fast{};
    int* mode_sums{};
    int nmodes;
    // Pair GEMMs share their four work matrices across groups and modes.
    Z *left{}, *right{}, *x{}, *y{};
    ScaledComplex *single[4]{}, *pair[4]{}, *result[4]{}, *mid[4]{}, *zero{};
    Scaled* outer{};
    TripleSingletWorkspace(Arena& a,int n,int b,const std::array<int,4>& requested,int modes=0)
        : d(2*n), batch(b), largest(*std::max_element(requested.begin(),requested.end())),
          ranks(requested), nmodes(modes) {
        if (!largest) return;
        const size_t bd=product(b,d), elements=product(bd,d);
        for (auto* block : {&lu,&ru,&ld,&rd,&cross,&work[0],&work[1],&work[2],&work[3]})
            block->bind(a,b,elements);
        fast=a.take<int>(b);
        if (modes) mode_sums=a.take<int>(modes);
        zero=a.take<ScaledComplex>(b);
        outer=a.take<Scaled>(product(size_t(2)*b,largest+1));
        if (largest>1) {
            left=a.take<Z>(elements); right=a.take<Z>(elements);
            x=a.take<Z>(elements); y=a.take<Z>(elements);
        }
        for (int k=0;k<4;++k) if (ranks[k]) {
            single[k]=a.take<ScaledComplex>(bd);
            if (ranks[k]>1) pair[k]=a.take<ScaledComplex>(elements);
            mid[k]=a.take<ScaledComplex>(b);
            result[k]=a.take<ScaledComplex>(product(size_t(2)*b,ranks[k]));
        }
    }
};

__device__ inline ScaledComplex singlet_scaled(Z v,int64_t e=0) {
    return {Scaled::normalized(v.x,e),Scaled::normalized(v.y,e)};
}
__device__ inline void singlet_axpy(ScaledComplex& sum,ScaledComplex v,Scaled a) {
    sum.re+=v.re*a;
    sum.im+=v.im*a;
}
__device__ inline void singlet_product_add(ScaledComplex& sum,ScaledComplex a,ScaledComplex b) {
    sum.re+=a.re*b.re; sum.im+=a.re*b.im;
    a.im.m=-a.im.m;
    sum.re+=a.im*b.im;
    a.im.m=-a.im.m;
    sum.im+=a.im*b.re;
}
__device__ inline ScaledComplex singlet_entry(SingletBlockView a,int chain,size_t k) {
    return a.scales[chain].wide ? a.entries[k] : singlet_scaled(a.dense[k],a.scales[chain].exponent);
}
__device__ inline void singlet_extents(Scaled x,double& hi,double& lo) {
    if (x.m) { hi=fmax(hi,double(x.e)); lo=fmin(lo,double(x.e)); }
}
// Called by a full 128-lane block after producing its matrix. Component span is
// measured before normalization, so a tiny imaginary part alongside a large
// real part remains available for the next contraction.
template<bool FromEntries>
__device__ void singlet_finish_block(int d,SingletBlockView a,int64_t base,DeviceError* err) {
    int b=blockIdx.x, dd=d*d;
    size_t off=size_t(b)*dd;
    double hi=-INFINITY,lo=INFINITY;
    bool bad=false;
    for (int i=threadIdx.x;i<dd;i+=blockDim.x) {
        ScaledComplex v=FromEntries ? a.entries[off+i] : singlet_scaled(a.dense[off+i],base);
        bad|=!isfinite(v.re.m) || !isfinite(v.im.m);
        singlet_extents(v.re,hi,lo); singlet_extents(v.im,hi,lo);
    }
    if (__syncthreads_or(bad)) {
        if (!threadIdx.x) error(err,433,b,-1,0);
        return;
    }
    hi=block_max(hi); lo=-block_max(-lo);
    const int64_t ex=isfinite(hi)?int64_t(hi):0;
    const bool wide=isfinite(hi) && hi-lo>450.;
    if (!threadIdx.x) a.scales[b]={ex,wide};
    for (int i=threadIdx.x;i<dd;i+=blockDim.x) {
        if constexpr(FromEntries) {
            if (!wide) {
                ScaledComplex v=a.entries[off+i];
                a.dense[off+i]=z(v.re.m ? ldexp(v.re.m,int(v.re.e-ex)):0.,
                                  v.im.m ? ldexp(v.im.m,int(v.im.e-ex)):0.);
            }
        } else if (wide) {
            a.entries[off+i]=singlet_scaled(a.dense[off+i],base);
        } else {
            Z v=a.dense[off+i];
            a.dense[off+i]=z(ldexp(v.x,int(base-ex)),ldexp(v.y,int(base-ex)));
        }
    }
}
__global__ void singlet_load(int d,const Z* src,int left_j,int right_j,SingletBlockView a,
                             DeviceError* err) {
    if (block_failed(err)) return;
    size_t off=size_t(blockIdx.x)*d*d;
    for (int i=threadIdx.x;i<d*d;i+=blockDim.x) {
        int sign=((left_j*(i%d)+right_j*(i/d))&1)?-1:1;
        a.dense[off+i]=scale(src[off+i],sign);
    }
    __syncthreads();
    singlet_finish_block<false>(d,a,0,err);
}
template<bool Adjoint>
__global__ void singlet_multiply(int d,SingletBlockView a,SingletBlockView b,SingletBlockView dst,
                                 DeviceError* err) {
    if (block_failed(err)) return;
    int chain=blockIdx.x;
    size_t off=size_t(chain)*d*d;
    if (!a.scales[chain].wide && !b.scales[chain].wide) {
        small_complex_mma(d,d,d,a.dense+off,d,Adjoint,b.dense+off,d,false,dst.dense+off,d);
        singlet_finish_block<false>(d,dst,a.scales[chain].exponent+b.scales[chain].exponent,err);
    } else {
        for (int ij=threadIdx.x;ij<d*d;ij+=blockDim.x) {
            int i=ij%d,j=ij/d;
            ScaledComplex sum{};
            for (int k=0;k<d;++k) {
                auto x=singlet_entry(a,chain,off+(Adjoint?k+i*d:i+k*d));
                if constexpr(Adjoint) x.im.m=-x.im.m;
                singlet_product_add(sum,x,singlet_entry(b,chain,off+k+j*d));
            }
            dst.entries[off+ij]=sum;
        }
        __syncthreads();
        singlet_finish_block<true>(d,dst,0,err);
    }
}
__device__ inline bool singlet_moderate(double x) {
    return x==0. || (fabs(x)>=0x1p-100 && fabs(x)<=0x1p100);
}
__device__ inline bool singlet_moderate(Z x) {
    return singlet_moderate(x.x) && singlet_moderate(x.y);
}
__device__ inline bool singlet_moderate_block(SingletBlockView v,int b,size_t i) {
    return !v.scales[b].wide && singlet_moderate(v.dense[i]);
}
__global__ void singlet_fast_policy(dq_cuda_tables t,const Z* up,const Z* dn,
                                     SingletBlockView lu,SingletBlockView ru,SingletBlockView ld,
                                     SingletBlockView rd,SingletBlockView cross,int* fast) {
    const int b=blockIdx.x, d=2*t.n;
    bool bad=false;
    for (int i=threadIdx.x;i<d*d;i+=blockDim.x) {
        size_t k=size_t(b)*d*d+i;
        bad|=!singlet_moderate_block(lu,b,k) || !singlet_moderate_block(ru,b,k) ||
             !singlet_moderate_block(ld,b,k) || !singlet_moderate_block(rd,b,k) ||
             !singlet_moderate_block(cross,b,k) || !singlet_moderate(up[k]) || !singlet_moderate(dn[k]);
    }
    for (int i=threadIdx.x;i<t.modes*t.n;i+=blockDim.x) bad|=!singlet_moderate(t.pair[i]);
    for (int m=threadIdx.x;m<t.modes;m+=blockDim.x)
        if (!t.group[m]) bad|=!singlet_moderate(t.stress[m]);
    bool eligible=!__syncthreads_or(bad);
    if (!threadIdx.x) fast[b]=eligible;
}

// Each physical mode has support x+y=q. For a selected orbital, find the
// partner in O(1) from q. q is reconstructed from any nonzero mode entry
// and verified for the complete mode before taking this route. A general
// partner table uses an ordered scan and retains repeated partners.
__device__ inline int singlet_mode_sum(const double* cf,const int* pp,int n) {
    int sum=-1;
    for (int i=0;i<n;++i) if (cf[i]) {
        if (sum<0) sum=i+pp[i];
        else if (sum!=i+pp[i]) return -2;
    }
    return sum;
}
__global__ void singlet_mode_indices(dq_cuda_tables t,int* sums) {
    int m=blockIdx.x*blockDim.x+threadIdx.x;
    if (m<t.modes) sums[m]=singlet_mode_sum(t.pair+size_t(m)*t.n,t.partner+size_t(m)*t.n,t.n);
}
struct SingletPartners {
    const double* cf;
    const int* partner;
    int n, target, begin, end, index;
    bool invert;
    __device__ SingletPartners(const double* coeff,const int* pp,int orbitals,int orbital,
                               bool inverse,int sum)
        : cf(coeff),partner(pp),n(orbitals),target(orbital),begin(0),end(orbitals),index(-1),
          invert(inverse) {
        int orb=target/2;
        if (!inverse || sum>=0) {
            begin=inverse?sum-orb:orb;
            end=begin+1;
            if (begin<0 || begin>=n) end=begin;
        }
        index=begin-1;
    }
    __device__ bool next() {
        while (++index<end)
            if (cf[index]!=0. && (!invert || partner[index]==target/2)) return true;
        return false;
    }
    __device__ int other() const { return 2*(invert?index:partner[index])+1-(target&1); }
    __device__ double weight() const { return cf[partner[index]]; }
};
// Eu(b,a), Ed(e,c), Ec(b,c) contain the ordered spin contractions.
// Distinct output elements have distinct owners, including at coincident cuts.
template<int Effective,bool Fast>
__device__ void singlet_build_effective(dq_cuda_tables t,int spin,int kind,const Z* density,
                                        SingletBlockView cross,SingletBlockView dst,
                                        const int* mode_sums,DeviceError* err) {
    int b=blockIdx.x, d=2*t.n;
    size_t off=size_t(b)*d*d;
    for (int ij=threadIdx.x;ij<d*d;ij+=blockDim.x) {
        int row=ij%d,col=ij/d;
        Z ordinary=z(0);
        ScaledComplex sum{};
        for (int m=0;m<t.modes;++m) {
            if (t.group[m]!=(kind==3?0:kind)) continue;
            double mw=kind==3?t.stress[m]:1.;
            const double* cf=t.pair+size_t(m)*t.n;
            const int* pp=t.partner+size_t(m)*t.n;
            int q=mode_sums?mode_sums[m]:singlet_mode_sum(cf,pp,t.n);
            bool col_is_up=Effective==0, row_is_up=Effective!=1;
            SingletPartners x(cf,pp,t.n,col,col_is_up!=bool(spin),q);
            while (x.next()) {
                SingletPartners y(cf,pp,t.n,row,row_is_up!=bool(spin),q);
                while (y.next()) {
                    size_t at=off+x.other()+y.other()*d;
                    if constexpr(Fast) {
                        Z v=(Effective==2)?cross.dense[at]:density[at];
                        ordinary=add(ordinary,scale(v,mw*x.weight()*y.weight()));
                    } else {
                        ScaledComplex v=(Effective==2)?singlet_entry(cross,b,at):singlet_scaled(density[at]);
                        auto wt=Scaled::normalized(mw)*Scaled::normalized(x.weight())*
                                Scaled::normalized(y.weight());
                        singlet_axpy(sum,v,wt);
                    }
                }
            }
        }
        if constexpr(Fast) dst.dense[off+ij]=ordinary;
        else dst.entries[off+ij]=sum;
    }
    __syncthreads();
    if constexpr(Fast) singlet_finish_block<false>(d,dst,Effective==2?cross.scales[b].exponent:0,err);
    else singlet_finish_block<true>(d,dst,0,err);
}
template<int Effective>
__global__ void singlet_effective(dq_cuda_tables t,int spin,int kind,const Z* density,
                                  SingletBlockView cross,SingletBlockView dst,const int* fast,
                                  const int* mode_sums,DeviceError* err) {
    if (block_failed(err)) return;
    if (fast[blockIdx.x])
        singlet_build_effective<Effective,true>(t,spin,kind,density,cross,dst,mode_sums,err);
    else
        singlet_build_effective<Effective,false>(t,spin,kind,density,cross,dst,mode_sums,err);
}

__device__ inline ScaledComplex singlet_block_sum(ScaledComplex x) {
    __shared__ ScaledComplex sums[128];
    int lane=threadIdx.x;
    sums[lane]=x;
    __syncthreads();
    for (int stride=64;stride>0;stride/=2) {
        if (lane<stride) sums[lane].add(sums[lane+stride]);
        __syncthreads();
    }
    x=sums[0];
    __syncthreads();
    return x;
}
__global__ void singlet_zeroth(int d,SingletBlockView eu,const Z* up,ScaledComplex* zero,
                               ScaledComplex* mid,DeviceError* err) {
    if (block_failed(err)) return;
    int b=blockIdx.x;
    size_t off=size_t(b)*d*d;
    ScaledComplex sum{};
    for (int k=threadIdx.x;k<d*d;k+=blockDim.x) {
        int tr=k/d+(k%d)*d;
        singlet_product_add(sum,singlet_entry(eu,b,off+k),singlet_scaled(up[off+tr]));
    }
    sum=singlet_block_sum(sum);
    if (!threadIdx.x) {
        zero[b]=sum;
        if (mid) mid[b]=sum;
    }
}
__global__ void singlet_diagonal(int d,SingletBlockView right,SingletBlockView product_matrix,
                                 bool subtract,ScaledComplex* single,DeviceError* err) {
    if (block_failed(err)) return;
    int b=blockIdx.x;
    size_t off=size_t(b)*d*d;
    for (int i=threadIdx.x;i<d;i+=blockDim.x) {
        ScaledComplex sum{};
        for (int k=0;k<d;++k)
            singlet_product_add(sum,singlet_entry(right,b,off+i+k*d),
                                singlet_entry(product_matrix,b,off+k+i*d));
        size_t dest=size_t(b)*d+i;
        if (!subtract) single[dest]=sum;
        else { sum.re.m=-sum.re.m; sum.im.m=-sum.im.m; single[dest].add(sum); }
    }
}

struct SingletTilts { SingletBlockView lu,ru,ld,rd; };
struct SingletPairMatrices { Z *left,*right,*x,*y; };
// For mode weights f_ac, X_ij=sum_ac LU_ai f_ac LD_cj and
// Y_ij=sum_ac RU_ia f_ac RD_jc. There is no conjugation in either GEMM.
// The compact inner dimension is the number of supported (orbital,valley)
// entries. Physical magnetic modes have contiguous orbital support; holes
// in more general tables contribute zero columns.
__global__ void singlet_pair_dense(dq_cuda_tables t,int spin,int kind,SingletTilts tilted,
                                   SingletPairMatrices workspace,const int* fast,
                                   ScaledComplex* pair,DeviceError* err) {
    int b=blockIdx.x,d=2*t.n,dd=d*d;
    if (!fast[b] || block_failed(err)) return;
    size_t off=size_t(b)*dd;
    Z *left=workspace.left+off,*right=workspace.right+off,*x=workspace.x+off,*y=workspace.y+off;
    pair+=off;
    for (int k=threadIdx.x;k<dd;k+=blockDim.x) pair[k]={};
    __syncthreads();
    for (int m=0;m<t.modes;++m) {
        if (t.group[m]!=(kind==3?0:kind)) continue;
        const double* cf=t.pair+size_t(m)*t.n;
        const int* pp=t.partner+size_t(m)*t.n;
        int first=0,last=t.n;
        while (first<last && !cf[first]) ++first;
        while (last>first && !cf[last-1]) --last;
        int inner=2*(last-first);
        if (!inner) continue;
        double mw=kind==3?t.stress[m]:1.;
        for (int orientation=0;orientation<2;++orientation) {
            for (int k=threadIdx.x;k<inner*d;k+=blockDim.x) {
                int slot=k/d, i=k%d, aa=first+slot/2, ar=pp[aa], vr=slot&1;
                int a=2*ar+vr,c=2*aa+1-vr;
                if (spin) { int tmp=a; a=c; c=tmp; }
                double coeff=cf[aa]?cf[ar]:0.;
                if (orientation==0) {
                    left[k]=tilted.lu.dense[off+a+i*d];
                    right[slot+i*inner]=scale(tilted.ld.dense[off+c+i*d],coeff);
                } else {
                    left[k]=scale(tilted.ru.dense[off+i+a*d],coeff);
                    right[slot+i*inner]=tilted.rd.dense[off+i+c*d];
                }
            }
            __syncthreads();
            small_complex_mma(d,d,inner,left,d,false,right,inner,false,orientation?y:x,d);
        }
        for (int k=threadIdx.x;k<dd;k+=blockDim.x) {
            int tr=k/d+(k%d)*d;
            if (k==tr) continue;
            Z term=scale(mul(x[k],sub(y[tr],y[k])),mw);
            pair[k].re.m+=term.x; pair[k].im.m+=term.y;
        }
        __syncthreads();
    }
    int64_t ex=tilted.lu.scales[b].exponent+tilted.ru.scales[b].exponent+
               tilted.ld.scales[b].exponent+tilted.rd.scales[b].exponent;
    for (int k=threadIdx.x;k<dd;k+=blockDim.x)
        pair[k]=singlet_scaled(z(pair[k].re.m,pair[k].im.m),ex);
}
// On heterogeneous blocks carry the exponent through each factor and through
// the antisymmetrization. Both orientations of Y can use the same mode scan.
template<int Which>
__device__ ScaledComplex singlet_mode_dot(dq_cuda_tables t,int m,int spin,int i,int j,
                                          SingletTilts tilted,int b,size_t off) {
    int d=2*t.n;
    const double* cf=t.pair+size_t(m)*t.n;
    const int* pp=t.partner+size_t(m)*t.n;
    ScaledComplex sum{};
    for (int aa=0;aa<t.n;++aa) if (cf[aa]) {
        int ar=pp[aa];
        Scaled wt=Scaled::normalized(cf[ar]);
        for (int vr=0;vr<2;++vr) {
            int a=2*ar+vr, c=2*aa+1-vr;
            if (spin) { int tmp=a; a=c; c=tmp; }
            ScaledComplex lhs=Which==0?singlet_entry(tilted.lu,b,off+a+i*d):
                                       singlet_entry(tilted.ru,b,off+i+a*d);
            ScaledComplex rhs=Which==0?singlet_entry(tilted.ld,b,off+c+j*d):
                                       singlet_entry(tilted.rd,b,off+j+c*d);
            rhs.re=rhs.re*wt; rhs.im=rhs.im*wt;
            singlet_product_add(sum,lhs,rhs);
        }
    }
    return sum;
}
__global__ void singlet_pair_wide(dq_cuda_tables t,int spin,int kind,SingletTilts tilted,
                                  const int* fast,ScaledComplex* pair,DeviceError* err) {
    int b=blockIdx.x,d=2*t.n;
    if (fast[b] || block_failed(err)) return;
    size_t off=size_t(b)*d*d;
    for (int k=threadIdx.x;k<d*d;k+=blockDim.x) {
        int i=k%d,j=k/d;
        ScaledComplex sum{};
        if (i!=j) for (int m=0;m<t.modes;++m) {
            if (t.group[m]!=(kind==3?0:kind)) continue;
            auto x=singlet_mode_dot<0>(t,m,spin,i,j,tilted,b,off);
            const Scaled mw=Scaled::normalized(kind==3?t.stress[m]:1.);
            x.re=x.re*mw; x.im=x.im*mw;
            singlet_product_add(sum,x,singlet_mode_dot<1>(t,m,spin,j,i,tilted,b,off));
            x.re.m=-x.re.m; x.im.m=-x.im.m;
            singlet_product_add(sum,x,singlet_mode_dot<1>(t,m,spin,i,j,tilted,b,off));
        }
        pair[off+k]=sum;
    }
}
__global__ void singlet_exterior_sum(ExclusionDP p,const ScaledComplex* zeroth,
                                     const ScaledComplex* single,const ScaledComplex* pair,
                                     int max_rank,ScaledComplex* results,DeviceError* err) {
    if (block_failed(err)) return;
    int b=blockIdx.x,r=blockIdx.y+1,d=p.d;
    ScaledComplex sum{};
    if (!threadIdx.x) singlet_axpy(sum,zeroth[b],p.all[size_t(b)*(p.rank+1)+r]);
    for (int i=threadIdx.x;i<d;i+=blockDim.x)
        singlet_axpy(sum,single[size_t(b)*d+i],r==1?Scaled::normalized(1.):p.one(b,i,r-1));
    if (r>1)
        for (int k=threadIdx.x;k<d*d;k+=blockDim.x) {
            int i=k%d,j=k/d;
            if (i!=j) singlet_axpy(sum,pair[size_t(b)*d*d+k],p.two(b,i,j,r-2));
        }
    sum=singlet_block_sum(sum);
    if (!threadIdx.x) results[size_t(b)*max_rank+r-1]=sum;
}
__global__ void singlet_outer_copy(ExclusionDP p,int size,Scaled* dst) {
    int b=blockIdx.x;
    for (int k=threadIdx.x;k<size;k+=blockDim.x) dst[size_t(b)*size+k]=p.all[size_t(b)*(p.rank+1)+k];
}
inline void prepare_triple_singlet(Context& ctx,const dq_cuda_tables& t,TripleSingletWorkspace& w,
                                   const Z* const* greens,const SpinSVD& outer,int spin) {
    if (!w.largest) return;
    const int b=w.batch,d=w.d;
    require(outer.v && outer.d==d && outer.batch==b && outer.polynomial.rank>=w.largest &&
            (w.largest==1 || outer.exclusions),"missing outer singlet SVD or exclusions");
    auto load=[&](SingletBlockView dst,const Z* source,int left=0,int right=0) {
        singlet_load<<<b,128,0,ctx.stream>>>(d,source,left,right,dst,ctx.err);
    };
    auto multiply=[&](SingletBlockView dst,SingletBlockView a,SingletBlockView v,bool adjoint=false) {
        if (adjoint) singlet_multiply<true><<<b,128,0,ctx.stream>>>(d,a,v,dst,ctx.err);
        else singlet_multiply<false><<<b,128,0,ctx.stream>>>(d,a,v,dst,ctx.err);
    };
    const auto a=w.work[0], h=w.work[1], tmp=w.work[2], v=w.work[3];
    load(v,outer.v);
    load(a,greens[15-spin],1); load(h,greens[8+spin]); multiply(tmp,h,a); multiply(w.lu,tmp,v);
    load(a,greens[12+spin],1); multiply(w.ru,v,a,true);
    load(a,greens[11-spin]); multiply(w.ld,a,v);
    load(a,greens[16+spin],1,1); load(h,greens[7-spin]); multiply(tmp,a,h); multiply(w.rd,v,tmp,true);
    load(a,greens[8+spin]); load(h,greens[7-spin],1); multiply(w.cross,a,h);
    const Z *up=greens[2+spin],*dn=greens[3-spin];
    singlet_fast_policy<<<b,128,0,ctx.stream>>>(t,up,dn,w.lu,w.ru,w.ld,w.rd,w.cross,w.fast);
    if (w.mode_sums) {
        require(w.nmodes==t.modes,"singlet physics mode count mismatch");
        if (!spin) singlet_mode_indices<<<(t.modes+127)/128,128,0,ctx.stream>>>(t,w.mode_sums);
    }
    singlet_outer_copy<<<b,128,0,ctx.stream>>>(outer.polynomial,w.largest+1,
                                              w.outer+size_t(spin)*b*(w.largest+1));
    for (int kind=0;kind<4;++kind) if (w.ranks[kind]) {
        singlet_effective<0><<<b,128,0,ctx.stream>>>(t,spin,kind,dn,w.cross,a,w.fast,w.mode_sums,ctx.err);
        singlet_zeroth<<<b,128,0,ctx.stream>>>(d,a,up,w.zero,spin?nullptr:w.mid[kind],ctx.err);
        multiply(tmp,a,w.lu);
        singlet_diagonal<<<b,128,0,ctx.stream>>>(d,w.ru,tmp,false,w.single[kind],ctx.err);
        singlet_effective<1><<<b,128,0,ctx.stream>>>(t,spin,kind,up,w.cross,a,w.fast,w.mode_sums,ctx.err);
        multiply(tmp,a,w.ld);
        singlet_diagonal<<<b,128,0,ctx.stream>>>(d,w.rd,tmp,true,w.single[kind],ctx.err);
        singlet_effective<2><<<b,128,0,ctx.stream>>>(t,spin,kind,nullptr,w.cross,a,w.fast,w.mode_sums,ctx.err);
        multiply(tmp,a,w.ld);
        singlet_diagonal<<<b,128,0,ctx.stream>>>(d,w.ru,tmp,true,w.single[kind],ctx.err);
        if (w.ranks[kind]>1) {
            SingletTilts tilts{w.lu,w.ru,w.ld,w.rd};
            SingletPairMatrices pair_work{w.left,w.right,w.x,w.y};
            singlet_pair_dense<<<b,128,0,ctx.stream>>>(t,spin,kind,tilts,pair_work,w.fast,w.pair[kind],ctx.err);
            singlet_pair_wide<<<b,128,0,ctx.stream>>>(t,spin,kind,tilts,w.fast,w.pair[kind],ctx.err);
        }
        singlet_exterior_sum<<<dim3(b,w.ranks[kind]),128,0,ctx.stream>>>(
            outer.polynomial,w.zero,w.single[kind],w.pair[kind],w.ranks[kind],
            w.result[kind]+size_t(spin)*b*w.ranks[kind],ctx.err);
    }
    launch_check();
}
__global__ void singlet_write_result(int batch,int rank,int max_rank,int outer_stride,int component,
                                     double amplitude,int width,int offset,const ScaledComplex* values,
                                     const ScaledComplex* middle,const Scaled* outer,double* out,
                                     DeviceError* err) {
    int b=blockIdx.x*blockDim.x+threadIdx.x;
    if (b>=batch) return;
    size_t k=size_t(b)*max_rank+rank-1;
    ScaledComplex sum=values[k];
    sum.add(values[k+size_t(batch)*max_rank]);
    sum.multiply(.5); sum.multiply(amplitude);
    size_t j=size_t(b)*outer_stride+rank;
    Scaled two=outer[j];
    two+=outer[j+size_t(batch)*outer_stride];
    double x=sum.component(component),m=middle[b].component(component),
           y=(two*Scaled::normalized(.5)).value();
    if (!(isfinite(x) && isfinite(m) && isfinite(y))) error(err,433,b,-1,offset);
    out+=size_t(b)*3*width+offset;
    out[0]=x;out[width]=m;out[2*width]=y;
}
inline void write_triple_singlet(Context& ctx,const TripleSingletWorkspace& w,int rank,int kind,
                                 int component,double amplitude,int width,int offset,double* out) {
    singlet_write_result<<<(w.batch+127)/128,128,0,ctx.stream>>>(w.batch,rank,w.ranks[kind],w.largest+1,
        component,amplitude,width,offset,w.result[kind],w.mid[kind],w.outer,out,ctx.err);
    launch_check();
}
} // namespace dqcuda
