#pragma once
#include "correlators_kernel.cuh"
#include "triple_validation.cuh"

namespace dqcuda {
// Wick's 4N-dimensional spin matrix is block diagonal. A flip source has
// one off-diagonal spin block, a density has two diagonal blocks. Keep the
// 2N-dimensional orbital products and follow the spin index around each
// trace; the two flip orientations reuse the same products.
struct TripleOneBodyWorkspace {
    int d,batch;
    size_t mat;
    Z *source{}, *products{}, *cycles{}, *sums{};
    TripleOneBodyWorkspace(Arena& a,int n,int b,bool enabled)
        : d(2*n),batch(b),mat(product(size_t(b)*d,d)) {
        if (!enabled) return;
        source=a.take<Z>(mat);
        products=a.take<Z>(product(18,mat));
        cycles=a.take<Z>(product(4,mat));
        sums=a.take<Z>(size_t(3)*b);
    }
    __host__ __device__ Z* at(int a,int b,int spin) const {
        return products+(2*(a*3+b)+spin)*mat;
    }
};
__global__ void triple_copy_source(size_t count,int dd,const Z* matrix,Z* out) {
    size_t k=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (k<count) out[k]=matrix[k%dd];
}
__device__ inline Z triple_source_trace(int d,size_t off,const Z* a) {
    Z total=z(0.);
    for (int i=threadIdx.x;i<d;i+=blockDim.x) total=add(total,a[off+i+i*d]);
    return corr_block_sum(total);
}
__device__ inline Z triple_source_trace2(int d,size_t off,const Z* a,const Z* b) {
    Z total=z(0.);
    for (int i=threadIdx.x;i<d*d;i+=blockDim.x)
        total=add(total,mul(a[off+i],b[off+i/d+(i%d)*d]));
    return corr_block_sum(total);
}
__global__ void triple_onebody_term(TripleOneBodyWorkspace w,dq_cuda_triple_channel_desc s,
                                    int width,int offset,int term_index,Z coefficient,
                                    double* output,DeviceError* err) {
    if (block_failed(err)) return;
    const int b=blockIdx.x, d=w.d;
    const size_t off=size_t(b)*d*d;
    const bool diagonal=s.kind==1;
    Z early=z(0),middle=z(0),late=z(0),em=z(0),ml=z(0);
    Z outer=z(0),connected_outer=z(0),cycles=z(0);
    for (int spin=0;spin<2;++spin) {
        int h=diagonal?spin:1-spin;
        double sm=spin?s.sm:1., se=spin?s.s1:1., sl=spin?s.s2:1.;
        double sign=spin?s.conjugate_sign:1.;
        double orient=diagonal?1.:.5*sign;
        middle=add(middle,scale(triple_source_trace(d,off,w.at(1,1,spin)),sm));
        if (diagonal) {
            early=add(early,scale(triple_source_trace(d,off,w.at(0,0,spin)),se));
            late=add(late,scale(triple_source_trace(d,off,w.at(2,2,spin)),sl));
            em=add(em,scale(triple_source_trace2(d,off,w.at(0,1,spin),w.at(1,0,spin)),se*sm));
            ml=add(ml,scale(triple_source_trace2(d,off,w.at(1,2,spin),w.at(2,1,spin)),sm*sl));
        }
        // The minus Wick sign on the backwards particle edge cancels the
        // minus permutation sign of a two-cycle. The two three-cycles have
        // respectively two, and one, backwards edges.
        Z el=triple_source_trace2(d,off,w.at(0,2,h),w.at(2,0,spin));
        outer=add(outer,scale(el,diagonal?se*sl:.5));
        connected_outer=add(connected_outer,scale(el,diagonal?se*sl:orient));
        Z first=triple_source_trace2(d,off,w.cycles+2*spin*w.mat,w.at(0,2,h));
        Z second=triple_source_trace2(d,off,w.cycles+(2*spin+1)*w.mat,w.at(1,2,h));
        if (diagonal) cycles=add(cycles,scale(sub(first,second),se*sm*sl));
        else cycles=add(cycles,scale(sub(scale(first,sm),scale(second,h?s.sm:1.)),orient));
    }
    if (!threadIdx.x) {
        Z value=add(cycles,mul(connected_outer,middle));
        if (diagonal) {
            Z el=mul(early,late);
            value=add(value,add(mul(el,middle),add(mul(em,late),mul(ml,early))));
            outer=add(outer,el);
            connected_outer=outer;
        }
        Z* sums=w.sums+3*size_t(b);
        sums[0]=add(sums[0],mul(coefficient,value));
        sums[1]=add(sums[1],mul(coefficient,middle));
        sums[2]=add(sums[2],mul(coefficient,outer));
        double* out=output+size_t(b)*3*width+offset+1+2*term_index;
        out[width]=middle.x; out[width+1]=middle.y;
        out[2*width]=connected_outer.x; out[2*width+1]=connected_outer.y;
        if (!finite_z(middle) || !finite_z(connected_outer)) error(err,434,b,-1,offset);
    }
}
__global__ void triple_onebody_finish(int batch,int width,int offset,int component,double scale_factor,
                                      const Z* sums,double* output,DeviceError* err) {
    int b=blockIdx.x*blockDim.x+threadIdx.x;
    if (b>=batch) return;
    for (int row=0;row<3;++row) {
        Z value=sums[3*size_t(b)+row];
        double v=(row==0?scale_factor:1.)*(component?value.y:value.x);
        if (!isfinite(v)) error(err,434,b,-1,offset);
        output[(size_t(b)*3+row)*width+offset]=v;
    }
}
inline int triple_green_slot(int a,int b,int spin) {
    if (a==b) return 2*a+spin;
    int lo=std::min(a,b),hi=std::max(a,b);
    int pair=lo==1?1:(hi==1?0:2);
    return 6+4*pair+2*(a>b)+spin;
}
inline void triple_onebody(Context& c,const HostTriplePlan& plan,const dq_cuda_triple_channel_desc& s,
                           int offset,const Z* device_matrices,const Z* const* greens,
                           const TripleOneBodyWorkspace& w,double* out) {
    const int d=w.d;
    size_t dd=size_t(d)*d;
    zero(c,w.sums,size_t(w.batch)*3);
    auto product=[&](const Z* a,const Z* b,Z* dst) {
        transport_product(c,plan.n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,d,a,b,dst,w.batch);
    };
    for (int k=0;k<s.nterms;++k) {
        const auto& term=plan.terms[s.first_term+k];
        // The term pool already contains the public late operator's adjoint.
        for (int a=0;a<3;++a) {
            int id=a==0?term.early:(a==1?term.mid:term.late);
            triple_copy_source<<<(w.mat+127)/128,128,0,c.stream>>>(w.mat,int(dd),device_matrices+size_t(id)*dd,w.source);
            for (int b=0;b<3;++b) for (int spin=0;spin<2;++spin) {
                if (!s.kind && a==b && a!=1) continue;
                product(w.source,greens[triple_green_slot(a,b,spin)],w.at(a,b,spin));
            }
        }
        for (int spin=0;spin<2;++spin) {
            int h=s.kind?spin:1-spin;
            product(w.at(2,1,spin),w.at(1,0,spin),w.cycles+2*spin*w.mat);
            product(w.at(2,0,spin),w.at(0,1,h),w.cycles+(2*spin+1)*w.mat);
        }
        triple_onebody_term<<<w.batch,128,0,c.stream>>>(w,s,plan.width,offset,k,
                                                        z(term.real,term.imag),out,c.err);
        launch_check();
    }
    triple_onebody_finish<<<(w.batch+127)/128,128,0,c.stream>>>(w.batch,plan.width,offset,
                                                                 s.component,s.scale,w.sums,out,c.err);
    launch_check();
}
} // namespace dqcuda
