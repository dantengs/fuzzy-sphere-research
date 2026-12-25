#pragma once
#include "operators_kernel.cuh"
#include "triple_validation.cuh"
#include "triple_spin.cuh"
#include "triple_singlet.cuh"
#include "triple_onebody.cuh"

namespace dqcuda {
struct TripleWorkspace {
    int batch;
    SpinSVD middle,outer;
    TriplePureWorkspace pure;
    TripleSingletWorkspace singlet;
    TripleOneBodyWorkspace onebody;
    Scaled* sums;
    Z* matrices;

    TripleWorkspace(Arena& a,const dq_cuda_tables& t,const HostTriplePlan& p,int b,
                    Context* upload=nullptr)
        : batch(b),middle(a,2*t.n,b,p.ranks[0],p.exclusions[0],true),
          outer(a,2*t.n,b,p.ranks[1],p.exclusions[1],true),
          pure(a,2*t.n,b,p.max_ra,p.max_rb),singlet(a,t.n,b,p.singlet_ranks,t.modes),
          onebody(a,t.n,b,p.onebody),sums(a.take<Scaled>(product(b,p.pure_count))),
          matrices(a.take<Z>(p.matrices.size())) {
        static_assert(sizeof(Z)==sizeof(PlanComplex),"triple matrix upload ABI");
        if (upload && !p.matrices.empty())
            cuda_check(cudaMemcpyAsync(matrices,p.matrices.data(),p.matrices.size()*sizeof(Z),
                                       cudaMemcpyHostToDevice,upload->stream));
    }
};
inline void correlate_triple(Context& c,const dq_cuda_tables& t,const HostTriplePlan& p,
                             TripleWorkspace& w,const Z* const* g,double* out) {
    size_t rows=product(size_t(3)*p.width,w.batch);
    zero(c,out,rows);
    zero(c,w.sums,size_t(w.batch)*p.pure_count);
    for (int spin=0;spin<2;++spin) {
        const Z *middle=g[11-spin], *outer=g[15-spin];
        if (p.ranks[0]) prepare_spin(c,w.middle,middle);
        if (p.ranks[1]) prepare_spin(c,w.outer,outer);
        for (const auto& entry:p.entries) if (entry.pure_index>=0) {
            int a=entry.desc.rank1,b=entry.desc.rankm;
            triple_pure_spin(c,w.pure,a>=b?w.outer:w.middle,a>=b?middle:outer,
                             std::max(a,b),std::min(a,b),w.sums+size_t(entry.pure_index)*w.batch);
        }
        prepare_triple_singlet(c,t,w.singlet,g,w.outer,spin);
    }
    for (const auto& entry:p.entries) {
        const auto& s=entry.desc;
        if (s.opcode==1)
            finish_triple_pure(c,w.batch,w.sums+size_t(entry.pure_index)*w.batch,s,p.width,entry.offset,out);
        else if (s.opcode==2)
            triple_onebody(c,p,s,entry.offset,w.matrices,g,w.onebody,out);
        else
            write_triple_singlet(c,w.singlet,s.rank1,s.kind,s.component,s.scale,p.width,entry.offset,out);
    }
    plan_finite<<<(rows+127)/128,128,0,c.stream>>>(rows,p.width,out,c.err);
    launch_check();
}

template<class PrimitiveType>
inline void measure_triple_plan(PrimitiveType& primitive,const dq_cuda_tables& host,
                                const HostTriplePlan& p,int batch,const void* raw,double* out) {
    auto t=primitive.tables(&host);
    int d=2*t.n;
    size_t dd=size_t(d)*d,mat=product(batch,dd);
    std::vector<Z> columns(product(18,mat));
    auto* bytes=static_cast<const unsigned char*>(raw);
    for (size_t i=0;i<size_t(18)*batch;++i)
        for (int r=0;r<d;++r) for (int c=0;c<d;++c) {
            Z v;
            std::memcpy(&v,bytes+(i*dd+size_t(r)*d+c)*sizeof(Z),sizeof(Z));
            require(std::isfinite(v.x) && std::isfinite(v.y),"nonfinite triple Green function");
            columns[i*dd+r+size_t(c)*d]=v;
        }
    for (int edge=0;edge<3;++edge) for (int spin=0;spin<2;++spin)
        for (int chain=0;chain<batch;++chain) {
            const Z* h=columns.data()+size_t(7+4*edge-spin)*mat+size_t(chain)*dd;
            const Z* g=columns.data()+size_t(8+4*edge+spin)*mat+size_t(chain)*dd;
            for (int r=0;r<d;++r) for (int c=0;c<d;++c) {
                Z ref=scale(conjz(h[c+size_t(r)*d]),((r^c)&1)?-1.:1.);
                Z v=g[r+size_t(c)*d];
                double tol=32*DBL_EPSILON*std::max(std::abs(ref.x),std::abs(ref.y));
                require(std::abs(v.x-ref.x)<=tol && std::abs(v.y-ref.y)<=tol,
                        "triple measurement violates G = J H^H J");
            }
        }
    auto& ctx=primitive.ctx;
    const Z* base=primitive.template input<Z>(columns.size(),columns.data());
    std::array<const Z*,18> g;
    for (size_t i=0;i<g.size();++i) g[i]=base+i*mat;
    size_t rows=product(size_t(3)*p.width,batch);
    double* result=primitive.template alloc<double>(rows);
    Arena size;
    TripleWorkspace sizing(size,t,p,batch);
    Arena arena(primitive.template alloc<unsigned char>(size.used));
    TripleWorkspace work(arena,t,p,batch,&ctx);
    correlate_triple(ctx,t,p,work,g.data(),result);
    primitive.check();
    primitive.result(out,result,rows);
}
} // namespace dqcuda
