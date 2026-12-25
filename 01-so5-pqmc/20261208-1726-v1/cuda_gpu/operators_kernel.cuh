#pragma once
#include "correlators_kernel.cuh"
#include "plan_validation.cuh"
#include "spin_plan.cuh"

namespace dqcuda {
struct OperatorWorkspace {
    SpinSVD spin;
    ScaledComplex* sums;
    Z *matrices, *vevs;
    PairTensorTerm* terms;
    int *inverse_offsets, *inverse_orbitals;
    double* old;
    OperatorWorkspace(Arena& a, const HostOperatorPlan& p, int batch, Context* upload=nullptr)
        : spin(a,2*p.n,batch,p.max_rank,p.insertions) {
        sums=a.take<ScaledComplex>(product(size_t(batch),p.spin_count));
        matrices=a.take<Z>(p.matrices.size());
        terms=a.take<PairTensorTerm>(p.terms.size());
        inverse_offsets=a.take<int>(p.inverse_offsets.size());
        inverse_orbitals=a.take<int>(p.inverse_orbitals.size());
        vevs=a.take<Z>(p.gevp?size_t(4)*batch:0);
        old=a.take<double>(p.legacy?size_t(60)*batch:0);
        if (upload) {
            static_assert(sizeof(PlanComplex)==sizeof(Z),"operator upload ABI");
            if (!p.matrices.empty())
                cuda_check(cudaMemcpyAsync(matrices,p.matrices.data(),p.matrices.size()*sizeof(Z),
                                           cudaMemcpyHostToDevice,upload->stream));
            copy(*upload,terms,p.terms.data(),p.terms.size(),cudaMemcpyHostToDevice);
            copy(*upload,inverse_offsets,p.inverse_offsets.data(),p.inverse_offsets.size(),cudaMemcpyHostToDevice);
            copy(*upload,inverse_orbitals,p.inverse_orbitals.data(),p.inverse_orbitals.size(),cudaMemcpyHostToDevice);
        }
    }
};

// Pack the legacy 20-column stride into the requested (un-padded) plan layout.
__global__ void plan_pack_legacy(int width, int offset, dq_cuda_channel_desc s, int k,
                                 const double* old, double* out) {
    const int j=threadIdx.x, chain=blockIdx.x;
    if (j>=s.width) return;
    old+=size_t(chain)*60;
    out+=size_t(chain)*3*width+offset+j;
    if (s.opcode==OP_PAIR_SINGLET_BLOCK) {
        out[0]=s.scale*s.scale*old[10+3*(j/k)+j%k];
        if (j<k) {
            out[width]=s.scale*old[30+j];
            out[2*width]=s.scale*old[50+j];
        }
    } else {
        int slot=s.legacy_slot<0?19:s.legacy_slot;
        // Legacy tensor_T already incorporates its scale=2 convention.
        double amp=s.legacy_slot<0?s.scale:1.;
        out[0]=amp*amp*old[slot];
        out[width]=amp*old[20+slot];
        out[2*width]=amp*old[40+slot];
    }
}

// The common preset runs the v4 evaluator once. Partial plans must only
// evaluate requested families (unrelated quartic or tensor results may overflow).
inline void plan_legacy(Context& c, const dq_cuda_tables& t, unsigned families,
                        CorrelatorWorkspace& w, int s1, int s2, const Z* u1, const Z* d1,
                        const Z* u2, const Z* d2, const Z* hu, const Z* hd,
                        const Z* gu, const Z* gd, double* out) {
    if (families==7) {
        correlate(c,t,w,s1,s2,u1,d1,u2,d2,hu,hd,gu,gd,out);
        return;
    }
    const int d=2*t.n;
    auto product_nn=[&](const Z* a,const Z* b,Z* o) {
        transport_product(c,t.n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,d,a,b,o,w.batch);
    };
    zero(c,out,size_t(60)*w.batch);
    if (families&1) {
        corr_bilinear_kernel<<<dim3(w.batch,3),128,0,c.stream>>>(
            t,w.batch,u1,d1,u2,d2,hu,hd,gu,gd,out,c.err);
        launch_check();
    }
    if (families&2) {
        for (int s=0; s<2; ++s) {
            const Z* green=s?gd:gu;
            const Z* hole=s?hu:hd;
            tensor_metric_kernel<<<(w.mat+127)/128,128,0,c.stream>>>(d,w.mat,green,w.zz);
            launch_check();
            product_nn(w.zz,hole,w.base);
            tensor_reduce_kernel<<<w.batch,128,0,c.stream>>>(
                d,w.batch,0,1.,w.base,w.l0,w.m0,w.ll,out,c.err);
            launch_check();
            for (int diff=0; diff<=(t.avg?std::min(t.n-1,1):0); ++diff)
                for (int tr=0; tr<=(diff!=0); ++tr) {
                    tensor_prepare_kernel<<<(w.mat+127)/128,128,0,c.stream>>>(
                        t,w.batch,green,hole,w.yg,w.yh,1,diff,tr);
                    launch_check();
                    product_nn(w.yg,hole,w.l0);
                    product_nn(w.zz,w.yh,w.m0);
                    product_nn(w.yg,w.yh,w.ll);
                    tensor_reduce_kernel<<<w.batch,128,0,c.stream>>>(
                        d,w.batch,1,t.avg?3.:1.,w.base,w.l0,w.m0,w.ll,out,c.err);
                    launch_check();
                }
        }
    }
    if (families&4) {
        bubble(c,t,w,gu,gd,w.gt); bubble(c,t,w,hu,hd,w.lt);
        for (int op=0; op<4; ++op) {
            product_nn(w.op(s2,op,0),gd,w.products+2*op*w.mat);
            product_nn(w.op(s2,op,1),gu,w.products+(2*op+1)*w.mat);
            product_nn(w.op(s1,op,0),hd,w.products+(8+2*op)*w.mat);
            product_nn(w.op(s1,op,1),hu,w.products+(9+2*op)*w.mat);
        }
        corr_quartic_kernel<<<dim3(w.batch,10),128,0,c.stream>>>(
            t,w.batch,w.mean(s1,0),w.mean(s2,0),w.products,w.gt,w.lt,out,c.err);
        launch_check();
    }
}

__global__ void plan_repeat_ops(size_t count, size_t dd, const Z* a, const Z* b, Z* al, Z* ar) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<count) { al[i]=a[i%dd]; ar[i]=b[i%dd]; }
}
__device__ inline double plan_part(Z value,int component) { return component?value.y:value.x; }

template<bool Diag>
__global__ void plan_one_body_result(int d, int width, int offset, int magnetic,
                                     bool final_component, Z* magnetic_sum,
                                     dq_cuda_channel_desc s, const Z* al, const Z* ar,
                                     const Z* u1, const Z* d1, const Z* u2, const Z* d2,
                                     const Z* x0, const Z* y0, const Z* x1, const Z* y1,
                                     double* out, DeviceError* err) {
    const int chain=blockIdx.x;
    size_t dd=size_t(d)*d, begin=size_t(chain)*dd;
    Z sum=z(0), late=z(0), early=z(0);
    for (size_t i=threadIdx.x; i<dd; i+=blockDim.x) {
        size_t tr=i/d+(i%d)*d;
        sum=add(sum,add(mul(x0[begin+i],y0[begin+tr]),mul(x1[begin+i],y1[begin+tr])));
        if constexpr (Diag) {
            // Tr(A_L^H rho_late) and Tr(A_R rho_early).
            late=add(late,mul(conjz(al[i]),add(u2[begin+i],scale(d2[begin+i],s.spin_sign))));
            early=add(early,mul(ar[i],add(u1[begin+tr],scale(d1[begin+tr],s.spin_sign))));
        }
    }
    sum=corr_block_sum(sum);
    if constexpr (Diag) { late=corr_block_sum(late); early=corr_block_sum(early); }
    if (!threadIdx.x) {
        double* slot=out+size_t(chain)*3*width+offset;
        if constexpr (Diag) {
            sum=add(sum,mul(late,early));
            if (!magnetic) {
                slot[width]=s.scale*plan_part(late,s.component);
                slot[2*width]=s.scale*plan_part(early,s.component);
            }
        }
        if (magnetic) sum=add(magnetic_sum[chain],sum);
        magnetic_sum[chain]=sum;
        if (!finite_z(sum)) error(err,309,chain,-1,offset);
        if (final_component)
            slot[0]=plan_part(sum,s.component)*s.scale*s.scale/(s.avg_spatial?2*s.ell+1:1);
    }
}
inline void plan_one_body(Context& c, const OperatorEntry& e, int width,
                          OperatorWorkspace& op, CorrelatorWorkspace& w,
                          const Z* u1,const Z* d1,const Z* u2,const Z* d2,
                          const Z* hu,const Z* hd,const Z* gu,const Z* gd,double* out) {
    const int d=2*w.n;
    size_t dd=size_t(d)*d;
    bool diag=e.desc.opcode==OP_DIAG_1BODY;
    Z *x=w.products, *y=x+w.mat, *v=y+w.mat, *z1=v+w.mat;
    for (size_t j=0; j<e.left.size(); ++j) {
        const Z *al=op.matrices+size_t(e.left[j])*dd, *ar=op.matrices+size_t(e.right[j])*dd;
        plan_repeat_ops<<<(w.mat+127)/128,128,0,c.stream>>>(w.mat,dd,al,ar,w.yg,w.yh);
        launch_check();
        transport_product(c,w.n,CUBLAS_OP_C,CUBLAS_OP_N,d,d,d,w.yg,gu,x,w.batch);
        transport_product(c,w.n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,d,w.yh,diag?hu:hd,y,w.batch);
        transport_product(c,w.n,CUBLAS_OP_C,CUBLAS_OP_N,d,d,d,w.yg,gd,v,w.batch);
        transport_product(c,w.n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,d,w.yh,diag?hd:hu,z1,w.batch);
        if (diag)
            plan_one_body_result<true><<<w.batch,128,0,c.stream>>>(d,width,e.offset,int(j),
                j+1==e.left.size(),w.l0,e.desc,
                al,ar,u1,d1,u2,d2,x,y,v,z1,out,c.err);
        else
            plan_one_body_result<false><<<w.batch,128,0,c.stream>>>(d,width,e.offset,int(j),
                j+1==e.left.size(),w.l0,e.desc,
                al,ar,u1,d1,u2,d2,x,y,v,z1,out,c.err);
        launch_check();
    }
}

// Each thread owns exactly one effective matrix element. Gathering gives a
// fixed addition order across chains, including degenerate/repeated partners.
template<bool Up>
__global__ void plan_tensor_effective(dq_cuda_tables t, size_t mat, const PairTensorTerm* terms,
                                      int count, bool adjoint, const int* inverse_offsets,
                                      const int* inverse_orbitals, const Z* other, Z* dest) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i>=mat) return;
    const int d=2*t.n;
    size_t dd=size_t(d)*d, elem=i%dd;
    const int row=elem%d, col=elem/d;
    other+=i-elem;
    Z eff=z(0);
    for (int j=0; j<count; ++j) {
        const auto term=terms[j];
        const int q=adjoint?term.p:term.q, p=adjoint?term.q:term.p;
        const int qa=q*t.n+row/2, pa=p*t.n+col/2;
        if constexpr (Up) {
            int cd=2*t.partner[qa]+1-(row&1), ad=2*t.partner[pa]+1-(col&1);
            double weight=term.weight*t.pair[qa]*t.pair[pa];
            eff=add(eff,scale(other[ad+size_t(cd)*d],weight));
        } else {
            for (int xi=inverse_offsets[qa]; xi<inverse_offsets[qa+1]; ++xi) {
                int x=inverse_orbitals[xi], cu=2*x+1-(row&1);
                double coeff=term.weight*t.pair[q*t.n+x];
                for (int yi=inverse_offsets[pa]; yi<inverse_offsets[pa+1]; ++yi) {
                    int y=inverse_orbitals[yi], au=2*y+1-(col&1);
                    eff=add(eff,scale(other[au+size_t(cu)*d],coeff*t.pair[p*t.n+y]));
                }
            }
        }
    }
    dest[i]=eff;
}
__global__ void plan_tensor_mean(int d, const Z* eff, const Z* up, Z* vev) {
    size_t dd=size_t(d)*d, begin=size_t(blockIdx.x)*dd;
    Z sum=z(0);
    for (size_t i=threadIdx.x; i<dd; i+=blockDim.x)
        sum=add(sum,mul(eff[begin+i], up[begin+i/d+d*(i%d)]));
    sum=corr_block_sum(sum);
    if (!threadIdx.x) vev[blockIdx.x]=sum;
}
__global__ void plan_tensor_result(int d,int modes,int width,int offset,int component,int divisor,
                                   const Z* late_up,const Z* late_dn,const Z* early_up,
                                   const Z* early_dn,const Z* late,const Z* early,const Z* gt,
                                   const Z* lt,const PairTensorTerm* l,int nl,
                                   const PairTensorTerm* r,int nr,double* out,DeviceError* err) {
    const int chain=blockIdx.x;
    size_t dd=size_t(d)*d,begin=size_t(chain)*dd;
    Z sum=z(0);
    for (size_t i=threadIdx.x; i<dd; i+=blockDim.x) {
        size_t tr=i/d+d*(i%d);
        sum=add(sum,add(mul(late_up[begin+i],early_up[begin+tr]),
                        mul(late_dn[begin+i],early_dn[begin+tr])));
    }
    const size_t bubble_begin=size_t(chain)*modes*modes;
    for (int k=threadIdx.x; k<nl*nr; k+=blockDim.x) {
        auto a=l[k/nr], b=r[k%nr];
        Z value=mul(gt[bubble_begin+a.q+size_t(b.q)*modes],lt[bubble_begin+b.p+size_t(a.p)*modes]);
        sum=add(sum,scale(value,a.weight*b.weight));
    }
    if (!threadIdx.x) sum=add(sum,mul(late[chain],early[chain]));
    sum=corr_block_sum(sum);
    if (!threadIdx.x) {
        if (!finite_z(sum)) error(err,309,chain,-1,offset);
        out[size_t(chain)*3*width+offset]+=plan_part(sum,component)/divisor;
    }
}
inline void plan_gevp(Context& c, const dq_cuda_tables& t, const OperatorEntry& e, int width,
                      OperatorWorkspace& op, CorrelatorWorkspace& w,const Z* u1,const Z* d1,
                      const Z* u2,const Z* d2,const Z* hu,const Z* hd,const Z* gu,const Z* gd,
                      double* out) {
    int nm=e.desc.avg_spatial?5:1, k=1+(t.n>=4), d=2*t.n;
    for (int m=0; m<nm; ++m) {
        for (int late=0; late<=1; ++late)
            for (int j=0; j<k; ++j) {
                const TensorSpan span=e.tensors[j*nm+m];
                const PairTensorTerm* terms=op.terms+span.first;
                const Z* up=late?u2:u1;
                const Z* dn=late?d2:d1;
                int slot=late*k+j;
                plan_tensor_effective<true><<<(w.mat+127)/128,128,0,c.stream>>>(t,w.mat,terms,
                    span.count,late,op.inverse_offsets,op.inverse_orbitals,dn,w.yg);
                launch_check();
                plan_tensor_effective<false><<<(w.mat+127)/128,128,0,c.stream>>>(t,w.mat,terms,
                    span.count,late,op.inverse_offsets,op.inverse_orbitals,up,w.yh);
                launch_check();
                plan_tensor_mean<<<w.batch,128,0,c.stream>>>(d,w.yg,up,op.vevs+size_t(slot)*w.batch);
                launch_check();
                Z* products=w.products+size_t(2*slot)*w.mat;
                transport_product(c,t.n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,d,w.yg,late?gu:hu,
                                  products,w.batch);
                transport_product(c,t.n,CUBLAS_OP_N,CUBLAS_OP_N,d,d,d,w.yh,late?gd:hd,
                                  products+w.mat,w.batch);
            }
        for (int i=0; i<k; ++i)
            for (int j=0; j<k; ++j) {
                const TensorSpan a=e.tensors[i*nm+m], b=e.tensors[j*nm+m];
                const Z* v=w.products+2*size_t(k+i)*w.mat;
                const Z* u=w.products+2*size_t(j)*w.mat;
                plan_tensor_result<<<w.batch,128,0,c.stream>>>(d,t.modes,width,e.offset+i*k+j,
                    e.desc.component,nm,v,v+w.mat,u,u+w.mat,op.vevs+size_t(k+i)*w.batch,
                    op.vevs+size_t(j)*w.batch,w.gt,w.lt,op.terms+a.first,a.count,
                    op.terms+b.first,b.count,out,c.err);
                launch_check();
            }
    }
}

__global__ void plan_finite(size_t count,int width,const double* out,DeviceError* err) {
    size_t i=size_t(blockIdx.x)*blockDim.x+threadIdx.x;
    if (i<count && !isfinite(out[i]))
        error(err,309,int(i/(3*size_t(width))),-1,int(i%width));
}
inline void correlate_plan(Context& c,const dq_cuda_tables& t,const HostOperatorPlan& p,
                           OperatorWorkspace& op,CorrelatorWorkspace& w,int s1,int s2,
                           const Z* u1,const Z* d1,const Z* u2,const Z* d2,
                           const Z* hu,const Z* hd,const Z* gu,const Z* gd,double* out) {
    size_t rows=product(size_t(3)*p.width,w.batch);
    zero(c,out,rows);
    if (p.legacy)
        plan_legacy(c,t,p.families,w,s1,s2,u1,d1,u2,d2,hu,hd,gu,gd,op.old);
    if (p.gevp && !(p.families&4)) {
        bubble(c,t,w,gu,gd,w.gt);
        bubble(c,t,w,hu,hd,w.lt);
    }
    size_t dd=size_t(4)*t.n*t.n;
    if (p.max_rank) {
        zero(c,op.sums,size_t(w.batch)*p.spin_count);
        for (int spin=0; spin<2; ++spin) {
            prepare_spin(c,op.spin,spin?hu:hd);
            for (const auto& e:p.entries) {
                if (e.spin_index<0) continue;
                auto* sums=op.sums+size_t(w.batch)*e.spin_index;
                if (e.desc.opcode==OP_SPIN_RAISING_PURE)
                    add_spin_component(c,op.spin,e.desc.rank,nullptr,nullptr,sums);
                else
                    for (size_t i=0; i<e.left.size(); ++i)
                        add_spin_component(c,op.spin,e.desc.rank,op.matrices+dd*e.left[i],
                                           op.matrices+dd*e.right[i],sums);
            }
        }
    }
    for (const auto& e:p.entries) {
        if (e.spin_index>=0)
            finish_spin(c,w.batch,op.sums+size_t(w.batch)*e.spin_index,e.desc,p.width,e.offset,out);
        else if (e.desc.opcode==OP_PAIR_STRESS_GEVP)
            plan_gevp(c,t,e,p.width,op,w,u1,d1,u2,d2,hu,hd,gu,gd,out);
        else if (e.desc.legacy_slot>=0 || e.desc.opcode==OP_PAIR_SINGLET_BLOCK ||
                 e.desc.opcode==OP_PAIR_STRESS) {
            plan_pack_legacy<<<w.batch,32,0,c.stream>>>(p.width,e.offset,e.desc,1+(t.n>=3)+(t.n>=5),
                                                         op.old,out);
            launch_check();
        } else
            plan_one_body(c,e,p.width,op,w,u1,d1,u2,d2,hu,hd,gu,gd,out);
    }
    plan_finite<<<(rows+127)/128,128,0,c.stream>>>(rows,p.width,out,c.err);
    launch_check();
}

// Only this diagnostic ABI crosses from row-major to the sampler's column-major
// Green matrices. Slot order is [u1,d1,u2,d2,hu,hd,gu,gd], then chain.
template<class PrimitiveType>
inline void measure_pair_plan(PrimitiveType& primitive,const dq_cuda_tables* host,
                              const dq_cuda_operator_plan* plan,int batch,
                              const void* greens_row_major,double* out) {
    require(host && plan && greens_row_major && out && batch>0 && batch<=INT_MAX/128,
            "invalid pair measurement input");
    auto t=primitive.tables(host);
    HostOperatorPlan p(*host,*plan);
    const int d=2*t.n;
    const size_t dd=size_t(d)*d, mat=product(size_t(batch),dd);
    std::vector<Z> columns(product(8,mat));
    auto* bytes=static_cast<const unsigned char*>(greens_row_major);
    for (size_t matrix=0; matrix<8*size_t(batch); ++matrix)
        for (int r=0; r<d; ++r)
            for (int col=0; col<d; ++col) {
                Z a;
                std::memcpy(&a,bytes+(matrix*dd+size_t(r)*d+col)*sizeof(Z),sizeof(a));
                require(std::isfinite(a.x) && std::isfinite(a.y),"nonfinite Green function");
                columns[matrix*dd+r+size_t(col)*d]=a;
            }
    if (p.max_rank) {
        for (int spin=0; spin<2; ++spin)
            for (int chain=0; chain<batch; ++chain) {
                const Z* h=columns.data()+size_t(5-spin)*mat+size_t(chain)*dd;
                const Z* g=columns.data()+size_t(6+spin)*mat+size_t(chain)*dd;
                for (int r=0; r<d; ++r)
                    for (int col=0; col<d; ++col) {
                        Z ref=scale(conjz(h[col+size_t(r)*d]),((r^col)&1)?-1.:1.);
                        Z v=g[r+size_t(col)*d];
                        double tol=32*DBL_EPSILON*std::max(std::abs(ref.x),std::abs(ref.y));
                        require(std::abs(v.x-ref.x)<=tol && std::abs(v.y-ref.y)<=tol,
                                "spin-raising measurement violates G = J H^H J");
                    }
            }
    }
    auto& c=primitive.ctx;
    const Z* gs=primitive.template input<Z>(columns.size(),columns.data());
    size_t rows=product(size_t(3)*p.width,batch);
    double* result=primitive.template alloc<double>(rows);
    Arena size;
    OperatorWorkspace sizing(size,p,batch);
    Arena arena(primitive.template alloc<unsigned char>(size.used));
    OperatorWorkspace op(arena,p,batch,&c);
    CorrelatorWorkspace w(t.n,batch,t.modes,2,primitive.template alloc<unsigned char>(
        CorrelatorWorkspace::bytes(t.n,batch,t.modes,2)));
    if (p.families&4) {
        cache_effective(c,t,w,0,gs,gs+mat);
        cache_effective(c,t,w,1,gs+2*mat,gs+3*mat);
    }
    correlate_plan(c,t,p,op,w,0,1,gs,gs+mat,gs+2*mat,gs+3*mat,
                   gs+4*mat,gs+5*mat,gs+6*mat,gs+7*mat,result);
    primitive.check();
    primitive.result(out,result,rows);
}
} // namespace dqcuda
