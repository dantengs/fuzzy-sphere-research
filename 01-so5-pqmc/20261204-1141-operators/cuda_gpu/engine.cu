#include "sampler.cuh"
#include <array>
#include <exception>
#include <memory>

namespace dqcuda {
thread_local char message[640];
thread_local uint64_t last_counts[CertificateCountSize]{};
template<class F> const char* api(F f) noexcept {
    try { f();return nullptr; }
    catch(const std::exception& e) {std::snprintf(message,sizeof(message),"%s",e.what());}
    catch(...) {std::snprintf(message,sizeof(message),"unknown native CUDA failure");}
    return message;
}
const char* reason(int code) {
    switch(code) {
    case 100:case 102:return "nonfinite singular spectrum or overlap";
    case 101:return "bidiagonal SVD iteration did not converge";
    case 110:return "no strict Banach contraction inside the graph radius cutoff";
    case 111:case 233:return "unresolved occupied overlap";
    case 113:case 115:case 120:return "complete frame lost orthogonality";
    case 121:return "layer violates J-pseudo-unitary identity";
    case 234:return "near-node bridge contributes to the mixture";
    case 237:return "unresolved active bridge cannot support a force solve";
    case 239:return "singular LU outside the near-node interval";
    case 240:return "nonfinite or negative singular value";
    case 250:return "nonfinite Neumann overlap input";
    case 252:return "invalid cut scale or frame radius";
    case 253:return "uncertified two-sided cut overlap";
    case 254:return "certified cut has no usable LU factors for the requested solve";
    case 309:return "nonfinite operator plan Wick contraction";
    case 401:return "invalid step or proposal";
    case 402:return "invalid MH target, ratio or uniform";
    case 403:return "importance weight outside normal finite binary64 range";
    case 404:return "cross-slice determinant inconsistency";
    case 405:return "midpoint projector failed idempotency";
    case 406:return "invalid unequal-time triangular solve";
    case 407:return "nonfinite Green function";
    case 408:return "old log transport checkpoint mismatch";
    case 411:return "nonfinite two-layer formation or interior frame enclosure";
    case 412:return "two-layer product failed J-defect certificate";
    case 420:return "operator plan Jacobi SVD did not converge";
    case 421:return "invalid operator plan singular-vector basis or norm";
    case 422:return "nonfinite spin-raising insertion or output";
    case 433:return "nonfinite triple pair-singlet contraction";
    case 434:return "nonfinite triple one-body contraction";
    default:
        if(code<200)return "invalid frame transport, Gramian or QR pivot";
        if(code<210)return "invalid LU determinant or solve";
        if(code<220)return "invalid matrix exponential";
        if(code<230)return "nonfinite band contraction";
        if(code<300)return "invalid target or endpoint force";
        return "invalid midpoint or Wick measurement or accumulator";
    }
}
void check_device(DeviceError e) {
    if(e.code) {
        char desc[320];
        std::snprintf(desc,sizeof(desc),"%s (code %d, batch lane %d, slice %d, detail %d)",
                      reason(e.code),e.code,e.chain,e.slice,e.detail);
        throw std::runtime_error(desc);
    }
}
template<bool Scale>
__global__ void ieee_values(int count,const double* x,const int64_t* exponents,double* out) {
    int i=blockIdx.x*blockDim.x+threadIdx.x;
    if(i<count) {
        if constexpr (Scale) out[i]=corr_ldexp(x[i],exponents[i]);
        else out[i]=nextafter_up(x[i]);
    }
}
struct HostPage {
    void *p=nullptr;
    explicit HostPage(size_t bytes) {cuda_check(cudaMallocHost(&p,bytes));}
    ~HostPage(){if(p)cudaFreeHost(p);}
};
template<class T> void put(T* dest,const T* src,size_t n) {
    if(n && dest) std::memcpy(dest,src,n*sizeof(T));
}
const Z* complex_in(const void* p){return static_cast<const Z*>(p);}
Z* complex_out(void* p){return static_cast<Z*>(p);}

// The same allocator is used for sizing and binding. This makes chunk memory
// bounds include the runtime choice of Padé, QR, SVD, cache and replay storage.
dq_cuda_tables table_layout(Arena& a,const dq_cuda_tables& h,Context* c=nullptr) {
    int n=h.n;
    auto upload=[&](auto src,size_t count) {
        using T=std::remove_cv_t<std::remove_pointer_t<decltype(src)>>;
        T* dst=a.take<T>(count);
        if(c) copy(*c,dst,src,count,cudaMemcpyHostToDevice);
        return dst;
    };
    dq_cuda_tables t=h;
    t.bands=upload(h.bands,size_t(n)*n*n);t.harm=upload(h.harm,size_t(n)*9);
    t.pair=upload(h.pair,size_t(h.modes)*n);t.stress=upload(h.stress,2*n-1);
    t.cw=upload(h.cw,h.quartets);t.partner=upload(h.partner,size_t(h.modes)*n);
    t.group=upload(h.group,h.modes);t.quart=upload(h.quart,size_t(h.quartets)*4);
    t.pauli=upload(complex_in(h.pauli),4*h.channels);
    t.rotations=upload(complex_in(h.rotations),size_t(8)*n*n);
    return t;
}
void check_tables(const dq_cuda_tables& h) {
    dimensions(h.n,1);
    require(h.channels>=1 && h.channels<=4 && h.quartets>=1 && h.modes>=2*h.n-1 &&
            int64_t(h.modes)*h.modes<=INT_MAX && std::isfinite(h.generator_norm) &&
            h.generator_norm>=0 && std::isfinite(h.coupling),"invalid physics table dimensions");
    require(h.partner && h.group && h.quart && h.bands && h.harm && h.cw && h.pair && h.stress &&
            h.pauli && h.rotations,"missing physics table");
    for(int k=0;k<h.modes;++k) {
        require(h.group[k]>=0 && h.group[k]<=2 && (h.group[k]!=0 || k<2*h.n-1),"invalid Hahn group");
        require(k==0 || h.group[k]>=h.group[k-1],"Hahn groups must be sorted by channel");
        for(int j=0;j<h.n;++j) {
            int orb=h.partner[size_t(k)*h.n+j];
            require(orb>=0 && orb<h.n,"invalid Hahn partner");
        }
    }
    for(size_t i=0;i<size_t(4)*h.quartets;++i)
        require(h.quart[i]>=0 && h.quart[i]<h.n,"invalid contact quartet");
}
struct Primitive {
    Context ctx;
    std::vector<std::unique_ptr<Allocation>> buffers;
    template<class T> T* alloc(size_t count,const T* input=nullptr) {
        auto a=std::make_unique<Allocation>(product(count,sizeof(T)));
        T* ptr=static_cast<T*>(a->p);
        buffers.push_back(std::move(a));
        if(input) copy(ctx,ptr,input,count,cudaMemcpyHostToDevice);
        else zero(ctx,ptr,count);
        return ptr;
    }
    template<class T> T* input(size_t count,const T* v) {require(v,"missing input");return alloc<T>(count,v);}
    dq_cuda_tables tables(const dq_cuda_tables* h) {
        require(h,"missing tables");check_tables(*h);
        Arena size;table_layout(size,*h);
        Arena mem(alloc<unsigned char>(size.used));return table_layout(mem,*h,&ctx);
    }
    void check() {
        DeviceError e{};copy(ctx,&e,ctx.err,1,cudaMemcpyDeviceToHost);
        cuda_check(cudaStreamSynchronize(ctx.stream));check_device(e);
    }
    template<class T> void result(T* host,const T* device,size_t count) {
        require(host,"missing result buffer");
        cuda_check(cudaMemcpy(host,device,product(count,sizeof(T)),cudaMemcpyDeviceToHost));
    }
};
struct Sizes {size_t path,output,tables;
    size_t total() const {return plus(plus(path,output),tables);}
};
Sizes sizes(const dq_cuda_tables& t,const dq_cuda_config& f,const Schedule& sched,bool replay,
            const HostOperatorPlan* plan=nullptr,bool per_pair=false) {
    Arena arena,out,tbl;
    Work w(arena,t,f,sched,replay,plan);
    Outputs output(out,f,sched,w.nf,replay,plan?plan->width:0,per_pair);
    table_layout(tbl,t);
    return {arena.used,out.used,tbl.used};
}
int capacity(const dq_cuda_tables& t,dq_cuda_config f,const Schedule& sched,bool replay,
             const HostOperatorPlan* plan=nullptr,bool per_pair=false,int device_workers=1) {
    size_t free=0,total=0;cuda_check(cudaMemGetInfo(&free,&total));
    // Reserve 20 percent plus 128 MiB for context, cuBLAS, concurrent users
    // and allocator granularity. Fail before starting a partial trajectory.
    size_t usable=free-free/5,margin=size_t(128)<<20;
    require(device_workers>0,"invalid number of workers sharing the CUDA device");
    usable/=size_t(device_workers);
    size_t budget=usable>margin?usable-margin:0;
    int lo=0,hi=f.chains;
    while(lo<hi) {
        int mid=lo+(hi-lo+1)/2;f.chains=mid;
        if(sizes(t,f,sched,replay,plan,per_pair).total()<=budget)lo=mid;else hi=mid-1;
    }
    require(lo>0,"insufficient available CUDA memory for one chain");
    return lo;
}
// Query kernel attributes and set opt-in limits before enqueueing the path.
// shared_fits caches a kernel's full usable capacity, independent of N.
void prepare_dispatch(Context& c,int n) {
    shared_fits(c,band_assemble_projected_kernel,0);
    if(n<=16) {
        shared_fits(c,neumann_small_kernel,0);
        shared_fits(c,transport_small_advance,0);
        shared_fits(c,corr_products_shared_kernel,0);
    }
    if(n<=96) shared_fits(c,neumann_factor_inverse_kernel<true>,0);
    if(n<=16) shared_fits(c,expm_small_kernel,0);
    if(!fused_frame(n) && n<=48) shared_fits(c,wy_factor_kernel<true>,0);
    if(!fused_frame(n)) shared_fits(c,triangular_inverse_kernel<true>,0);
    if(n>48) shared_fits(c,svd_kernel<false,true>,0);
    if(n<=96) {
        shared_fits(c,lu_factor_kernel<true>,0);
        shared_fits(c,lu_solve_kernel<true>,0);
    }
}
void native_run(const dq_cuda_tables* h,const dq_cuda_config* cfg,dq_cuda_io* io,bool replay,
                const dq_cuda_operator_plan* desc=nullptr,double* pair_sums=nullptr,
                const dq_cuda_triple_plan* triple_desc=nullptr,int ntriples=0,const int* triples=nullptr,
                double* triple_sums=nullptr,double* raw_triples=nullptr) {
    require(h && cfg && io,"missing run arguments");
    check_tables(*h);check_config(*h,*cfg);
    const auto& f=*cfg;
    require(io->steps && io->weights && io->obs && io->accepts && io->diagnostics &&
            (!replay || (io->fields && io->uniforms && io->noise)),"missing run buffers");
    require(std::fabs(f.log_weight_shift-(f.bridge_weight>1e100?std::log(f.bridge_weight):0.))<=
            4*DBL_EPSILON*(1+std::fabs(f.log_weight_shift)),"invalid reweighting log shift");
    std::optional<HostOperatorPlan> host_plan;
    if (desc) {
        require(!f.higher_order && !io->higher_raw_pairs && !io->higher_lag_sums,
                "explicit plan conflicts with fixed higher-order layout");
        host_plan.emplace(*h,*desc);
    }
    const auto* plan=host_plan?&*host_plan:nullptr;
    std::optional<HostTriplePlan> triple_plan;
    if (triple_desc) {
        require(plan && triple_sums && (!f.npairs || pair_sums),"missing joint OPE plan or numerators");
        triple_plan.emplace(h->n,*triple_desc);
    }
    const int width=plan?plan->width:20, plan_width=plan?width:0;
    size_t stride=3*size_t(width);
    Schedule s(f,triple_plan?&*triple_plan:nullptr,ntriples,triples,raw_triples!=nullptr);
    Sizes sz=sizes(*h,f,s,replay,plan,pair_sums!=nullptr);
    Context c;
    prepare_dispatch(c,h->n);
    Allocation mem(sz.path),output(sz.output),tables(sz.tables);
    const size_t status_offset=plus(sz.output,alignof(DeviceStatus)-1)&~(alignof(DeviceStatus)-1);
    HostPage host(plus(status_offset,sizeof(DeviceStatus)));
    Arena arena(mem.p),outside(output.p),table_arena(tables.p),host_out(host.p);
    zero(c,static_cast<unsigned char*>(mem.p),sz.path);
    Work w(arena,*h,f,s,replay,plan,&c);
    blas_check(cublasSetWorkspace(c.blas,w.blas_workspace,Work::blas_workspace_bytes));
    Outputs out(outside,f,s,w.nf,replay,plan_width,pair_sums!=nullptr);
    Outputs returned(host_out,f,s,w.nf,replay,plan_width,pair_sums!=nullptr);
    dq_cuda_tables t=table_layout(table_arena,*h,&c);
    zero(c,static_cast<unsigned char*>(output.p),sz.output);
    size_t b=f.chains,S=f.sweeps,T=S+f.warmup,path=size_t(f.slices)*b;
    copy(c,out.steps,io->steps,b,cudaMemcpyHostToDevice);
    if(replay) {
        copy(c,out.fields,io->fields,path*w.nf,cudaMemcpyHostToDevice);
        copy(c,w.noise,io->noise,path*T*w.nf,cudaMemcpyHostToDevice);
        copy(c,w.uniforms,io->uniforms,path*T,cudaMemcpyHostToDevice);
    }
    Timings timing{int(T)};
    SliceGraphs graphs(w.n,int(T),w.wrap);
    if(w.wrap) run_path<true>(c,t,f,w,out,s,replay,timing,graphs);
    else run_path<false>(c,t,f,w,out,s,replay,timing,graphs);
    auto* status=reinterpret_cast<DeviceStatus*>(static_cast<char*>(host.p)+status_offset);
    copy(c,static_cast<unsigned char*>(host.p),static_cast<const unsigned char*>(output.p),
         sz.output,cudaMemcpyDeviceToHost);
    copy(c,status,reinterpret_cast<DeviceStatus*>(c.err),1,cudaMemcpyDeviceToHost);
    cuda_check(cudaStreamSynchronize(c.stream));
    if (status->error.code && status->error.slice==-2)
        cuda_check(cudaMemcpy(&status->error.slice,w.slice_index,sizeof(int),cudaMemcpyDeviceToHost));
    check_device(status->error);
#ifdef DQCUDA_PROFILE_CERTS
    std::copy_n(status->count,CertificateCountSize,last_counts);
#endif
    // Commit outputs only after both device execution and numerical validation.
    timing.totals(io->diagnostics);
    io->diagnostics[2]=*std::max_element(returned.cross,returned.cross+b);
    io->diagnostics[3]=*std::max_element(returned.idem,returned.idem+b);
    io->diagnostics[4]=double(sz.total()+sizeof(DeviceStatus));
    if(replay) {
        put(io->fields,returned.fields,path*w.nf);put(io->decisions,returned.decisions,path*T);
        put(io->step_history,returned.history,b*T);
        put(io->raw_pairs,returned.raw,size_t(record_count(f))*b*f.npairs*stride);
        if(f.higher_order)
            put(io->higher_raw_pairs,returned.higher_raw,size_t(record_count(f))*b*f.npairs*HIGHER_CH);
    }
    put(io->steps,returned.steps,b);put(io->accepts,returned.accepts,b);
    put(io->weights,returned.weights,S*b);put(io->obs,returned.obs,S*b*8);put(io->angular,returned.angular,S*b*2);
    put(io->lag_sums,returned.acc.numerator,b*s.lags.size()*stride);
    put(io->time_sums,returned.acc.points,b*s.pair_times.size()*width);
    if (pair_sums) put(pair_sums,returned.planned.pairs,b*f.npairs*stride);
    if (triple_plan) {
        size_t count=b*returned.planned.triple_stride;
        put(triple_sums,returned.planned.triples,count);
        if (raw_triples) put(raw_triples,returned.raw_triples,count*record_count(f,true));
    }
    if(f.higher_order)
        put(io->higher_lag_sums,returned.acc.higher_num,b*s.lags.size()*HIGHER_CH);
    put(io->weight_mantissa,returned.acc.weight_mant,b);put(io->weight_exponent,returned.acc.weight_exp,b);
}
} // namespace dqcuda
using namespace dqcuda;
extern "C" {
const char* dq_cuda_certificate_counts(uint64_t* out,int* enabled) {return api([&]{
    require(out && enabled,"missing certificate counts buffer");
#ifdef DQCUDA_PROFILE_CERTS
    *enabled=1;
#else
    *enabled=0;
#endif
    std::copy_n(last_counts,CertificateCountSize,out);
});}
const char* dq_cuda_neumann(int n,int batch,const void* overlaps,const double* threshold,
                            double* lower,int* needs_svd) {return api([&]{
    dimensions(n,batch);
    require(threshold && lower && needs_svd,"missing Neumann probe buffer");
    for(int i=0;i<batch;++i)
        require(std::isfinite(threshold[i]) && threshold[i]>=0.,"invalid Neumann threshold");
    Primitive p;
    size_t pivots=size_t(batch)*n,matrices=pivots*n;
    auto bound=p.alloc<double>(batch);
    auto mask=p.alloc<int>(batch);
    launch_neumann(p.ctx,n,batch,p.input(matrices,complex_in(overlaps)),p.input(batch,threshold),
                   p.alloc<Z>(matrices),p.alloc<int>(pivots),p.alloc<double>(batch),p.alloc<int>(batch),
                   bound,mask,p.alloc<char>(neumann_workspace_bytes(n,batch)));
    p.check();p.result(lower,bound,batch);p.result(needs_svd,mask,batch);
});}
const char* dq_cuda_device_info(int device,dq_cuda_info* out) {return api([&]{
    require(out,"missing device info buffer");
    if(device>=0)cuda_check(cudaSetDevice(device));
    cuda_check(cudaGetDevice(&out->device));
    cudaDeviceProp prop{};cuda_check(cudaGetDeviceProperties(&prop,out->device));
    std::snprintf(out->name,sizeof(out->name),"%s",prop.name);
    out->major=prop.major;out->minor=prop.minor;out->sms=prop.multiProcessorCount;
    cuda_check(cudaMemGetInfo(&out->free_bytes,&out->total_bytes));
});}
const char* dq_cuda_radius(int b,const double* a,const double* q,double* radius) {return api([&]{
    dimensions(1,b);Primitive p;auto* r=p.alloc<double>(b);
    launch_radius(p.ctx,b,p.input(b,a),p.input(b,q),r);p.check();p.result(radius,r,b);
});}
const char* dq_cuda_nextafter_up(int b,const double* x,double* out) {return api([&]{
    dimensions(1,b);
    Primitive p;
    auto in=p.input(b,x),result=p.alloc<double>(b);
    ieee_values<false><<<(b+127)/128,128,0,p.ctx.stream>>>(b,in,nullptr,result);
    launch_check();p.check();p.result(out,result,b);
});}
const char* dq_cuda_ldexp(int b,const double* x,const int64_t* exponents,double* out) {return api([&]{
    dimensions(1,b);
    Primitive p;
    auto in=p.input(b,x),result=p.alloc<double>(b);
    auto e=p.input(b,exponents);
    ieee_values<true><<<(b+127)/128,128,0,p.ctx.stream>>>(b,in,e,result);
    launch_check();p.check();p.result(out,result,b);
});}
const char* dq_cuda_expm(int d,int b,const void* input,void* output) {return api([&]{
    dimensions(d,b);Primitive p;size_t count=size_t(b)*d*d;auto* out=p.alloc<Z>(count);
    expm(p.ctx,d,b,p.input(count,complex_in(input)),out,p.alloc<char>(expm_workspace_bytes(d,b)));
    p.check();p.result(complex_out(output),out,count);
});}
const char* dq_cuda_band(const dq_cuda_tables* t,int b,const double* x,const void* k,void* assembled,void* traces) {
    return api([&]{Primitive p;auto tbl=p.tables(t);dimensions(tbl.n,b);
        size_t nn=size_t(b)*tbl.n*tbl.n,nf=nn*tbl.channels;auto *a=p.alloc<Z>(4*nn),*tr=p.alloc<Z>(nf);
        band_assemble(p.ctx,tbl,b,p.input(nf,x),a);
        band_traces(p.ctx,tbl,b,p.input(4*nn,complex_in(k)),tr);p.check();
        p.result(complex_out(assembled),a,4*nn);p.result(complex_out(traces),tr,nf);
    });
}
const char* dq_cuda_svdvals(int n,int b,const void* overlap,double* values) {return api([&]{
    dimensions(n,b);Primitive p;size_t count=size_t(b)*n;auto v=p.alloc<double>(count);
    launch_svd(p.ctx,n,b,p.input(count*n,complex_in(overlap)),v,p.alloc<char>(svd_workspace_bytes(n,b)));
    p.check();p.result(values,v,count);
});}
const char* dq_cuda_join(int n,int b,const void* overlap,const double* sc,const double* l,const double* r) {
    return api([&]{dimensions(n,b);Primitive p;size_t count=size_t(b)*n;auto v=p.alloc<double>(count);
        launch_svd(p.ctx,n,b,p.input(count*n,complex_in(overlap)),v,p.alloc<char>(svd_workspace_bytes(n,b)));
        launch_join_check(p.ctx,n,b,v,p.input(b,sc),p.input(b,l),p.input(b,r));p.check();
    });
}
const char* dq_cuda_qr(int n,int b,const void* input,void* full,void* upper) {return api([&]{
    dimensions(n,b);
    Primitive p;
    size_t nn=size_t(n)*n*b;
    TransportWorkspace work(p.alloc<char>(transport_workspace_bytes(n,b)),n,b);
    Z* a=p.input(2*nn,complex_in(input));
    Z* q=p.alloc<Z>(4*nn);
    Z* r=p.alloc<Z>(nn);
    transport_qr(p.ctx,n,b,a,q,r,work,-1);
    p.check();
    p.result(complex_out(full),q,4*nn);
    p.result(complex_out(upper),r,nn);
});}
const char* dq_cuda_transport(int n,int length,int b,const void* layers,const void* trial,double* stats,void* frame) {
    return api([&]{dimensions(n,b);require(length>0,"empty transport");
        Primitive p;size_t nn=size_t(b)*n*n;
        Z* path=p.input(product(4*nn,length),complex_in(layers));
        double* all=p.alloc<double>(size_t(8)*b*length);Arena plan;frame_storage(plan,n,b);
        Arena a(p.alloc<char>(plan.used));auto st=frame_storage(a,n,b);
        void* scratch=p.alloc<char>(transport_workspace_bytes(n,b));
        transport_init(p.ctx,n,b,p.input(2*nn,complex_in(trial)),st,scratch);
        for(int j=0;j<length;++j) {
            launch_check_layers(p.ctx,n,b,path+j*4*nn,scratch,j);
            transport_advance(p.ctx,n,b,path+j*4*nn,st,nullptr,scratch,j);
            copy(p.ctx,all+size_t(j)*b*8,st.scalars,size_t(b)*8,cudaMemcpyDeviceToDevice);
        }
        p.check();p.result(stats,all,size_t(length)*b*8);p.result(complex_out(frame),st.q,2*nn);
    });
}
const char* dq_cuda_target(const dq_cuda_tables* h,int terms,int b,int mala,const double* x,
                           const void* layer,const void* l,const void* r,const double* params,
                           double* logs,double* drift) {return api([&]{
    Primitive p;auto t=p.tables(h);dimensions(t.n,b);
    require(terms>0 && terms<=INT_MAX/b,"invalid target term count");size_t nn=size_t(b)*t.n*t.n,dn=2*nn;
    Z *left=p.input(dn*terms,complex_in(l)),*right=p.input(dn*terms,complex_in(r));
    double* budget=p.input(size_t(3)*b*terms,params);std::vector<TargetTerm> all(terms);
    for(int i=0;i<terms;++i) {auto par=budget+size_t(i)*3*b;all[i]={left+i*dn,right+i*dn,par+b,par+2*b,par};}
    auto v=p.alloc<double>(2*b),f=p.alloc<double>(nn*t.channels);
    target(p.ctx,t,b,p.input(nn*t.channels,x),p.input(4*nn,complex_in(layer)),all.data(),terms,mala,
           v,f,p.alloc<char>(target_workspace_bytes(t.n,t.channels,terms,b)));
    p.check();p.result(logs,v,2*b);if(mala)p.result(drift,f,nn*t.channels);
});}
const char* dq_cuda_capacity(const dq_cuda_tables* t,const dq_cuda_config* f,int replay,int* cap) {
    return api([&]{require(t&&f&&cap,"missing capacity arguments");check_config(*t,*f);
        *cap=capacity(*t,*f,Schedule(*f),replay);});
}
const char* dq_cuda_run_replay(const dq_cuda_tables* t,const dq_cuda_config* f,dq_cuda_io* io) {
    return api([&]{native_run(t,f,io,true);});
}
const char* dq_cuda_run_production(const dq_cuda_tables* t,const dq_cuda_config* f,dq_cuda_io* io) {
    return api([&]{native_run(t,f,io,false);});
}
const char* dq_cuda_measure_pair_plan(const dq_cuda_tables* t,const dq_cuda_operator_plan* plan,
                                      int batch,const void* greens,double* out) {
    return api([&]{
        require(t && plan && greens && out,"missing pair plan arguments");
        dimensions(t->n,batch);
        Primitive p;
        measure_pair_plan(p,t,plan,batch,greens,out);
    });
}
const char* dq_cuda_capacity_plan(const dq_cuda_tables* t,const dq_cuda_operator_plan* desc,
                                  const dq_cuda_config* f,int replay,int per_pair,int device_workers,int* cap) {
    return api([&]{
        require(t && desc && f && cap,"missing plan capacity arguments");
        check_tables(*t);check_config(*t,*f);
        require(!f->higher_order,"explicit plan conflicts with fixed higher-order layout");
        HostOperatorPlan plan(*t,*desc);
        *cap=capacity(*t,*f,Schedule(*f),replay,&plan,per_pair!=0,device_workers);
    });
}
const char* dq_cuda_run_replay_plan(const dq_cuda_tables* t,const dq_cuda_operator_plan* plan,
                                    const dq_cuda_config* f,dq_cuda_plan_io* io) {
    return api([&]{require(plan && io,"missing replay plan or IO");
                   native_run(t,f,&io->common,true,plan,io->pair_sums);});
}
const char* dq_cuda_run_production_plan(const dq_cuda_tables* t,const dq_cuda_operator_plan* plan,
                                        const dq_cuda_config* f,dq_cuda_plan_io* io) {
    return api([&]{require(plan && io,"missing production plan or IO");
                   native_run(t,f,&io->common,false,plan,io->pair_sums);});
}
const char* dq_cuda_measure_triple_plan(const dq_cuda_tables* t,const dq_cuda_triple_plan* desc,
                                        int batch,const void* greens,double* out) {
    return api([&]{
        require(t && desc && greens && out,"missing triple measurement arguments");
        dimensions(t->n,batch);
        HostTriplePlan plan(t->n,*desc);
        Primitive p;
        measure_triple_plan(p,*t,plan,batch,greens,out);
    });
}
const char* dq_cuda_capacity_plan_ope(const dq_cuda_tables* t,const dq_cuda_operator_plan* pairs,
    const dq_cuda_triple_plan* triples,const dq_cuda_config* f,int count,const int* cuts,
    int replay,int store_raw,int workers,int* cap) {
    return api([&]{
        require(t && pairs && triples && f && cap,"missing OPE capacity arguments");
        check_tables(*t);check_config(*t,*f);
        require(!f->higher_order,"explicit plan conflicts with fixed higher-order layout");
        HostOperatorPlan pair(*t,*pairs);
        HostTriplePlan triple(t->n,*triples);
        Schedule sched(*f,&triple,count,cuts,replay || store_raw);
        *cap=capacity(*t,*f,sched,replay,&pair,true,workers);
    });
}
const char* dq_cuda_run_replay_plan_ope(const dq_cuda_tables* t,const dq_cuda_operator_plan* pairs,
    const dq_cuda_triple_plan* triples,const dq_cuda_config* f,int count,const int* cuts,dq_cuda_ope_io* io) {
    return api([&]{
        require(pairs && triples && io,"missing replay OPE plan or IO");
        native_run(t,f,&io->pair.common,true,pairs,io->pair.pair_sums,triples,count,cuts,
                   io->triple_sums,io->raw_triples);
    });
}
const char* dq_cuda_run_production_plan_ope(const dq_cuda_tables* t,const dq_cuda_operator_plan* pairs,
    const dq_cuda_triple_plan* triples,const dq_cuda_config* f,int count,const int* cuts,dq_cuda_ope_io* io) {
    return api([&]{
        require(pairs && triples && io,"missing production OPE plan or IO");
        native_run(t,f,&io->pair.common,false,pairs,io->pair.pair_sums,triples,count,cuts,
                   io->triple_sums,io->raw_triples);
    });
}
}
