#pragma once
#include "transport_kernel.cuh"
#include "target_kernel.cuh"
#include "correlators_kernel.cuh"
#include "run_kernels.cuh"
#include <map>
#include <set>
#include <utility>
#include <cstdlib>

namespace dqcuda {
inline void dimensions(int n,int batch) {
    require(n>0 && batch>0 && 4LL*n*n<=INT_MAX && batch<=INT_MAX/128,
            "dimension or batch exceeds kernel indexing range");
}
inline bool wrap_enabled(const dq_cuda_config& cfg) {
    const char* value=std::getenv("DQCUDA_NWRAP");
    if (!value || !std::strcmp(value,"1")) return false;
    require(!std::strcmp(value,"2"),"DQCUDA_NWRAP must be 1 or 2");
    return !cfg.mala;
}
struct Schedule {
    const bool wrap,wrap_trace;
    std::vector<int> times,lags,down_q,down_factor;
    std::map<int,std::vector<int>> by_end;
    std::vector<std::pair<int,int>> pairs;
    std::vector<int> anchors;
    static int slot(const std::vector<int>& keys,int key) {
        auto p=std::lower_bound(keys.begin(),keys.end(),key);
        return p!=keys.end() && *p==key?int(p-keys.begin()):-1;
    }
    explicit Schedule(const dq_cuda_config& cfg):wrap(wrap_enabled(cfg)),
        wrap_trace(wrap && std::getenv("DQCUDA_NWRAP_TRACE")) {
        require(cfg.npairs>=0 && (!cfg.npairs || cfg.pairs),"missing time pairs");
        std::set<int> endpoints,delays,rights,transitions;
        for(int j=0;j<cfg.npairs;++j) {
            int a=cfg.pairs[2*j],b=cfg.pairs[2*j+1];
            require(0<=a && a<=b && b<=cfg.slices,"invalid time pair");
            auto key=std::make_pair(a,b);
            require(pairs.empty() || pairs.back()<key,"pairs must be sorted and unique");
            pairs.push_back(key);
            endpoints.insert(a); endpoints.insert(b); delays.insert(b-a);
            by_end[b].push_back(j);
            if (a!=b) {
                rights.insert(a); rights.insert(b);
                for(int k=a;k<b;++k) transitions.insert(k);
            }
        }
        times.assign(endpoints.begin(),endpoints.end());
        lags.assign(delays.begin(),delays.end());
        down_q.assign(rights.begin(),rights.end());
        down_factor.assign(transitions.begin(),transitions.end());
        anchors.resize(lags.size());
        for(auto p:pairs) ++anchors[slot(lags,p.second-p.first)];
    }
};
inline int first_record(const dq_cuda_config& f) { return (f.every-f.offset%f.every)%f.every; }
inline int record_count(const dq_cuda_config& f) {
    int first=first_record(f);
    return f.npairs && first<f.sweeps?1+(f.sweeps-1-first)/f.every:0;
}
inline void check_config(const dq_cuda_tables& t,const dq_cuda_config& f) {
    dimensions(t.n,f.chains);
    require(f.slices>=2 && f.slices%2==0 && f.slices<INT_MAX/2 && f.warmup>=0 && f.sweeps>=1 &&
            f.warmup<INT_MAX-f.sweeps && f.every>0 && f.offset>=0,"invalid run extent");
    require(t.channels>0 && t.channels<=4 && t.modes>0 && t.quartets>0 &&
            int64_t(t.modes)*t.modes<=INT_MAX,"invalid physics tables");
    require(std::isfinite(f.bridge_weight) && f.bridge_weight>=0 && std::isfinite(f.log_weight_shift),
            "invalid bridge parameters");
}
struct Cut { Z* q; double *rad,*vol; };
struct CutStack {
    Z* q; double *rad,*vol;
    size_t nq; int b;
    CutStack(Arena& a,size_t cuts,int n,int batch):nq(size_t(batch)*2*n*n),b(batch) {
        q=a.take<Z>(product(cuts,nq)); rad=a.take<double>(cuts*b);vol=a.take<double>(cuts*b);
    }
    Cut at(int i) const {return {q+i*nq,rad+size_t(i)*b,vol+size_t(i)*b};}
};
inline TransportState frame_storage(Arena& a,int n,int batch) {
    size_t nn=size_t(batch)*n*n;
    return {a.take<Z>(2*nn),a.take<Z>(2*nn),a.take<Z>(nn),a.take<Z>(nn),
            a.take<double>(8*size_t(batch)),fused_frame(n)?nullptr:a.take<Z>(4*nn)};
}
inline TransportState frame_offset(TransportState s,int n,int index) {
    size_t off=size_t(index)*n*n;
    return {s.q+2*off,s.v+2*off,s.p+off,s.s+off,s.scalars+8*size_t(index),
            s.full?s.full+4*off:nullptr};
}
struct Outputs {
    double *fields,*steps,*weights,*obs,*angular,*raw,*higher_raw,*history,*accepts,*cross,*idem;
    uint8_t *decisions;
    AccumulatorView acc;
    Outputs(Arena& a,const dq_cuda_config& f,const Schedule& s,int nf,bool replay) {
        size_t b=f.chains,sw=f.sweeps,total=sw+f.warmup,paths=b*f.slices;
        fields=a.take<double>(replay?product(paths,nf):0);
        steps=a.take<double>(b); weights=a.take<double>(b*sw);obs=a.take<double>(8*b*sw);
        angular=a.take<double>(2*b*sw);
        decisions=a.take<uint8_t>(replay?product(paths,total):0);
        history=a.take<double>(replay?b*total:0);
        raw=a.take<double>(replay?product(size_t(record_count(f))*b,size_t(f.npairs)*60):0);
        higher_raw=a.take<double>((replay && f.higher_order)?product(size_t(record_count(f))*b,size_t(f.npairs)*HIGHER_CH):0);
        accepts=a.take<double>(b);cross=a.take<double>(b);idem=a.take<double>(b);
        double *hnum=f.higher_order?a.take<double>(HIGHER_CH*b*s.lags.size()):nullptr;
        acc={int(b),int(s.lags.size()),int(s.times.size()),a.take<double>(b),
             a.take<int64_t>(b),a.take<double>(60*b*s.lags.size()),a.take<double>(20*b*s.times.size()),hnum};
    }
};
struct WrapStorage {
    TransportState reverse{};
    Z *product,*columns,*layers;
    double *fields,*noise,*uniforms,*count,*weight,*product_err,*scale,*radius;
    double *defect,*margin;
    int* svd;
    bool trace;
    int* retry;
    uint8_t* mask;
};
struct Work {
    const bool wrap;
    WrapStorage block{};
    const int n,b,d,nf,L,branches;
    size_t nn,dn,dd,field_count;
    TransportState frame;
    CutStack left,bridges,right,down_left,down_right;
    double *left_radius,*right_radius;
    Z *layers,*trial,*replicated,*upper,*up_upper,*dn_upper,*arg,*proposal_layer;
    Z *ov,*lu,*lh,*xu,*xd,*rho,*square,*end_up,*end_dn,*hu,*hd,*gu,*gd;
    double *fields,*noise,*uniforms,*gaussian,*draw,*candidate,*forward,*old_drift,*new_drift;
    double *old_logs,*new_logs,*count,*weight,*pref,*ones,*sigma,*logdet,*logcuts,*raw,*higher_raw;
    int *piv,*singular;
    double *cut_threshold,*cut_lower;
    int *cut_fallback,*sweep_index,*slice_index;
    double *old_audit;
    PcnCacheView pcn{};
    uint8_t* selected;
    static constexpr size_t blas_workspace_bytes=size_t(4)<<20;
    void* blas_workspace;
    Philox* rng;
    void *scratch,*corr;
    Work(Arena& a,const dq_cuda_tables& t,const dq_cuda_config& f,const Schedule& s,bool replay):
      wrap(s.wrap),n(t.n),b(f.chains),d(2*n),nf(n*n*t.channels),L(f.slices),branches(f.bridge_weight>0?3:1),
      nn(size_t(b)*n*n),dn(2*nn),dd(4*nn),field_count(size_t(b)*nf),
      frame(frame_storage(a,n,b*branches)),left(a,L+1,n,b),
      bridges(a,(branches-1)*size_t(L/2+1),n,b),right(a,s.pairs.empty()?3:L+1,n,b),
      down_left(a,s.pairs.empty()?0:L+1,n,b),down_right(a,s.down_q.size(),n,b) {
        left_radius=a.take<double>(size_t(branches)*b);right_radius=a.take<double>(size_t(branches)*b);
        size_t path=product(field_count,L),total=size_t(f.warmup)+f.sweeps;
        fields=replay?nullptr:a.take<double>(path);
        noise=a.take<double>(replay?product(path,total):0);
        uniforms=a.take<double>(replay?product(size_t(b)*L,total):0);
        gaussian=a.take<double>(replay?0:field_count);draw=a.take<double>(replay?0:b);
        rng=a.take<Philox>(replay?0:size_t(b)*threads);
        candidate=a.take<double>(field_count);forward=a.take<double>(field_count);
        old_drift=a.take<double>(f.mala?field_count:0);new_drift=a.take<double>(f.mala?field_count:0);
        layers=a.take<Z>(dd*L); trial=a.take<Z>(dn);replicated=a.take<Z>(dd*branches);
        upper=a.take<Z>(nn*branches);up_upper=a.take<Z>(s.pairs.empty()?0:nn*L);
        dn_upper=a.take<Z>(nn*s.down_factor.size());
        arg=a.take<Z>(dd);proposal_layer=a.take<Z>(dd);
        ov=a.take<Z>(nn);lu=a.take<Z>(nn);lh=a.take<Z>(dn);xu=a.take<Z>(dn);xd=a.take<Z>(dn);
        rho=a.take<Z>(dd);square=a.take<Z>(dd);
        end_up=a.take<Z>(dd*s.times.size());end_dn=a.take<Z>(dd*s.times.size());
        size_t greens=s.pairs.empty()?0:dd;
        hu=a.take<Z>(greens);hd=a.take<Z>(greens);gu=a.take<Z>(greens);gd=a.take<Z>(greens);
        old_logs=a.take<double>(2*b);new_logs=a.take<double>(2*b);count=a.take<double>(b);
        weight=a.take<double>(b);pref=a.take<double>(size_t(b)*(branches-1));ones=a.take<double>(b);
        sigma=a.take<double>(size_t(b)*n);logdet=a.take<double>(b);logcuts=a.take<double>(3*b);
        piv=a.take<int>(size_t(b)*n);singular=a.take<int>(b);raw=a.take<double>(size_t(b)*f.npairs*60);
        higher_raw=f.higher_order?a.take<double>(size_t(b)*f.npairs*HIGHER_CH):nullptr;
        cut_threshold=a.take<double>(b);cut_lower=a.take<double>(b);cut_fallback=a.take<int>(b);
        sweep_index=replay?a.take<int>(1):nullptr;
        slice_index=a.take<int>(1);
        old_audit=a.take<double>(f.mala?0:4*size_t(b));
        selected=f.mala?nullptr:a.take<uint8_t>(b);
        if (!f.mala && replay) {
            size_t count=size_t(branches)*b;
            pcn.prior_overlap=a.take<Z>(branches*nn);
            pcn.prior_logabs=a.take<double>(count);
            pcn.prior_lower=a.take<double>(count);
            pcn.use=a.take<int>(2*count);
        }
        if (wrap) {
            size_t lanes=size_t(branches)*b;
            block.reverse=frame_storage(a,n,b*branches);
            block.product=a.take<Z>(dd);block.columns=a.take<Z>(branches*dn);
            block.layers=a.take<Z>(2*dd);block.fields=a.take<double>(2*field_count);
            block.noise=a.take<double>(replay?0:2*field_count);
            block.uniforms=a.take<double>(replay?0:2*size_t(b));
            block.count=a.take<double>(b);block.weight=a.take<double>(b);
            block.mask=a.take<uint8_t>(2*size_t(b));block.retry=a.take<int>(1);
            block.product_err=a.take<double>(lanes);block.scale=a.take<double>(lanes);
            block.radius=a.take<double>(lanes);
            block.trace=s.wrap_trace;
            if(block.trace) {
                block.defect=a.take<double>(b);
                block.margin=a.take<double>(2*lanes);
                block.svd=a.take<int>(2*lanes);
            }
        }
        blas_workspace=a.take<unsigned char>(blas_workspace_bytes);
        size_t bytes=std::max({transport_workspace_bytes(n,b*branches),svd_workspace_bytes(n,b),
                               neumann_workspace_bytes(n,b),
                               expm_workspace_bytes(d,b),f.mala?target_workspace_bytes(n,t.channels,branches,b):
                               target_pair_workspace_bytes(n,t.channels,branches,b)});
        scratch=a.take<unsigned char>(bytes);
        corr=a.take<unsigned char>(s.pairs.empty()?0:
                CorrelatorWorkspace::bytes(n,b,t.modes,int(s.times.size())));
    }
};
inline void save_cut(Context& c,const TransportState& state,Cut dst,Work& w) {
    size_t entries=dst.q==state.q?0:w.dn;
    size_t count=std::max(entries,size_t(w.b));
    snapshot_cut<<<(count+255)/256,256,0,c.stream>>>(w.b,entries,state.q,dst.q,state.scalars,dst.rad,dst.vol);
    launch_check();
}
inline void begin_frame(Context& c,Work& w,int spin) {
    trial_kernel<<<w.b,threads,0,c.stream>>>(w.n,spin,w.trial);launch_check();
    transport_init(c,w.n,w.b,w.trial,w.frame,w.scratch);
}
inline void split_bridges(Context& c,const dq_cuda_tables& t,Work& w,bool backward,int cut) {
    const Z* rotations=static_cast<const Z*>(t.rotations);
    for (int j=1;j<w.branches;++j) {
        layer_batch<<<w.b,threads,0,c.stream>>>(w.d,w.b,rotations+size_t(j-1)*w.d*w.d,
                                                 w.replicated,backward,true,true);launch_check();
        auto dst=frame_offset(w.frame,w.n,j*w.b);
        transport_rotate(c,w.n,w.b,w.replicated,w.frame,dst,w.scratch,cut);
    }
}
inline Cut branch_cut(const Work& w,int j,int cut) {return w.bridges.at((j-1)*(w.L/2+1)+cut);}
template<bool Adj>
__global__ void wrap_product_guard(int d,int batch,int branches,const Z* low,const Z* high,
                                   const Z* product,double* errors,double* defects,DeviceError* err,int cut) {
    if (block_failed(err)) return;
    int chain=blockIdx.x;
    size_t offset=size_t(chain)*d*d;
    low+=offset;high+=offset;product+=offset;
    double formation=wrap_residual(d,d,d,
        [=](int row,int k){return Adj?conjz(low[k+row*d]):high[row+k*d];},
        [=](int k,int col){return Adj?conjz(high[col+k*d]):low[k+col*d];},
        [=](int row,int col){return product[row+col*d];});
    double defect=wrap_residual(d,d,d,
        [=](int row,int k){return conjz(product[k+row*d]);},
        [=](int k,int col){Z v=product[k+col*d];return k%2?z(-v.x,-v.y):v;},
        [=](int row,int col){return z(row==col?(row%2?-1.:1.):0.);});
    double norm=block_frob_lower(d*d,[=](int idx){return product[idx];});
    if (!threadIdx.x) {
        double tolerance=__dmul_rd(64.*d*DBL_EPSILON,__dmul_rd(norm,norm));
        if (!(isfinite(formation) && isfinite(tolerance) && defect<1. && defect<=tolerance))
            error(err,412,chain,cut,0);
        for(int term=0;term<branches;++term) errors[size_t(term)*batch+chain]=formation;
        if(defects) defects[chain]=defect;
    }
}
__global__ void wrap_boundary_check(int n,int count,const double* scalars,DeviceError* err,int cut) {
    if (block_failed(err)) return;
    int lane=blockIdx.x*blockDim.x+threadIdx.x;
    if(lane>=count) return;
    const double* sc=scalars+size_t(lane)*8;
    double inflate=__dadd_ru(1.,64.*n*n*DBL_EPSILON);
    double den=__dsub_rd(1.,__dmul_ru(__dmul_ru(sc[4],sc[5]),inflate));
    double a0=__ddiv_ru(__dmul_ru(sc[4],inflate),den);
    double a2=__ddiv_ru(__dmul_ru(__dmul_ru(__dmul_ru(sc[4],sc[6]),inflate),inflate),den);
    double disc=__dmul_ru(__dmul_ru(4.,a0),a2);
    double root=__ddiv_ru(__dmul_ru(2.,a0),__dadd_rd(1.,__dsqrt_rd(__dsub_rd(1.,disc))));
    if (!(den>0. && a0>=0. && a2>=0. && disc<1. && sc[0]>=root && sc[0]<1.e-5 &&
          __dmul_ru(__dmul_ru(2.,a2),sc[0])<1.)) error(err,110,lane,cut,0);
}
template<bool Adj>
inline void wrap_advance(Context& c,Work& w,const Z* low,const Z* high,int branches,int cut) {
    Z* prod=w.block.product;
    auto op=Adj?CUBLAS_OP_C:CUBLAS_OP_N;
    gemm(c,op,op,w.d,w.d,w.d,Adj?low:high,Adj?high:low,prod,w.b);
    wrap_product_guard<Adj><<<w.b,threads,0,c.stream>>>(w.d,w.b,branches,low,high,prod,
        w.block.product_err,w.block.defect,c.err,cut);launch_check();
    if (branches>1) {
        layer_batch<<<w.b*branches,threads,0,c.stream>>>(w.d,w.b,prod,w.replicated,false,false,false);
        launch_check();prod=w.replicated;
    }
    transport_advance(c,w.n,w.b*branches,prod,w.frame,w.upper,w.scratch,cut,w.block.product_err);
    int lanes=w.b*branches;
    wrap_boundary_check<<<(lanes+127)/128,128,0,c.stream>>>(w.n,lanes,w.frame.scalars,c.err,cut);launch_check();
    if(w.block.trace) {
        std::vector<double> sc(8*size_t(lanes)),defects(w.b);
        copy(c,sc.data(),w.frame.scalars,sc.size(),cudaMemcpyDeviceToHost);
        copy(c,defects.data(),w.block.defect,w.b,cudaMemcpyDeviceToHost);
        cuda_check(cudaStreamSynchronize(c.stream));
        double radius=0.;
        for(int lane=0;lane<lanes;++lane) radius=std::max(radius,sc[8*size_t(lane)]);
        std::fprintf(stderr,"nwrap adj=%d slice=%d max_radius=%.17g max_J=%.17g\n",int(Adj),cut,radius,
                     *std::max_element(defects.begin(),defects.end()));
    }
}
template<bool Wrapped=false>
inline void backward_frames(Context& c,const dq_cuda_tables& t,Work& w,int spin,int stop=0) {
    bool bridged=!spin && w.branches>1;
    CutStack& stack=spin?w.down_left:w.left;
    begin_frame(c,w,spin);save_cut(c,w.frame,stack.at(w.L),w);
    for(int k=w.L-1;k>=stop;--k) {
        if(bridged && k+1==w.L/2) {
            split_bridges(c,t,w,true,k+1);
            for(int j=1;j<w.branches;++j)
                save_cut(c,frame_offset(w.frame,w.n,j*w.b),branch_cut(w,j,k+1),w);
        }
        int branches=bridged && k<w.L/2?w.branches:1;
        Z* layer=w.layers+k*w.dd;
        // Every forward physical layer is checked before its adjoint is used.
        if(!spin) launch_check_layers(c,w.n,w.b,layer,w.scratch,k);
        bool paired=Wrapped && (k%(w.L/2))%2==1;
        if (paired) {
            launch_check_layers(c,w.n,w.b,layer-w.dd,w.scratch,k-1);
            --k;
            wrap_advance<true>(c,w,layer-w.dd,layer,branches,k);
        } else {
            if (w.n>=16 && w.n<=48)
                pack_adjoint_tiles<false><<<adjoint_grid(branches*w.b,w.d,w.d),256,0,c.stream>>>(
                    w.d,w.d,w.b,nullptr,layer,w.replicated,nullptr,nullptr,nullptr,nullptr);
            else
                layer_batch<<<w.b*branches,threads,0,c.stream>>>(w.d,w.b,layer,w.replicated,true,false,false);
            launch_check();
            transport_advance(c,w.n,branches*w.b,w.replicated,w.frame,w.upper,w.scratch,k);
        }
        save_cut(c,w.frame,stack.at(k),w);
        for(int j=1;j<branches;++j)
            save_cut(c,frame_offset(w.frame,w.n,j*w.b),branch_cut(w,j,k),w);
    }
}
inline void certify_cut(Context& c,Work& w,Cut l,Cut r,int cut,double* logs,bool coordinates) {
    transport_product(c,w.n,CUBLAS_OP_C,CUBLAS_OP_N,w.n,w.n,w.d,l.q,r.q,w.ov,w.b);
    launch_cut_threshold(c,w.n,w.b,w.ones,l.rad,r.rad,w.cut_threshold,cut);
    launch_neumann(c,w.n,w.b,w.ov,w.cut_threshold,w.lu,w.piv,logs,w.singular,
                   w.cut_lower,w.cut_fallback,w.scratch,cut);
    launch_svd_subset(c,w.n,w.b,w.ov,w.sigma,w.scratch,w.cut_fallback,cut);
    launch_neumann_cut_check(c,w.n,w.b,w.sigma,w.cut_lower,w.cut_fallback,
                             w.cut_threshold,w.singular,logs,coordinates,cut);
}
inline void overlap(Context& c,Work& w,Cut l,Cut r,int cut) {
    certify_cut(c,w,l,r,cut,w.logdet,false);
}
// With coordinates requested, solve O X = L^H; X has shape n x 2n.
inline void factor_cut(Context& c,Work& w,Cut l,Cut r,int cut,Z* x,double* det=nullptr) {
    double* logs=det?det:w.logdet;
    certify_cut(c,w,l,r,cut,logs,x!=nullptr);
    if (x) {
        adjoint_kernel<<<w.b,threads,0,c.stream>>>(w.d,w.n,l.q,w.lh);launch_check();
        lu_solve(c,w.n,w.d,w.b,w.lu,w.piv,w.lh,x,nullptr,cut);
    }
    if (det) {
        add_volume_kernel<<<(w.b+127)/128,128,0,c.stream>>>(w.b,l.vol,r.vol,det);
        launch_check();
    }
}
}
