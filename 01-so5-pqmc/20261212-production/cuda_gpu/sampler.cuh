#pragma once
#include "path_layout.cuh"
#include "slice_graph.cuh"

namespace dqcuda {
inline void measure_pairs(Context& c,const dq_cuda_tables& t,Work& w,Outputs& out,
                          const Schedule& sched,int record,bool replay) {
    const char* setting=std::getenv("DQCUDA_CORR_PANEL_SOLVE");
    bool panel=w.n>=16 && w.n<=48 && (!setting || std::strcmp(setting,"0")!=0);
    backward_frames(c,t,w,1);
    begin_frame(c,w,1);
    for(int cut=0;cut<=w.L;++cut) {
        if(cut) {
            int slot=Schedule::slot(sched.down_factor,cut-1);
            transport_advance(c,w.n,w.b,w.layers+(cut-1)*w.dd,w.frame,
                              slot>=0?w.dn_upper+slot*w.nn:w.upper,w.scratch,cut-1);
        }
        // Down-left frames are temporary. Only selected down-right frames
        // and triangular factors have slots in the persistent path cache.
        int idx=Schedule::slot(sched.down_q,cut);
        Cut current=idx>=0?w.down_right.at(idx):Cut{w.frame.q,w.right_radius,w.left_radius};
        save_cut(c,w.frame,current,w);
        auto group=sched.by_end.find(cut);
        if(group==sched.by_end.end() || sched.edges[group->second.front()].first==cut)
            overlap(c,w,w.down_left.at(cut),current,cut);
        if(Schedule::slot(sched.times,cut)<0) overlap(c,w,w.left.at(cut),w.right.at(cut),cut);
    }
    CorrelatorWorkspace cw(w.n,w.b,t.modes,int(sched.times.size()),w.corr);
    for(size_t i=0;i<sched.times.size();++i) {
        int time=sched.times[i];
        Cut r=w.right.at(time);
        factor_cut(c,w,w.left.at(time),r,time,w.xu);
        Z* up=w.end_up+i*w.dd;
        Z* dn=w.end_dn+i*w.dd;
        transport_product(c,w.n,CUBLAS_OP_N,CUBLAS_OP_N,w.d,w.d,w.n,r.q,w.xu,up,w.b);
        dual_kernel<<<w.b,threads,0,c.stream>>>(c.err,w.d,time,up,dn,true);launch_check();
        if (!w.plan || (w.plan->families & 4)) cache_effective(c,t,cw,int(i),up,dn);
        auto group=sched.by_end.find(time);
        if(group==sched.by_end.end()) continue;
        int end=time,pos=end,s2=int(i);
        const auto& ids=group->second;
        bool displaced=sched.edges[ids.front()].first!=end;
        Z* u2=w.end_up+s2*w.dd;
        Z* d2=w.end_dn+s2*w.dd;
        if(displaced) {
            factor_cut(c,w,w.down_left.at(end),w.down_right.at(Schedule::slot(sched.down_q,end)),end,w.xd);
        }
        for(auto it=ids.rbegin();it!=ids.rend();++it) {
            int edge=*it,p=sched.pair_index[edge],start=sched.edges[edge].first;
            int s1=Schedule::slot(sched.times,start),cache=sched.cache_index[edge];
            Z* saved=cache<0?nullptr:w.triple_edges+size_t(4)*cache*w.dd;
            if(pos>start) {
                int slot=Schedule::slot(sched.down_factor,start);
                solve_pair(c,w.n,w.b,w.up_upper+start*w.nn,w.dn_upper+slot*w.nn,w.xu,w.xd,start,pos-start,panel);
                pos=start;
            }
            Z* hu=u2; Z* hd=d2;
            if(start!=end) {
                hu=saved?saved:w.hu;hd=saved?saved+w.dd:w.hd;
                transport_product(c,w.n,CUBLAS_OP_N,CUBLAS_OP_N,w.d,w.d,w.n,w.right.at(start).q,w.xu,hu,w.b);
                transport_product(c,w.n,CUBLAS_OP_N,CUBLAS_OP_N,w.d,w.d,w.n,
                     w.down_right.at(Schedule::slot(sched.down_q,start)).q,w.xd,hd,w.b);
            } else if (saved) {
                copy(c,saved,hu,w.dd,cudaMemcpyDeviceToDevice);
                copy(c,saved+w.dd,hd,w.dd,cudaMemcpyDeviceToDevice);
            }
            Z* gu=saved?saved+2*w.dd:w.gu;
            Z* gd=saved?saved+3*w.dd:w.gd;
            dual_kernel<<<dim3(w.b,2),threads,0,c.stream>>>(c.err,w.d,start,hd,gu,false,hu,gd);
            launch_check();
            if (p<0) continue;
            if (w.plan) {
                correlate_plan(c,t,*w.plan,*w.operator_work,cw,s1,s2,w.end_up+s1*w.dd,
                               w.end_dn+s1*w.dd,u2,d2,hu,hd,gu,gd,
                               w.raw+size_t(p)*w.b*3*w.plan->width);
            } else {
                correlate(c,t,cw,s1,s2,w.end_up+s1*w.dd,w.end_dn+s1*w.dd,u2,d2,hu,hd,gu,gd,
                          w.raw+size_t(p)*w.b*60,
                          w.higher_raw?w.higher_raw+size_t(p)*w.b*HIGHER_CH:nullptr);
            }
        }
    }
    if (w.plan) {
        begin_plan_record<<<w.b,128,0,c.stream>>>(out.planned,w.weight,c.err);
        launch_check();
    } else begin_accumulation(c,out.acc,w.weight);
    const size_t stride=w.plan?3*size_t(w.plan->width):60;
    std::set<int> seen;
    for(size_t p=0;p<sched.pairs.size();++p) {
        auto pair=sched.pairs[p];
        int lag=Schedule::slot(sched.lags,pair.second-pair.first);
        int a=seen.insert(pair.first).second?Schedule::slot(sched.pair_times,pair.first):-1;
        int b=seen.insert(pair.second).second?Schedule::slot(sched.pair_times,pair.second):-1;
        double* raw=w.raw+p*w.b*stride;
        double* hraw=w.higher_raw?w.higher_raw+p*w.b*HIGHER_CH:nullptr;
        if (w.plan) {
            accumulate_plan_pair<<<w.b,128,0,c.stream>>>(out.planned,raw,w.weight,int(p),lag,
                                                          1./sched.anchors[lag],a,b,c.err);
            launch_check();
        } else accumulate_pair(c,out.acc,raw,w.weight,lag,1./sched.anchors[lag],a,b,hraw);
        if(replay) {
            size_t pitch=sched.pairs.size()*stride*sizeof(double);
            double* dest=out.raw+(size_t(record)*w.b*sched.pairs.size()+p)*stride;
            cuda_check(cudaMemcpy2DAsync(dest,pitch,raw,stride*sizeof(double),stride*sizeof(double),w.b,
                                         cudaMemcpyDeviceToDevice,c.stream));
            if(hraw && out.higher_raw) {
                size_t hpitch=sched.pairs.size()*HIGHER_CH*sizeof(double);
                double* hdest=out.higher_raw+(size_t(record)*w.b*sched.pairs.size()+p)*HIGHER_CH;
                cuda_check(cudaMemcpy2DAsync(hdest,hpitch,hraw,HIGHER_CH*sizeof(double),
                                             HIGHER_CH*sizeof(double),w.b,
                                             cudaMemcpyDeviceToDevice,c.stream));
            }
        }
    }
    for (size_t j=0;j<sched.triple_slots.size();++j) {
        const auto& slots=sched.triple_slots[j];
        std::array<const Z*,18> g;
        for (int e=0;e<3;++e) {
            g[2*e]=w.end_up+slots[e]*w.dd;
            g[2*e+1]=w.end_dn+slots[e]*w.dd;
            for (int k=0;k<4;++k)
                g[6+4*e+k]=w.triple_edges+(size_t(4)*slots[3+e]+k)*w.dd;
        }
        const auto& plan=*sched.triple_plan;
        correlate_triple(c,t,plan,*w.triple_work,g.data(),w.triple_row);
        accumulate_plan_triple<<<w.b,128,0,c.stream>>>(out.planned,w.triple_row,w.weight,
                                                       int(j),plan.width,c.err);
        launch_check();
        if (out.raw_triples) {
            size_t columns=size_t(3)*plan.width,nt=sched.triple_slots.size();
            double* dst=out.raw_triples+(size_t(record)*w.b*nt+j)*columns;
            cuda_check(cudaMemcpy2DAsync(dst,nt*columns*sizeof(double),w.triple_row,columns*sizeof(double),
                                         columns*sizeof(double),w.b,cudaMemcpyDeviceToDevice,c.stream));
        }
    }
}
struct Timings {
    std::vector<cudaEvent_t> events;
    explicit Timings(int total):events(size_t(total)*3,nullptr) {
        try { for(auto& e:events) cuda_check(cudaEventCreate(&e)); }
        catch(...) { clear();throw; }
    }
    ~Timings(){ clear(); }
    void clear(){ for(auto e:events) if(e) cudaEventDestroy(e); }
    void stamp(Context& c,int sweep,int part) {
        cuda_check(cudaEventRecord(events[size_t(sweep)*3+part],c.stream));
    }
    void totals(double* out) const {
        out[0]=0.;out[1]=0.;
        for(size_t j=0;j<events.size();j+=3) for(int k=0;k<2;++k) {
            float ms=0;cuda_check(cudaEventElapsedTime(&ms,events[j+k],events[j+k+1]));out[k]+=ms;
        }
    }
};
template<bool SavedDraws=false>
inline void update_slice(Context& c,const dq_cuda_tables& tables,const dq_cuda_config& f,
                         Work& w,Outputs& out,bool replay,bool use_cache,bool audit,bool fault,
                         double* fields,int k,double log_ck,SliceGraphs& graphs,Z* saved_upper,int slot=0) {
    int mid=w.L/2,blocks=(w.b+127)/128;
    bool before=k<mid;
    if(k==mid && w.branches>1) split_bridges(c,tables,w,false,k);
    TargetTerm terms[3]{};
    Cut bare=w.left.at(k+1);
    bool split=before && w.branches>1;
    Cut first=split?branch_cut(w,1,k+1):bare,second=split?branch_cut(w,2,k+1):bare;
    slice_meta<<<dim3(blocks,w.branches),128,0,c.stream>>>(w.b,k,w.slice_index,before,log_ck,
        w.frame.scalars,bare.vol,first.vol,second.vol,bare.rad,first.rad,second.rad,
        w.left_radius,w.right_radius,w.pref,c.err);launch_check();
    int active=before?1:w.branches;
    for(int j=0;j<w.branches;++j) {
        int cut=graphs.enabled()?1:k+1;
        Cut left=before && j?branch_cut(w,j,cut):w.left.at(cut);
        size_t off=size_t(j)*w.b;
        terms[j]={left.q,frame_offset(w.frame,w.n,(before?0:j)*w.b).q,w.left_radius+off,w.right_radius+off,
                  j?w.pref+(j-1)*size_t(w.b):nullptr,graphs.enabled()?w.slice_index:nullptr};
    }
    double* old=fields+k*w.field_count;
    Z* layer=w.layers+k*w.dd;
    double* noise=replay?w.noise+size_t(k)*w.field_count:w.gaussian;
    double* uniform=replay?w.uniforms+size_t(k)*w.b:w.draw;
    if constexpr (SavedDraws) {
        if (!replay) {noise=w.block.noise+slot*w.field_count;uniform=w.block.uniforms+size_t(slot)*w.b;}
    } else if(!replay) {
        draws_kernel<<<w.b,threads,0,c.stream>>>(w.nf,w.rng,noise,uniform);launch_check();
    }
    if(f.mala) target(c,tables,w.b,old,layer,terms,w.branches,true,w.old_logs,w.old_drift,w.scratch,k);
    propose_kernel<<<w.b,threads,0,c.stream>>>(c.err,w.nf,k,f.mala,out.steps,old,noise,w.old_drift,
                                               w.candidate,w.forward,w.sweep_index,
                                               size_t(w.L)*w.field_count);launch_check();
    if (use_cache && (k==0 || k==mid)) zero(c,w.pcn.prior_lower,size_t(w.branches)*w.b);
    graphs.run(c,!before,[&]{
        int diagnostic=graphs.enabled()?-2:k;
        band_assemble(c,tables,w.b,w.candidate,w.arg,diagnostic);
        expm(c,w.d,w.b,w.arg,w.proposal_layer,w.scratch,diagnostic);
        if(f.mala) target(c,tables,w.b,w.candidate,w.proposal_layer,terms,w.branches,true,w.new_logs,
                          w.new_drift,w.scratch,diagnostic);
        else target_pair(c,tables,w.b,graphs.enabled()?w.layers:layer,w.proposal_layer,terms,w.branches,
                         w.old_logs,w.new_logs,w.scratch,diagnostic,use_cache?&w.pcn:nullptr,nullptr,
                         graphs.enabled()?w.slice_index:nullptr);
    });
    uint8_t* mask=replay?out.decisions+size_t(k)*w.b:nullptr;
    accept_kernel<<<w.b,threads,0,c.stream>>>(c.err,w.nf,w.d,k,w.L,f.mala,f.log_weight_shift,
          w.old_logs,w.new_logs,out.steps,uniform,w.candidate,w.proposal_layer,w.new_drift,w.forward,
          old,layer,w.count,w.weight,mask,w.sweep_index,w.selected,active>1?w.replicated:nullptr,active);launch_check();
    if (audit) {
        bool checkpoint=(k%mid)%16==0 || k%mid==mid/2 || k+1==w.L;
        audit_old_logs<<<blocks,128,0,c.stream>>>(c.err,k,w.b,checkpoint,fault && k==mid,bare.vol,w.frame.scalars,
            w.selected,w.old_logs,w.new_logs,w.old_audit);launch_check();
    }
    if (use_cache) commit_pcn(c,w.n,w.pcn,w.selected);
    const Z* selected=active>1?w.replicated:layer;
    Z* upper=saved_upper && active==1?saved_upper:w.upper;
    transport_advance(c,w.n,w.b*active,selected,w.frame,upper,w.scratch,k);
    if(saved_upper && upper!=saved_upper)
        copy(c,saved_upper,upper,w.nn,cudaMemcpyDeviceToDevice);
}
template<bool Adj>
__global__ void wrap_column_guard(int n,const Z* layer,const Z* basis,const Z* formed,
                                  const double* radius,double* raw_norm,double* raw_error,
                                  DeviceError* err,int cut) {
    if (block_failed(err)) return;
    int chain=blockIdx.x,d=2*n;
    size_t nn=size_t(n)*n*chain;
    layer+=4*nn;basis+=2*nn;formed+=2*nn;
    double formation=wrap_product_error<Adj>(d,n,d,layer,basis,formed);
    double gain=block_bound(d,d,layer);
    double scale=block_bound(d,n,formed);
    if (!threadIdx.x) {
        double bound=__dadd_ru(__dmul_ru(gain,wrap_frame_radius(n,radius[chain])),formation);
        if (!(radius[chain]>=0. && isfinite(bound) && isfinite(scale))) error(err,411,chain,cut,0);
        raw_norm[chain]=scale;raw_error[chain]=bound;
    }
}
template<bool Adj>
inline void wrap_columns(Context& c,Work& w,int term,const Z* layer,const Z* basis,const double* radius,int cut) {
    size_t offset=size_t(term)*w.b;
    Z* raw=w.block.columns+term*w.dn;
    gemm(c,Adj?CUBLAS_OP_C:CUBLAS_OP_N,CUBLAS_OP_N,w.d,w.n,w.d,layer,basis,raw,w.b);
    wrap_column_guard<Adj><<<w.b,threads,0,c.stream>>>(w.n,layer,basis,raw,radius,
        w.block.scale+offset,w.block.radius+offset,c.err,cut);launch_check();
}
void check_device(DeviceError status);
inline void wrap_check_status(Context& c) {
    DeviceError status{};
    copy(c,&status,c.err,1,cudaMemcpyDeviceToHost);
    cuda_check(cudaStreamSynchronize(c.stream));
    check_device(status);
}
inline bool wrap_step(Context& c,const dq_cuda_tables& tab,const dq_cuda_config& f,Work& w,
                      Outputs& out,int a,int step,const double* noise,const double* uniform,double log_ck) {
    auto& block=w.block;
    int cut=a+2,k=a+step,mid=w.L/2;
    bool before=a<mid,split=before && w.branches>1;
    Cut bare=w.left.at(cut);
    Cut first=split?branch_cut(w,1,cut):bare,second=split?branch_cut(w,2,cut):bare;
    slice_meta<<<dim3((w.b+127)/128,w.branches),128,0,c.stream>>>(w.b,k,w.slice_index,before,log_ck,
        w.frame.scalars,bare.vol,first.vol,second.vol,bare.rad,first.rad,second.rad,
        w.left_radius,w.right_radius,w.pref,c.err);launch_check();
    TargetTerm terms[3]{};
    RawTerm norms[3]{};
    for(int term=0;term<w.branches;++term) {
        size_t offset=size_t(term)*w.b;
        int li=before?term:0,ri=before?0:term;
        Cut left=li?branch_cut(w,li,cut):bare;
        const Z* right=w.frame.q+ri*w.dn;
        terms[term]={left.q,right,w.left_radius+offset,w.right_radius+offset,
                     term?w.pref+size_t(term-1)*w.b:nullptr};
        if(block.trace) {norms[term].margin=block.margin+2*offset;norms[term].svd=block.svd+2*offset;}
        if (!step) {
            if (term==li) wrap_columns<true>(c,w,li,block.layers+w.dd,left.q,w.left_radius+offset,k);
            terms[term].left=block.columns+li*w.dn;
            terms[term].left_radius=block.radius+size_t(li)*w.b;
            norms[term].left=block.scale+size_t(li)*w.b;
        } else {
            if (term==ri) wrap_columns<false>(c,w,ri,block.layers,right,w.right_radius+offset,k);
            terms[term].right=block.columns+ri*w.dn;
            terms[term].right_radius=block.radius+size_t(ri)*w.b;
            norms[term].right=block.scale+size_t(ri)*w.b;
        }
    }
    double* fields=block.fields+step*w.field_count;
    Z* layer=block.layers+step*w.dd;
    propose_kernel<<<w.b,threads,0,c.stream>>>(c.err,w.nf,k,false,out.steps,fields,noise,nullptr,
        w.candidate,w.forward,nullptr,0);launch_check();
    band_assemble(c,tab,w.b,w.candidate,w.arg,k);
    expm(c,w.d,w.b,w.arg,w.proposal_layer,w.scratch,k);
    target_pair<true>(c,tab,w.b,layer,w.proposal_layer,terms,w.branches,w.old_logs,w.new_logs,w.scratch,
                      k,nullptr,nullptr,nullptr,norms,block.retry);
    int status=0;
    copy(c,&status,block.retry,1,cudaMemcpyDeviceToHost);
    wrap_check_status(c);
    if(block.trace) {
        int lanes=2*w.b*w.branches;
        std::vector<double> margin(lanes);
        std::vector<int> svd(lanes);
        copy(c,margin.data(),block.margin,lanes,cudaMemcpyDeviceToHost);
        copy(c,svd.data(),block.svd,lanes,cudaMemcpyDeviceToHost);
        cuda_check(cudaStreamSynchronize(c.stream));
        for(int term=0;term<w.branches;++term) {
            int first=2*w.b*term,last=first+2*w.b;
            std::fprintf(stderr,"nwrap slice=%d branch=%d attempts=%d svd=%d min_gap=%.17g retry=%d\n",
                k,term,2*w.b,int(std::count(svd.begin()+first,svd.begin()+last,1)),
                *std::min_element(margin.begin()+first,margin.begin()+last),status);
        }
    }
    if (status) return false;
    accept_kernel<<<w.b,threads,0,c.stream>>>(c.err,w.nf,w.d,k,w.L,false,f.log_weight_shift,
        w.old_logs,w.new_logs,out.steps,uniform,w.candidate,w.proposal_layer,nullptr,w.forward,
        fields,layer,block.count,block.weight,block.mask+size_t(step)*w.b,nullptr,nullptr,nullptr,1);
    launch_check();
    return true;
}
inline void update_block(Context& c,const dq_cuda_tables& tab,const dq_cuda_config& f,Work& w,Outputs& out,
                         bool replay,double* fields,int a,int sweep,double log_ck,SliceGraphs& graphs) {
    auto& block=w.block;
    if (a==w.L/2 && w.branches>1) split_bridges(c,tab,w,false,a);
    constexpr auto d2d=cudaMemcpyDeviceToDevice;
    copy(c,block.layers,w.layers+a*w.dd,2*w.dd,d2d);
    copy(c,block.fields,fields+a*w.field_count,2*w.field_count,d2d);
    copy(c,block.count,w.count,w.b,d2d);copy(c,block.weight,w.weight,w.b,d2d);
    zero(c,block.retry,1);
    size_t tape=size_t(sweep)*w.L+a;
    const double* noise=replay?w.noise+tape*w.field_count:block.noise;
    const double* uniform=replay?w.uniforms+tape*w.b:block.uniforms;
    if (!replay) for(int step=0;step<2;++step) {
        draws_kernel<<<w.b,threads,0,c.stream>>>(w.nf,w.rng,block.noise+step*w.field_count,
            block.uniforms+size_t(step)*w.b);launch_check();
    }
    for(int step=0;step<2;++step) {
        if (!wrap_step(c,tab,f,w,out,a,step,noise+step*w.field_count,uniform+size_t(step)*w.b,log_ck)) {
            if (block.trace)
                std::fprintf(stderr,"nwrap retry=410 sweep=%d block=%d slice=%d\n",sweep,a,a+step);
            std::swap(w.frame,block.reverse);
            backward_frames(c,tab,w,0,a+1);
            std::swap(w.frame,block.reverse);
            for(int slot=0;slot<2;++slot)
                update_slice<true>(c,tab,f,w,out,replay,false,false,false,fields,a+slot,log_ck,graphs,nullptr,slot);
            return;
        }
    }
    wrap_advance<false>(c,w,block.layers,block.layers+w.dd,a<w.L/2?1:w.branches,a+1);
    wrap_check_status(c);
    copy(c,w.layers+a*w.dd,block.layers,2*w.dd,d2d);
    copy(c,fields+a*w.field_count,block.fields,2*w.field_count,d2d);
    copy(c,w.count,block.count,w.b,d2d);copy(c,w.weight,block.weight,w.b,d2d);
    if (replay) copy(c,out.decisions+tape*w.b,block.mask,2*size_t(w.b),d2d);
}
template<bool Wrapped>
inline void run_path(Context& c,const dq_cuda_tables& tables,const dq_cuda_config& f,Work& w,
                     Outputs& out,const Schedule& sched,bool replay,Timings& times,SliceGraphs& graphs) {
    int mid=w.L/2,blocks=(w.b+127)/128;
    const bool full_path=!sched.edges.empty();
    const char* cache_setting=std::getenv("DQCUDA_PCN_CACHE");
    const char* transport=std::getenv("DQCUDA_OLD_TRANSPORT");
    bool allow=!Wrapped && !f.mala && (!cache_setting || std::strcmp(cache_setting,"0")!=0) &&
               (!transport || std::strcmp(transport,"0")!=0);
    bool audit=allow && transport && std::strcmp(transport,"1")==0;
    bool use_cache=allow && replay && cache_setting && !audit;
    bool fault=false;
#ifdef DQCUDA_PROFILE_CERTS
    const char* inject=std::getenv("DQCUDA_TEST_OLD_CHECKPOINT_FAULT");
    fault=inject && std::strcmp(inject,"1")==0;
#endif
    double* fields=replay?out.fields:w.fields;
    auto right_slot=[&](int k){return full_path?k:(k==0?0:(k==mid?1:2));};
    if(!replay) {
        seeds_kernel<<<w.b,threads,0,c.stream>>>(w.rng,f.seed,f.chain_offset);launch_check();
    }
    ones_kernel<<<blocks,128,0,c.stream>>>(w.b,w.ones);launch_check();
    for(int k=0;k<w.L;++k) {
        double* layer_fields=fields+k*w.field_count;
        if(!replay) {
            draws_kernel<<<w.b,threads,0,c.stream>>>(w.nf,w.rng,layer_fields,nullptr);launch_check();
        }
        band_assemble(c,tables,w.b,layer_fields,w.arg,k);
        expm(c,w.d,w.b,w.arg,w.layers+k*w.dd,w.scratch,k);
    }
    auto recording=[&](int sweep) {int sample=sweep-f.warmup;
        return full_path && sample>=0 && sample%f.every==first_record(f);};
    if (Wrapped && !recording(0)) backward_frames<true>(c,tables,w,0);
    else backward_frames(c,tables,w,0);
    int record=0;
    double log_ck=w.branches==1?0.:std::log(f.bridge_weight)-std::log(2.);
    for(int sweep=0;sweep<f.warmup+f.sweeps;++sweep) {
        int sample=sweep-f.warmup;
        bool measured=full_path && sample>=0 && sample%f.every==first_record(f);
        times.stamp(c,sweep,0);
        if (replay) {
            set_sweep_kernel<<<1,1,0,c.stream>>>(sweep,w.sweep_index);launch_check();
        }
        begin_frame(c,w,0);save_cut(c,w.frame,w.right.at(0),w);
        zero(c,w.count,w.b);
        for(int k=0;k<w.L;++k) {
            if(Wrapped && !measured && k%mid+1<mid) {
                update_block(c,tables,f,w,out,replay,fields,k,sweep,log_ck,graphs);
                ++k;
            } else update_slice(c,tables,f,w,out,replay,use_cache,audit,fault,fields,k,log_ck,graphs,
                         measured?w.up_upper+k*w.nn:nullptr);
            if(measured || k+1==w.L || k+1==mid)
                save_cut(c,w.frame,w.right.at(right_slot(k+1)),w);
        }
        if(Wrapped && !measured && !recording(sweep+1)) backward_frames<true>(c,tables,w,0);
        else backward_frames(c,tables,w,0);
        for(int j=0;j<3;++j) {
            int k=j*mid;
            Cut r=w.right.at(right_slot(k));
            factor_cut(c,w,w.left.at(k),r,k,j==1?w.xu:nullptr,w.logcuts+j*w.b);
            if(j==1) transport_product(c,w.n,CUBLAS_OP_N,CUBLAS_OP_N,w.d,w.d,w.n,r.q,w.xu,w.rho,w.b);
        }
        cross_kernel<<<blocks,128,0,c.stream>>>(c.err,w.b,w.n,w.L,w.logcuts,out.cross);launch_check();
        transport_product(c,w.n,CUBLAS_OP_N,CUBLAS_OP_N,w.d,w.d,w.d,w.rho,w.rho,w.square,w.b);
        idempotency_kernel<<<w.b,threads,0,c.stream>>>(c.err,w.d,mid,w.rho,w.square,out.idem);
        launch_check();
        bool adapt=f.tune && f.warmup>=20 && sweep<int(.6*f.warmup);
        tune_kernel<<<blocks,128,0,c.stream>>>(w.b,w.L,sweep,sample>=0,adapt,f.mala,out.steps,w.count,
                                 replay?out.history+size_t(sweep)*w.b:nullptr,out.accepts);launch_check();
        if(sample>=0) {
            size_t base=size_t(sample)*w.b;
            copy(c,out.weights+base,w.weight,w.b,cudaMemcpyDeviceToDevice);
            midpoint(c,tables,w.rho,w.b,out.obs+8*base,out.angular+2*base);
        }
        times.stamp(c,sweep,1);
        if(measured) measure_pairs(c,tables,w,out,sched,record++,replay);
        times.stamp(c,sweep,2);
    }
}
}
