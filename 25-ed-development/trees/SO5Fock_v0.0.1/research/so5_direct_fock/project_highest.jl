function lower_raw(v::D.VectorF,N)
    out=D.VectorF()
    for (s,x) in v,m in 0:N-2,f in 0:3
        t,sign=D.car(s,((true,4m+f),(false,4(m+1)+f)))
        sign==0 || (out[t]=get(out,t,0.0)+sign*sqrt((m+1)*(N-1-m))*x)
    end
    out
end

"""Matrix-free orthogonal projection onto ker(L+) at fixed orbital M.

Solve (L+L-)y=L+v in the M+1 Fock coordinates by sparse CG. The operator
is positive on this image. A failed residual, nonpositive curvature, time,
entry, RSS, or stagnation gate returns an incomplete record and no cleaned v.
"""
function project_highest(v::D.VectorF,N;max_seconds=60.0,
                         max_rss_bytes=4*1024^3,max_entries=300_000,
                         max_iter=60,relative_tolerance=1e-6,
                         absolute_tolerance=1e-15)
    started=time();deadline=started+max_seconds
    rhs=D.raising(v,N);rhs_norm=D.norm_sparse(rhs)
    target=max(absolute_tolerance,relative_tolerance*rhs_norm)
    if rhs_norm<=target
        return (complete=true,reason="already in kernel",clean=copy(v),
                correction_norm=0.0,rhs_norm=rhs_norm,
                final_residual=rhs_norm,operator_residual=rhs_norm,
                iterations=0,max_entries=length(rhs),
                seconds=time()-started,trace=Float64[rhs_norm])
    end
    y=D.VectorF();r=copy(rhs);p=copy(r);rr=D.dot_sparse(r,r)
    trace=Float64[sqrt(rr)];peak=maximum((length(rhs),length(v)))
    reason="iteration limit"
    for iteration in 1:max_iter
        time()>deadline && (reason="time budget";break)
        Sys.maxrss()>max_rss_bytes && (reason="RSS budget";break)
        Ap=D.raising(lower_raw(p,N),N)
        peak=max(peak,length(y),length(r),length(p),length(Ap))
        peak>max_entries && (reason="sparse entry budget";break)
        curvature=D.dot_sparse(p,Ap)
        curvature>0 || (reason="nonpositive CG curvature";break)
        alpha=rr/curvature
        D.add_scaled!(y,p,alpha;trim=false)
        D.add_scaled!(r,Ap,-alpha;trim=false)
        rr_new=D.dot_sparse(r,r);residual=sqrt(rr_new)
        push!(trace,residual)
        if residual<=target
            true_residual=copy(rhs)
            D.add_scaled!(true_residual,D.raising(lower_raw(y,N),N),-1.0;trim=false)
            explicit_norm=D.norm_sparse(true_residual)
            explicit_norm<=10target || (reason="explicit operator residual gate";break)
            correction=lower_raw(y,N)
            clean=copy(v);D.add_scaled!(clean,correction,-1.0;trim=false)
            D.prune!(clean;tol=1e-14)
            n=D.norm_sparse(clean)
            clean=Dict(s=>x/n for (s,x) in clean)
            final=D.norm_sparse(D.raising(clean,N))
            final<=2e-8 || (reason="post-projection L+ gate";break)
            return (complete=true,reason="",clean=clean,
                    correction_norm=D.norm_sparse(correction),
                    rhs_norm=rhs_norm,final_residual=final,
                    operator_residual=explicit_norm,
                    iterations=iteration,max_entries=peak,
                    seconds=time()-started,trace=trace)
        end
        # CG residuals need not decrease monotonically. The fixed iteration,
        # time, sparse-entry and explicit Ay-rhs gates bound this solve.
        beta=rr_new/rr
        nextp=copy(r);D.add_scaled!(nextp,p,beta;trim=false)
        p=nextp;rr=rr_new
    end
    explicit=copy(rhs)
    D.add_scaled!(explicit,D.raising(lower_raw(y,N),N),-1.0;trim=false)
    (complete=false,reason=reason,clean=nothing,correction_norm=NaN,
     rhs_norm=rhs_norm,final_residual=last(trace),
     operator_residual=D.norm_sparse(explicit),target_residual=target,
     iterations=length(trace)-1,max_entries=peak,
     seconds=time()-started,trace=trace)
end
