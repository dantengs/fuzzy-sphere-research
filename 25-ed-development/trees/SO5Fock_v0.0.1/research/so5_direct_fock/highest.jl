module SO5HighestFock

include("parent.jl")
using .SO5ParentFock
const P=SO5ParentFock
const D=P.D
include("project_highest.jl")
export build_highest_target, orbital_lower, materialize_multiplet, project_highest

function orbital_lower(v::D.VectorF,N)
    out=D.VectorF()
    for (s,x) in v,m in 0:N-2,f in 0:3
        t,sign=D.car(s,((true,4m+f),(false,4(m+1)+f)))
        sign==0 || (out[t]=get(out,t,0.0)+sign*sqrt((m+1)*(N-1-m))*x)
    end
    D.prune!(out;tol=1e-14)
end

function resource_check(deadline,max_rss_bytes,detail)
    time()>deadline && throw(P.BudgetStop("time budget $detail"))
    Sys.maxrss()>max_rss_bytes && throw(P.BudgetStop("RSS budget $detail"))
end

"""Regenerate one normalized SU(2) multiplet from its stored highest weight."""
function materialize_multiplet(highest::D.VectorF,N,J,deadline,max_rss_bytes,
                               max_stage_entries;min_M=-J)
    -J<=min_M<=J || throw(ArgumentError("invalid minimum magnetic component"))
    out=Dict{Int,D.VectorF}(J=>highest)
    entries=length(highest)
    for M in J:-1:min_M+1
        next=orbital_lower(out[M],N)
        fac=sqrt((J+M)*(J-M+1))
        next=Dict(s=>x/fac for (s,x) in next)
        out[M-1]=next
        entries+=length(next)
        entries>max_stage_entries && throw(P.BudgetStop("staged parent entry budget at L=$J"))
        resource_check(deadline,max_rss_bytes,"while lowering L=$J")
    end
    out,entries
end

function minimum_needed_M(J,p,N,allowed,reachable)
    p==N && return J
    needed=Int[]
    for ell in allowed,K in abs(J-ell):J+ell
        K in reachable[p+1] || continue
        push!(needed,max(-J,K-ell))
    end
    isempty(needed) ? J : minimum(needed)
end

# Only child M=K is needed for rank admission; other child M components are
# regenerated later from the accepted highest-weight column.
function couple_highest(A,J,B,ell,K,deadline,max_rss_bytes,max_candidate_entries)
    out=D.VectorF();products=0
    for ma in -J:J
        mb=K-ma
        abs(mb)>ell && continue
        z=D.cg(2J,2ma,2ell,2mb,2K,2K)
        abs(z)<1e-14 && continue
        for (a,x) in A[ma],(b,y) in B[mb]
            s,sign=D.wedge(a,b)
            sign==0 || (out[s]=get(out,s,0.0)+sign*z*x*y)
            products+=1
            if products%4096==0
                length(out)>max_candidate_entries &&
                    throw(P.BudgetStop("highest child entry budget at L=$K"))
                resource_check(deadline,max_rss_bytes,"during child coupling")
            end
        end
    end
    D.prune!(out;tol=1e-14)
    length(out)>max_candidate_entries &&
        throw(P.BudgetStop("highest child entry budget at L=$K"))
    out,products
end

raising_ratio(v,N)=D.norm_sparse(v)>0 ?
    D.norm_sparse(D.raising(v,N))/D.norm_sparse(v) : 0.0

function stage_covariance_error(A,J,N)
    minimum_M=minimum(keys(A));worst=0.0;where=(M=J,kind="none")
    for M in minimum_M:J
        err=abs(D.norm_sparse(A[M])-1)
        if err>worst;worst=err;where=(M=M,kind="normalization");end
        M==J && continue
        raised=D.raising(A[M],N)
        D.add_scaled!(raised,A[M+1],-sqrt((J-M)*(J+M+1));trim=false)
        err=D.norm_sparse(raised)
        if err>worst;worst=err;where=(M=M,kind="raising_covariance");end
    end
    worst,where
end

function accept_highest!(block::Vector{D.VectorF},candidate::D.VectorF,N;
                         tol=2e-8,diagnostic=false)
    n=D.norm_sparse(candidate)
    n<1e-12 && return false,0,0.0,0.0,nothing
    before=diagnostic ? raising_ratio(candidate,N) : NaN
    v=Dict(s=>x/n for (s,x) in candidate)
    dots=0
    after_pass=Float64[]
    for _ in 1:2
        for b in block
            z=D.dot_sparse(b,v);dots+=1
            D.add_scaled!(v,b,-z;trim=false)
        end
        diagnostic && push!(after_pass,raising_ratio(v,N))
    end
    residual=D.norm_sparse(v)
    trace=diagnostic ? (before=before,after_first=after_pass[1],
                        after_second=after_pass[2],after_prune=NaN) : nothing
    residual<=tol && return false,dots,residual,0.0,trace
    v=Dict(s=>x/residual for (s,x) in v)
    D.prune!(v;tol=1e-14)
    vnorm=D.norm_sparse(v)
    normalized=Dict(s=>x/vnorm for (s,x) in v)
    ladder_error=D.norm_sparse(D.raising(normalized,N))
    diagnostic && (trace=(before=before,after_first=after_pass[1],
                          after_second=after_pass[2],after_prune=ladder_error))
    ladder_error>2e-8 && return false,dots,residual,ladder_error,trace
    push!(block,normalized)
    true,dots,residual,ladder_error,trace
end

function purify_accepted!(block,N,deadline,max_rss_bytes,max_projection_entries,
                          max_projection_iter)
    remaining=deadline-time()
    remaining>0 || throw(P.BudgetStop("time budget before highest projection"))
    projected=project_highest(block[end],N;max_seconds=min(20.0,remaining),
                              max_rss_bytes,max_entries=max_projection_entries,
                              max_iter=max_projection_iter)
    projected.complete || throw(P.BudgetStop(
        "highest projection: $(projected.reason); rhs=$(projected.rhs_norm); " *
        "target=$(projected.target_residual); residual=$(projected.final_residual); " *
        "explicit=$(projected.operator_residual); trace=$(projected.trace)"))
    clean=projected.clean
    for _ in 1:2,b in block[1:end-1]
        D.add_scaled!(clean,b,-D.dot_sparse(b,clean);trim=false)
    end
    n=D.norm_sparse(clean)
    n>1e-8 || throw(P.BudgetStop("highest projection lost accepted rank"))
    clean=Dict(s=>x/n for (s,x) in clean)
    raising=D.norm_sparse(D.raising(clean,N))
    raising<=2e-8 || throw(P.BudgetStop("post-projection L+ gate: $raising"))
    overlap=maximum((abs(D.dot_sparse(b,clean)) for b in block[1:end-1]);init=0.0)
    overlap<=2e-8 || throw(P.BudgetStop("post-projection orthogonality gate: $overlap"))
    block[end]=clean
    (iterations=projected.iterations,seconds=projected.seconds,
     correction=projected.correction_norm,peak_entries=projected.max_entries,
     raising=raising)
end

function ladder_spot_error(layer,p,N,allowed,reachable,deadline,max_rss_bytes,
                           max_stage_entries)
    error=0.0;detail=(J=0,index=0,M=0,kind="none",value=0.0)
    for (J,block) in layer
        isempty(block) && continue
        for index in unique((1,length(block)))
            min_M=minimum_needed_M(J,p,N,allowed,reachable)
            A,_=materialize_multiplet(block[index],N,J,deadline,max_rss_bytes,
                                      max_stage_entries;min_M)
            for M in min_M:J
                nerr=abs(D.norm_sparse(A[M])-1)
                if nerr>error
                    error=nerr;detail=(J=J,index=index,M=M,kind="normalization",value=nerr)
                end
                M==J && continue
                raised=D.raising(A[M],N)
                D.add_scaled!(raised,A[M+1],-sqrt((J-M)*(J+M+1));trim=false)
                rerr=D.norm_sparse(raised)
                if rerr>error
                    error=rerr;detail=(J=J,index=index,M=M,kind="raising_covariance",value=rerr)
                end
            end
        end
    end
    error,detail
end

live_highest_entries(layer)=sum(length(v) for block in values(layer) for v in block;init=0)

function root_raw(v,N,terms)
    out=D.VectorF()
    for (s,x) in v,m in 0:N-1,(f,g,z) in terms
        t,sign=D.car(s,((true,4m+f),(false,4m+g)))
        sign==0 || (out[t]=get(out,t,0.0)+sign*z*x)
    end
    out
end

"""Certify a rank-complete parent layer against independent per-L characters.

The count is only an upper-bound argument after every retained column has
passed the physical Fock, internal SO(5), highest-weight and local Gram gates.
"""
function certify_full_layer(layer,p,N,L,allowed,reachable,prior_records,deadline,
                            max_rss_bytes,max_stage_entries)
    started=time()
    expected=Dict(J=>d for (J,d) in D.character_singlet_multiplicities(N,2p)
                  if J in reachable[p])
    actual=Dict(J=>length(block) for (J,block) in layer if !isempty(block))
    prior_ok=all(z->z.status=="complete" && z.character_verified && z.ladder_verified,
                 prior_records)
    if actual!=expected || !prior_ok
        return (certified=false,reason="per-L rank or prior-layer gate",
                expected=expected,actual=actual,checked=0,root1=NaN,root2=NaN,
                raising=NaN,orthogonality=NaN,ladder=NaN,
                seconds=time()-started)
    end
    root1=((0,1,1.0),(3,2,-1.0));root2=((1,3,1.0),)
    max_root1=0.0;max_root2=0.0;max_raise=0.0;max_orth=0.0;max_ladder=0.0
    checked=0;reason=""
    try
        for J in sort!(collect(keys(layer)))
            block=layer[J]
            for i in eachindex(block)
                resource_check(deadline,max_rss_bytes,"during rank-complete certificate")
                v=block[i];checked+=1
                max_orth=max(max_orth,abs(D.norm_sparse(v)-1))
                max_raise=max(max_raise,D.norm_sparse(D.raising(v,N)))
                max_root1=max(max_root1,D.norm_sparse(root_raw(v,N,root1)))
                max_root2=max(max_root2,D.norm_sparse(root_raw(v,N,root2)))
                for j in 1:i-1
                    max_orth=max(max_orth,abs(D.dot_sparse(v,block[j])))
                end
                for s in keys(v)
                    charges=ntuple(f->sum(Int((s>>(4m+f-1))&UInt64(1)) for m in 0:N-1),4)
                    if count_ones(s)!=2p ||
                       sum((2m-N+1)*count_ones((s>>(4m))&UInt64(15))
                           for m in 0:N-1)!=2J ||
                       charges[1]!=charges[3] || charges[2]!=charges[4]
                        throw(P.BudgetStop("physical Fock Ne/M/q00 label gate"))
                    end
                end
                min_M=minimum_needed_M(J,p,N,allowed,reachable)
                stage,_=materialize_multiplet(v,N,J,deadline,max_rss_bytes,
                                              max_stage_entries;min_M)
                err,_=stage_covariance_error(stage,J,N)
                max_ladder=max(max_ladder,err)
            end
        end
    catch err
        err isa P.BudgetStop || rethrow()
        reason=err.detail
    end
    certified=isempty(reason) && checked==sum(values(expected)) &&
              maximum((max_root1,max_root2,max_raise,max_orth,max_ladder))<2e-8
    !certified && isempty(reason) && (reason="SO5/L/Gram/ladder residual gate")
    (certified=certified,reason=reason,expected=expected,actual=actual,
     checked=checked,root1=max_root1,root2=max_root2,raising=max_raise,
     orthogonality=max_orth,ladder=max_ladder,seconds=time()-started)
end

"""Highest-weight-only parent recursion, with explicit time/RSS/entry caps."""
function build_highest_target(N::Int;L=2,Cplus=true,max_seconds=600.0,
                              max_rss_bytes=8*1024^3,max_live_entries=8_000_000,
                              max_stage_entries=1_000_000,
                              max_candidate_entries=250_000,
                              max_candidates_per_layer=50_000,
                              retain_partial_layer=false,diagnostic=false,
                              purify=true,max_projection_entries=300_000,
                              max_projection_iter=60,
                              rank_complete_early_stop=true,
                              certify_all_completed_layers=false)
    N in (2,4,6,8) || throw(ArgumentError("bounded highest-weight prototype supports N=2,4,6,8"))
    t0=time();deadline=t0+max_seconds
    allowed=collect((N-1)%2:2:N-1)
    reachable=P.reachable_angular_momenta(N,L,allowed)
    pairs=Dict(ell=>D.pair_multiplet(N,ell) for ell in allowed)
    layer=Dict{Int,Vector{D.VectorF}}()
    for ell in allowed
        ell in reachable[1] || continue
        v=pairs[ell][ell];n=D.norm_sparse(v)
        push!(get!(() -> D.VectorF[],layer,ell),Dict(s=>x/n for (s,x) in v))
    end
    records=NamedTuple[]
    completed_certificates=NamedTuple[]
    diagnostic_entries=NamedTuple[]
    function record(p,candidates,nonzero,accepted,products,dots,stage_peak,live_peak,
                    max_rejected_residual,min_accepted_residual,max_unstable_ladder,
                    max_accepted_ladder,purified,projection_iterations,
                    projection_seconds,max_correction,peak_projection_entries,seconds;
                    status="complete",channels_exhausted=true)
        ranks=Dict(J=>length(block) for (J,block) in layer if !isempty(block))
        tchar=time()
        expected=status=="complete" ?
            Dict(J=>d for (J,d) in D.character_singlet_multiplicities(N,2p)
                 if J in reachable[p]) : Dict{Int,Int}()
        character_seconds=time()-tchar
        character_ok=status=="complete" && ranks==expected
        tladder=time()
        ladder_error,ladder_detail=status=="complete" ?
            ladder_spot_error(layer,p,N,allowed,reachable,deadline,max_rss_bytes,
                              max_stage_entries) :
            (NaN,(J=0,index=0,M=0,kind="not_checked",value=NaN))
        ladder_seconds=time()-tladder
        ladder_ok=status=="complete" && ladder_error<=2e-8
        final_status=status=="complete" && !character_ok ? "character_stop" :
                     status=="complete" && !ladder_ok ? "ladder_stop" : status
        support=Set{D.State}()
        for block in values(layer),v in block;union!(support,keys(v));end
        (layer=p,status=final_status,channels_exhausted=channels_exhausted,
         candidates=candidates,nonzero=nonzero,
         accepted=accepted,products=products,orthogonalization_inner_products=dots,
         maximum_rejected_rank_residual=max_rejected_residual,
         minimum_accepted_rank_residual=min_accepted_residual,
         maximum_rejected_ladder_error=max_unstable_ladder,
         maximum_accepted_highest_raising_error=max_accepted_ladder,
         purification_enabled=purify,purified_columns=purified,
         projection_iterations=projection_iterations,
         projection_seconds=projection_seconds,
         maximum_projection_correction_norm=max_correction,
         peak_projection_sparse_entries=peak_projection_entries,
         ranks_by_L=ranks,character_verified=character_ok,
         character_seconds=character_seconds,ladder_spot_error=ladder_error,
         ladder_failure_detail=ladder_detail,
         ladder_verified=ladder_ok,
         ladder_seconds=ladder_seconds,live_highest_entries=live_highest_entries(layer),
         peak_staged_parent_entries=stage_peak,peak_live_plus_staged_entries=live_peak,
         unique_highest_fock_support=length(support),
         maximum_highest_component_support=maximum((length(v) for block in values(layer)
                                                     for v in block);init=0),
         maximum_local_gram_order=maximum((length(block) for block in values(layer));init=0),
         gram_matrix_allocated=false,seconds=seconds,rss_bytes=Sys.maxrss())
    end
    push!(records,record(1,length(layer),length(layer),length(layer),0,0,0,
                         live_highest_entries(layer),0.0,1.0,0.0,0.0,
                         0,0,0.0,0.0,0,time()-t0))
    records[end].status=="complete" || error("highest-weight pair initialization failed")
    stopped=nothing
    if certify_all_completed_layers
        initial_certificate=certify_full_layer(layer,1,N,L,allowed,reachable,
            records[1:0],min(deadline,time()+(N==8 ? 120.0 : 60.0)),
            max_rss_bytes,max_stage_entries)
        push!(completed_certificates,initial_certificate)
        initial_certificate.certified ||
            (stopped="layer 1 physical certificate: $(initial_certificate.reason)")
    end
    layer_certificate=nothing
    last_source_layer=nothing
    for p in 2:N
        stopped===nothing || break
        previous=layer
        last_source_layer=previous
        layer=Dict{Int,Vector{D.VectorF}}()
        candidates=0;nonzero=0;accepted=0;products=0;dots=0
        stage_peak=0;live_peak=live_highest_entries(previous);tp=time()
        max_rejected_residual=0.0;min_accepted_residual=1.0
        max_unstable_ladder=0.0
        max_accepted_ladder=0.0
        purified=0;projection_iterations=0;projection_seconds=0.0
        max_correction=0.0;peak_projection_entries=0
        previous_live=live_peak;next_live=0
        early_certified=false
        target_ranks=N in (6,8) && p==N-1 && rank_complete_early_stop ?
            Dict(J=>d for (J,d) in D.character_singlet_multiplicities(N,2p)
                 if J in reachable[p]) : nothing
        try
            for J in sort!(collect(keys(previous))),(parent_index,parent) in enumerate(previous[J])
                min_M=minimum_needed_M(J,p-1,N,allowed,reachable)
                A,staged=materialize_multiplet(parent,N,J,deadline,max_rss_bytes,
                                               max_stage_entries;min_M)
                if diagnostic
                    covariance,where=stage_covariance_error(A,J,N)
                    push!(diagnostic_entries,(event="parent",layer=p,source_J=J,
                          parent_index=parent_index,ell=0,target_K=0,
                          candidate_index=0,accepted_index=0,source_M=where.M,
                          kind=where.kind,stage_covariance=covariance,
                          highest_raising=raising_ratio(parent,N),rank_residual=NaN,
                          before=NaN,after_first=NaN,after_second=NaN,
                          after_prune=NaN,accepted=false))
                end
                stage_peak=max(stage_peak,staged)
                live_peak=max(live_peak,previous_live+next_live+staged)
                live_peak>max_live_entries &&
                    throw(P.BudgetStop("live plus staged entry budget at layer $p"))
                for ell in allowed,K in abs(J-ell):J+ell
                    K in reachable[p] || continue
                    resource_check(deadline,max_rss_bytes,"before layer $p child")
                    candidates+=1
                    candidates>max_candidates_per_layer &&
                        throw(P.BudgetStop("candidate count budget at layer $p"))
                    child,np=couple_highest(A,J,pairs[ell],ell,K,deadline,max_rss_bytes,
                                            max_candidate_entries)
                    products+=np
                    D.norm_sparse(child)>1e-10 || continue
                    nonzero+=1
                    block=get!(() -> D.VectorF[],layer,K)
                    kept,ndot,rank_residual,child_ladder,trace=
                        accept_highest!(block,child,N;diagnostic)
                    dots+=ndot
                    if diagnostic
                        push!(diagnostic_entries,(event="child",layer=p,source_J=J,
                              parent_index=parent_index,ell=ell,target_K=K,
                              candidate_index=candidates,
                              accepted_index=kept ? length(block) : 0,
                              source_M=0,kind="highest",stage_covariance=NaN,
                              highest_raising=NaN,rank_residual=rank_residual,
                              before=trace===nothing ? NaN : trace.before,
                              after_first=trace===nothing ? NaN : trace.after_first,
                              after_second=trace===nothing ? NaN : trace.after_second,
                              after_prune=trace===nothing ? NaN : trace.after_prune,
                              accepted=kept))
                    end
                    if kept
                        if purify
                            info=try
                                purify_accepted!(block,N,deadline,max_rss_bytes,
                                                 max_projection_entries,
                                                 max_projection_iter)
                            catch err
                                err isa P.BudgetStop || rethrow()
                                throw(P.BudgetStop("layer=$p source_J=$J parent=$parent_index " *
                                    "ell=$ell target_K=$K candidate=$candidates: $(err.detail)"))
                            end
                            purified+=1;projection_iterations+=info.iterations
                            projection_seconds+=info.seconds
                            max_correction=max(max_correction,info.correction)
                            peak_projection_entries=max(peak_projection_entries,
                                                        info.peak_entries)
                            child_ladder=info.raising
                        end
                        accepted+=1
                        min_accepted_residual=min(min_accepted_residual,rank_residual)
                        max_accepted_ladder=max(max_accepted_ladder,child_ladder)
                        next_live+=length(block[end])
                        live_peak=max(live_peak,previous_live+next_live+staged)
                        live_peak>max_live_entries &&
                            throw(P.BudgetStop("live plus staged entry budget at layer $p"))
                        if target_ranks!==nothing &&
                           Dict(J=>length(block) for (J,block) in layer
                                if !isempty(block))==target_ranks
                            layer_certificate=certify_full_layer(layer,p,N,L,allowed,
                                reachable,records,min(deadline,time()+60.0),
                                max_rss_bytes,max_stage_entries)
                            layer_certificate.certified ||
                                throw(P.BudgetStop("rank-complete certificate: $(layer_certificate.reason)"))
                            early_certified=true
                            break
                        end
                    else
                        max_rejected_residual=max(max_rejected_residual,rank_residual)
                        max_unstable_ladder=max(max_unstable_ladder,child_ladder)
                    end
                end
                early_certified && break
                # A and all lower M are released before the next parent.
            end
        catch err
            err isa P.BudgetStop || rethrow()
            stopped=err.detail
        end
        rec=record(p,candidates,nonzero,accepted,products,dots,stage_peak,
                   live_peak,max_rejected_residual,min_accepted_residual,
                   max_unstable_ladder,max_accepted_ladder,purified,
                   projection_iterations,projection_seconds,max_correction,
                   peak_projection_entries,time()-tp;
                   status=stopped===nothing ? "complete" : "budget_stop",
                   channels_exhausted=!early_certified)
        push!(records,rec)
        if certify_all_completed_layers && rec.status=="complete"
            certificate=early_certified ? layer_certificate :
                certify_full_layer(layer,p,N,L,allowed,reachable,records[1:end-1],
                    min(deadline,time()+(N==8 ? 120.0 : 60.0)),
                    max_rss_bytes,max_stage_entries)
            push!(completed_certificates,certificate)
            certificate.certified ||
                (stopped="layer $p physical certificate: $(certificate.reason)")
        end
        if rec.status=="character_stop"
            stopped="independent character mismatch at layer $p: ranks=$(rec.ranks_by_L)"
        elseif rec.status=="ladder_stop"
            stopped="orbital ladder residual $(rec.ladder_spot_error) at layer $p; maximum accepted highest L+=$(rec.maximum_accepted_highest_raising_error)"
        end
        stopped===nothing || break
    end
    if stopped!==nothing
        return (complete=false,reason=stopped,basis=D.VectorF[],
                singlet_rank=0,target_rank=0,layers=records,
                wall_seconds=time()-t0,rss_bytes=Sys.maxrss(),
                partial_layer=retain_partial_layer ? layer : nothing,
                partial_source_layer=retain_partial_layer ? last_source_layer : nothing,
                layer_certificate=layer_certificate,
                completed_certificates=completed_certificates,
                diagnostic_entries=diagnostic ? diagnostic_entries : nothing)
    end
    final=get(layer,L,D.VectorF[])
    basis=D.VectorF[]
    for v in final
        if Cplus
            w=copy(v);D.add_scaled!(w,D.C_action(v,N),1.0)
            D.accept!(basis,w)
        else
            push!(basis,v)
        end
    end
    (complete=true,reason="",basis=basis,singlet_rank=length(final),
     target_rank=length(basis),layers=records,wall_seconds=time()-t0,
     rss_bytes=Sys.maxrss(),partial_layer=nothing,partial_source_layer=nothing,
     layer_certificate=layer_certificate,
     completed_certificates=completed_certificates,
     diagnostic_entries=diagnostic ? diagnostic_entries : nothing)
end

end
