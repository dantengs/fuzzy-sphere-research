module SO5ParentFock

using LinearAlgebra
include("direct.jl")
using .SO5DirectFock
const D=SO5DirectFock
export build_parent_target

const Multiplet=Dict{Int,D.VectorF}

struct BudgetStop <: Exception
    detail::String
end
Base.showerror(io::IO,e::BudgetStop)=print(io,e.detail)

function reachable_angular_momenta(N,L,allowed)
    reachable=Vector{Set{Int}}(undef,N)
    reachable[N]=Set([L])
    for p in N-1:-1:1
        reachable[p]=Set(J for J in 0:p*(N-1)
                         if any(K in reachable[p+1] for ell in allowed
                                for K in abs(J-ell):J+ell))
    end
    reachable
end

# One candidate at a time. The cap also limits transient output support,
# before the child is submitted to the incremental rank test.
function couple_bounded(A,la,B,lb,L,deadline,max_candidate_entries)
    out=Multiplet(); entries=0; products=0
    for M in -L:L
        v=D.VectorF()
        for ma in -la:la
            mb=M-ma
            abs(mb)>lb && continue
            z=D.cg(2la,2ma,2lb,2mb,2L,2M)
            abs(z)<1e-14 && continue
            for (a,x) in A[ma],(b,y) in B[mb]
                s,sign=D.wedge(a,b)
                sign==0 || (v[s]=get(v,s,0.0)+sign*z*x*y)
                products+=1
                if products%4096==0
                    time()>deadline && throw(BudgetStop("time budget during candidate coupling"))
                    entries+length(v)>max_candidate_entries &&
                        throw(BudgetStop("candidate Fock-entry budget during coupling"))
                end
            end
        end
        D.prune!(v)
        out[M]=v
        entries+=length(v)
        entries>max_candidate_entries && throw(BudgetStop("candidate Fock-entry budget"))
    end
    out,products
end

function accept_multiplet!(basis::Vector{Multiplet},candidate::Multiplet,L;tol=1e-9)
    v=candidate
    n=D.norm_sparse(v[L])
    n<tol && return false,0
    for M in -L:L
        v[M]=Dict(s=>x/n for (s,x) in v[M])
    end
    dot_products=0
    for _ in 1:2, b in basis
        z=D.dot_sparse(b[L],v[L])
        dot_products+=1
        abs(z)<1e-15 && continue
        for M in -L:L
            D.add_scaled!(v[M],b[M],-z)
        end
    end
    n=D.norm_sparse(v[L])
    n<tol && return false,dot_products
    for M in -L:L
        v[M]=Dict(s=>x/n for (s,x) in v[M])
    end
    push!(basis,v)
    true,dot_products
end

live_entries(layer)=sum(length(v) for block in values(layer) for multiplet in block
                        for v in values(multiplet);init=0)

function multiplet_covariance_spot_error(layer)
    error=0.0
    for (L,block) in layer
        isempty(block) && continue
        selected=unique((1,min(2,length(block)),length(block)))
        ms=unique((-L,0,L))
        for i in selected,j in selected,M in ms
            expected=i==j ? 1.0 : 0.0
            error=max(error,abs(D.dot_sparse(block[i][M],block[j][M])-expected))
        end
    end
    error
end

"""Deterministic independent-parent recursion with explicit local resource caps.

No final rank is used as an early stop. A complete result requires exhausting
every allowed child channel at every layer. On a budget stop, only completed
layers are returned and `complete=false`.
"""
function build_parent_target(N::Int;L=2,Cplus=true,max_seconds=60.0,
                             max_live_entries=1_000_000,
                             max_candidate_entries=150_000,
                             max_candidates_per_layer=50_000)
    N in (2,4,6) || throw(ArgumentError("bounded parent prototype supports N=2,4,6"))
    t0=time();deadline=t0+max_seconds
    allowed=collect((N-1)%2:2:N-1)
    reachable=reachable_angular_momenta(N,L,allowed)
    pairs=Dict(ell=>D.pair_multiplet(N,ell) for ell in allowed)
    layer=Dict{Int,Vector{Multiplet}}()
    for ell in allowed
        ell in reachable[1] || continue
        norm0=D.norm_sparse(pairs[ell][ell])
        normalized=Multiplet(M=>Dict(s=>x/norm0 for (s,x) in component)
                             for (M,component) in pairs[ell])
        push!(get!(() -> Multiplet[],layer,ell),normalized)
    end
    records=NamedTuple[]
    function record(p,candidates,nonzero,accepted,products,dot_products,seconds;
                    status="complete")
        entries=live_entries(layer)
        support=Set{D.State}()
        maxsupport=0;maxgram=0
        for block in values(layer), multiplet in block, v in values(multiplet)
            union!(support,keys(v));maxsupport=max(maxsupport,length(v))
        end
        for block in values(layer);maxgram=max(maxgram,length(block));end
        ranks=Dict(J=>length(block) for (J,block) in layer)
        char_start=time()
        expected=status=="complete" ?
            Dict(J=>d for (J,d) in D.character_singlet_multiplicities(N,2p)
                 if J in reachable[p]) : Dict{Int,Int}()
        character_seconds=time()-char_start
        status=="complete" && ranks!=expected &&
            error("independent character mismatch at p=$p: parent=$ranks expected=$expected")
        covariance_error=multiplet_covariance_spot_error(layer)
        status=="complete" && covariance_error>2e-8 &&
            error("multiplet covariance/orthogonality failure at p=$p: $covariance_error")
        (layer=p,status=status,candidates=candidates,nonzero=nonzero,
         accepted=accepted,products=products,angular_blocks=length(layer),
         ranks_by_L=ranks,character_verified=status=="complete",
         character_seconds=character_seconds,
         live_fock_entries=entries,unique_fock_support=length(support),
         maximum_component_support=maxsupport,maximum_local_gram_order=maxgram,
         multiplet_covariance_spot_error=covariance_error,
         gram_matrix_allocated=false,orthogonalization_inner_products=dot_products,
         seconds=seconds,rss_bytes=Sys.maxrss())
    end
    push!(records,record(1,length(layer),length(layer),length(layer),0,0,time()-t0))
    stopped=nothing
    for p in 2:N
        previous=layer
        layer=Dict{Int,Vector{Multiplet}}()
        candidates=0;nonzero=0;accepted=0;products=0;dot_products=0;tp=time()
        try
            for J in sort!(collect(keys(previous))), parent in previous[J],
                ell in allowed, K in abs(J-ell):J+ell
                K in reachable[p] || continue
                time()>deadline && throw(BudgetStop("time budget before candidate"))
                candidates+=1
                candidates>max_candidates_per_layer &&
                    throw(BudgetStop("candidate count budget at layer $p"))
                child,np=couple_bounded(parent,J,pairs[ell],ell,K,deadline,max_candidate_entries)
                products+=np
                D.norm_sparse(child[K])>1e-10 || continue
                nonzero+=1
                block=get!(() -> Multiplet[],layer,K)
                kept,ndot=accept_multiplet!(block,child,K)
                dot_products+=ndot
                if kept
                    accepted+=1
                    live_entries(layer)>max_live_entries &&
                        throw(BudgetStop("live Fock-entry budget at layer $p"))
                end
            end
        catch err
            err isa BudgetStop || rethrow()
            stopped=err.detail
        end
        push!(records,record(p,candidates,nonzero,accepted,products,dot_products,time()-tp;
                             status=stopped===nothing ? "complete" : "budget_stop"))
        stopped===nothing || break
    end
    if stopped!==nothing
        return (complete=false,reason=stopped,basis=D.VectorF[],
                singlet_rank=0,target_rank=0,layers=records,
                wall_seconds=time()-t0,rss_bytes=Sys.maxrss())
    end
    final=get(layer,L,Multiplet[])
    basis=D.VectorF[]
    for multiplet in final
        v=multiplet[L]
        if Cplus
            w=copy(v);D.add_scaled!(w,D.C_action(v,N),1.0)
            D.accept!(basis,w)
        else
            push!(basis,v)
        end
    end
    (complete=true,reason="",basis=basis,singlet_rank=length(final),
     target_rank=length(basis),layers=records,wall_seconds=time()-t0,
     rss_bytes=Sys.maxrss())
end

end
