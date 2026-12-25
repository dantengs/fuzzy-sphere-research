module SingletCoordinates

using LinearAlgebra
export Context, Layer, PackedLower, build!, build_layer!, cg0, pair_matrix,
       tensor_matrix, lower_solve!, right_inverse_transpose!, release_coordinates!

include("angular_coefficients.jl")
include("vector_seed.jl")
cg0(a,m,b,n,c,z)=cg(a,m,b,n,c,z)

"""Row-packed Cholesky factor only: r(r+1)/2 real values, no full Gram or W.
For selected coupled vectors C, C'C = L L' and Q = C L^(-T).
Storage is quadratic in the independent rank; this is not a sparse CFP claim.
"""
mutable struct PackedLower
    rank::Int
    data::Vector{Float64}
end
PackedLower()=PackedLower(0,Float64[])
rowstart(i::Int)=i*(i-1)÷2
function lower_solve!(x::AbstractVector{Float64},F::PackedLower)
    length(x)==F.rank || throw(DimensionMismatch("packed triangular solve"))
    for i in 1:F.rank
        off=rowstart(i);s=x[i]
        for j in 1:i-1;s-=F.data[off+j]*x[j];end
        x[i]=s/F.data[off+i]
    end
    x
end
function append_row!(F,z,diagonal)
    length(z)==F.rank || throw(DimensionMismatch())
    append!(F.data,z);push!(F.data,diagonal);F.rank+=1;F
end
"""Overwrite B by B/L'. Each row solves L*x=B_row'; no inverse is formed."""
function right_inverse_transpose!(B::Matrix{Float64},F::PackedLower)
    size(B,2)==F.rank || throw(DimensionMismatch())
    for i in axes(B,1);lower_solve!(view(B,i,:),F);end
    B
end

struct Layer
    p::Int
    dims::Dict{Int,Int}
    D::Dict{NTuple{3,Int},Matrix{Float64}}
    E::Dict{NTuple{3,Int},Matrix{Float64}}
    selected::Dict{Int,Vector{NTuple{3,Int}}}
    factors::Dict{Int,PackedLower}
    metrics::Dict{String,Any}
end
mutable struct Context
    N::Int
    R::Tuple{Int,Int}
    seed_particles::Int
    allowed::Vector{Int}
    S::Dict{Tuple{Int,Int},Matrix{Float64}}
    T::Dict{Tuple{Int,Int},Matrix{Float64}}
    comm::Dict{NTuple{4,Int},Vector{Tuple{Int,Float64}}}
    transfer::Dict{NTuple{4,Int},Vector{Tuple{Int,Float64}}}
    layers::Vector{Layer}
end
pair_matrix(N,l,m)=[cg2(N-1,2a-N+1,N-1,2b-N+1,2l,2m) for a=0:N-1,b=0:N-1]
tensor_matrix(N,k,q)=orbital_tensor(N,k,q)
function Context(N::Int;R::Tuple{Int,Int}=(0,0))
    N in (2,4) || throw(ArgumentError("This backend is locally validated only for N=2,4; no large-N claim."))
    R in ((0,0),(1,0),(1,1)) || throw(ArgumentError("Only SO5 row-length singlet, vector and adjoint primitive seeds are implemented."))
    allowed=collect((N-1)%2:2:N-1)
    S=Dict((l,m)=>pair_matrix(N,l,m) for l in allowed for m=-l:l)
    T=Dict((k,q)=>tensor_matrix(N,k,q) for k=0:N-1 for q=-k:k)
    if R==(0,0)
        seed_particles=0
        seed=Layer(0,Dict(0=>1),Dict(),Dict((0,0,k)=>zeros(1,1) for k=0:N-1),Dict(),Dict(),Dict())
    else
        data=VectorSeed.seed_data(N;R);seed_particles=data.seed_particles
        seed=Layer(0,data.dims,data.D,data.E,Dict(),Dict(),Dict{String,Any}("seed_checks"=>data.checks))
    end
    Context(N,R,seed_particles,allowed,S,T,Dict(),Dict(),[seed])
end

# Normalized invariant p†=P†/sqrt(8). [p_a,p_b†]=delta_ab-E(S_b*S_a')/2.
function commcoeff(ctx,la,ma,lb,mb)
    get!(ctx.comm,(la,ma,lb,mb)) do
        q=mb-ma;t=ctx.S[(lb,mb)]*ctx.S[(la,ma)]'
        [(k,v) for k=abs(q):ctx.N-1 for v in (sum(ctx.T[(k,q)].*t),) if abs(v)>1e-13]
    end
end
function transfercoeff(ctx,k,q,lb,mb)
    get!(ctx.transfer,(k,q,lb,mb)) do
        ma=mb+q;t=ctx.T[(k,q)];s=ctx.S[(lb,mb)];u=t*s+s*t'
        [(la,v) for la in ctx.allowed if abs(ma)<=la for v in (sum(ctx.S[(la,ma)].*u),) if abs(v)>1e-13]
    end
end
function gram_entry(ctx,prev,L,c,d)
    Li,ai,la=c;Lj,aj,lb=d;value=0.0
    for ma=-la:la,mb=-lb:lb
        Mi=L-ma;Mj=L-mb
        abs(Mi)<=Li && abs(Mj)<=Lj || continue
        angular=cg0(Li,Mi,la,ma,L,L)*cg0(Lj,Mj,lb,mb,L,L)
        abs(angular)>1e-15 || continue
        x=(la==lb && ma==mb && Li==Lj && ai==aj) ? 1.0 : 0.0
        q=mb-ma
        for (k,t) in commcoeff(ctx,la,ma,lb,mb)
            e=get(prev.E,(Li,Lj,k),nothing);e===nothing && continue
            x-=0.5*t*cg0(Lj,Mj,k,q,Li,Mi)*e[ai,aj]
        end
        for K=max(abs(Li-lb),abs(Lj-la)):min(Li+lb,Lj+la)
            Mk=Mi-mb;abs(Mk)<=K || continue
            A=get(prev.D,(Li,K,lb),nothing);A===nothing && continue
            B=get(prev.D,(Lj,K,la),nothing);B===nothing && continue
            fac=cg0(K,Mk,lb,mb,Li,Mi)*cg0(K,Mk,la,ma,Lj,Mj)
            x+=fac*dot(view(A,ai,:),view(B,aj,:))
        end
        value+=angular*x
    end
    value
end

function select_independent(ctx,prev,L,candidates,tolerance)
    F=PackedLower();selected=NTuple{3,Int}[]
    minpivot=Inf;worst_negative=0.0;max_discarded=0.0;calls=0
    for c in candidates
        d=gram_entry(ctx,prev,L,c,c);calls+=1
        g=Float64[gram_entry(ctx,prev,L,s,c) for s in selected];calls+=length(selected)
        lower_solve!(g,F);res=d-dot(g,g);scale=max(1.0,abs(d))
        worst_negative=min(worst_negative,res)
        res >= -tolerance*scale || error("Negative Schur residual p=$(prev.p+1) L=$L: $res")
        0.1tolerance*scale <= abs(res) <= 10tolerance*scale &&
            error("Ambiguous coupled-channel rank p=$(prev.p+1) L=$L: Schur residual $res is near tolerance")
        if res>tolerance*scale
            append_row!(F,g,sqrt(res));push!(selected,c);minpivot=min(minpivot,res)
        else
            max_discarded=max(max_discarded,abs(res))
        end
    end
    F,selected,Dict{String,Any}("L"=>L,"candidates"=>length(candidates),"rank"=>F.rank,
        "packed_factor_values"=>length(F.data),"packed_factor_bytes"=>sizeof(F.data),
        "gram_entry_calls_selection"=>calls,"minimum_accepted_schur"=>isfinite(minpivot) ? minpivot : 0.0,
        "most_negative_schur"=>worst_negative,"max_discarded_schur_absolute"=>max_discarded,
        "rank_tolerance"=>tolerance,"full_gram_stored"=>false,"full_W_stored"=>false)
end

function onebody(ctx,prev,layer,Lo,Li,k)
    no=layer.dims[Lo];ni=layer.dims[Li]
    abs(Lo-Li)<=k<=Lo+Li || return zeros(no,ni)
    Mo=Lo;Mi=Li;q=Mo-Mi;angular=cg0(Li,Mi,k,q,Lo,Mo)
    abs(angular)>1e-14 || error("vanishing stretched CG")
    out=zeros(no,ni)
    for (col,(J,alpha,ell)) in enumerate(layer.selected[Li])
        for mu=-ell:ell
            m=Mi-mu;abs(m)<=J || continue
            coupling=cg0(J,m,ell,mu,Li,Mi);abs(coupling)>1e-15 || continue
            for (ell2,t) in transfercoeff(ctx,k,q,ell,mu)
                R=get(layer.D,(Lo,J,ell2),nothing);R===nothing && continue
                fac=coupling*t*cg0(J,m,ell2,mu+q,Lo,Mo)
                @views out[:,col] .+= fac.*R[:,alpha]
            end
            for J2=max(abs(J-k),abs(Lo-ell)):min(J+k,Lo+ell)
                m2=m+q;abs(m2)<=J2 || continue
                E=get(prev.E,(J2,J,k),nothing);E===nothing && continue
                R=get(layer.D,(Lo,J2,ell),nothing);R===nothing && continue
                fac=coupling*cg0(J,m,k,q,J2,m2)*cg0(J2,m2,ell,mu,Lo,Mo)
                abs(fac)>1e-15 || continue
                @views out[:,col] .+= fac.*(R*E[:,alpha])
            end
        end
    end
    right_inverse_transpose!(out,layer.factors[Li]);out ./= angular;out
end

"""Build a particle layer from invariant pairs without full Gram, W or H.
final_target restricts only the LAST particle layer and its density intermediates.
Do not extend a restricted final layer: its omitted E blocks are not a recurrence basis.
"""
function build_layer!(ctx;final_target=nothing,gram_tolerance=2e-10)
    isfinite(gram_tolerance) && gram_tolerance>0 || throw(ArgumentError("positive finite Gram tolerance required"))
    prev=last(ctx.layers);p=prev.p+1;started=time()
    get(prev.metrics,"restricted_final",false) && error("Cannot extend restricted final layer")
    2p+ctx.seed_particles<=4ctx.N || throw(ArgumentError("particle number exceeds orbital capacity"))
    channels=Dict{Int,Vector{NTuple{3,Int}}}()
    for J in sort!(collect(keys(prev.dims))),ell in ctx.allowed,L=abs(J-ell):J+ell
        final_target===nothing || abs(L-final_target)<=ctx.N-1 || continue
        for a in 1:prev.dims[J];push!(get!(()->NTuple{3,Int}[],channels,L),(J,a,ell));end
    end
    dims=Dict{Int,Int}();Ds=Dict{NTuple{3,Int},Matrix{Float64}}()
    selected=Dict{Int,Vector{NTuple{3,Int}}}();factors=Dict{Int,PackedLower}()
    records=Dict{String,Any}[]
    for L in sort!(collect(keys(channels)))
        F,cs,record=select_independent(ctx,prev,L,channels[L],gram_tolerance)
        push!(records,record);F.rank==0 && continue
        dims[L]=F.rank;selected[L]=cs;factors[L]=F
        # One candidate overlap vector at a time. No rank-by-candidates table.
        for c in channels[L]
            J,a,ell=c;g=Float64[gram_entry(ctx,prev,L,s,c) for s in cs]
            lower_solve!(g,F)
            block=get!(()->zeros(F.rank,prev.dims[J]),Ds,(L,J,ell))
            block[:,a]=g
        end
    end
    metrics=Dict{String,Any}("particle_pairs"=>p,"blocks"=>records,
        "restricted_final"=>final_target!==nothing,"SO5_row_lengths"=>collect(ctx.R),
        "physical_particles"=>2p+ctx.seed_particles,
        "scope"=>"Single SO5 irrep independent coupled coordinates; no discrete C selection")
    layer=Layer(p,dims,Ds,Dict(),selected,factors,metrics)
    for Lo in sort!(collect(keys(dims))),Li in sort!(collect(keys(dims))),k=abs(Lo-Li):min(ctx.N-1,Lo+Li)
        needed=final_target===nothing || Lo==final_target || Li==final_target || (Lo==Li && k==0)
        needed || continue
        layer.E[(Lo,Li,k)]=onebody(ctx,prev,layer,Lo,Li,k)
    end
    scalar_error=maximum((norm(layer.E[(L,L,0)]-((2p+ctx.seed_particles)/sqrt(ctx.N))*I) for (L,d) in dims);init=0.0)
    scalar_error<2e-8 || error("Number operator consistency failed at p=$p: $scalar_error")
    metrics["number_operator_error"]=scalar_error
    metrics["triangular_factor_payload_bytes"]=sum(sizeof(F.data) for F in values(factors);init=0)
    metrics["pair_RME_payload_bytes"]=sum(sizeof,values(Ds);init=0)
    metrics["onebody_RME_payload_bytes"]=sum(sizeof,values(layer.E);init=0)
    metrics["RME_payload_bytes"]=metrics["pair_RME_payload_bytes"]+metrics["onebody_RME_payload_bytes"]
    metrics["seconds"]=time()-started;metrics["layer_summarysize_bytes"]=Base.summarysize(layer)
    push!(ctx.layers,layer);layer
end
function build!(ctx,p;target_L=nothing,gram_tolerance=2e-10,retain_history=true)
    p>=last(ctx.layers).p || throw(ArgumentError("cannot unbuild a particle layer"))
    target_L===nothing || target_L>=0 || throw(ArgumentError("negative L"))
    while last(ctx.layers).p<p
        final=last(ctx.layers).p+1==p ? target_L : nothing
        prev=last(ctx.layers)
        build_layer!(ctx;final_target=final,gram_tolerance)
        if !retain_history
            # CAR at the next step uses only the newly built D/E.
            # dims/metrics remain available for the action and provenance.
            empty!(prev.D);empty!(prev.E);release_coordinates!(prev)
            release_coordinates!(last(ctx.layers))
        end
    end
    last(ctx.layers).metrics["coordinate_history_retained"]=retain_history
    last(ctx.layers)
end
"""After RMEs exist, recurrence/action no longer requires selected-channel factors."""
function release_coordinates!(layer::Layer)
    empty!(layer.selected);empty!(layer.factors);layer
end

end
