module JointDirect
using LinearAlgebra, Serialization, TOML
include(joinpath(@__DIR__,"../../packages/FuzzySphereCore/src/angular_momentum.jl"))
using .AngularMomentum: cg,phase
export Context, Layer, build_layer!, build!, cg0, tensor_matrix, pair_matrix
cg0(a,m,b,n,c,z)=cg(2a,2m,2b,2n,2c,2z)

"""Orthonormal singlet multiplets, with CG (not sqrt(2L+1)) reduced matrices.
D[(Lout,Lin,ell)] creates one normalized invariant pair from layer p-1.
E[(Lout,Lin,k)] is the flavour-summed orbital one-body tensor at layer p.
channels[L] consists of (parent L, parent multiplicity index, pair ell).
W[L] maps orthonormal multiplet coefficients to coupled candidate coefficients.
No occupation/Fock vectors occur in construction or Gram evaluation.
"""
struct Layer
    p::Int
    dims::Dict{Int,Int}
    D::Dict{NTuple{3,Int},Matrix{Float64}}
    E::Dict{NTuple{3,Int},Matrix{Float64}}
    W::Dict{Int,Matrix{Float64}}
    channels::Dict{Int,Vector{NTuple{3,Int}}}
    metrics::Dict{String,Any}
end
mutable struct Context
    N::Int
    allowed::Vector{Int}
    S::Dict{Tuple{Int,Int},Matrix{Float64}}
    T::Dict{Tuple{Int,Int},Matrix{Float64}}
    comm::Dict{NTuple{4,Int},Vector{Tuple{Int,Float64}}}
    transfer::Dict{NTuple{4,Int},Vector{Tuple{Int,Float64}}}
    layers::Vector{Layer}
end
function pair_matrix(N,l,m)
    [cg(N-1,2a-N+1,N-1,2b-N+1,2l,2m) for a=0:N-1,b=0:N-1]
end
function tensor_matrix(N,k,q)
    [phase(N-1-b)*cg(N-1,2a-N+1,N-1,-(2b-N+1),2k,2q) for a=0:N-1,b=0:N-1]
end
function Context(N)
    allowed=collect((N-1)%2:2:N-1)
    S=Dict((l,m)=>pair_matrix(N,l,m) for l in allowed for m=-l:l)
    T=Dict((k,q)=>tensor_matrix(N,k,q) for k=0:N-1 for q=-k:k)
    vac=Layer(0,Dict(0=>1),Dict(),Dict((0,0,k)=>zeros(1,1) for k=0:N-1),Dict(),Dict(),Dict())
    Context(N,allowed,S,T,Dict(),Dict(),[vac])
end

# [p_a,p_b^dagger] = delta_ab - 1/2 E(S_b S_a^T).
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
    Li,ai,la=c;Lj,aj,lb=d
    value=0.0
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
        # The other contraction is <p_b parent_i | p_a parent_j>.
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

function onebody(ctx,prev,layer,Lo,Li,k)
    no=layer.dims[Lo];ni=layer.dims[Li]
    abs(Lo-Li)<=k<=Lo+Li || return zeros(no,ni)
    # Stretched outgoing component always has a nonzero CG in this triangle.
    Mo=Lo;Mi=Li;q=Mo-Mi;angular=cg0(Li,Mi,k,q,Lo,Mo)
    abs(angular)>1e-14 || error("vanishing stretched CG")
    cands=layer.channels[Li];out=zeros(no,length(cands))
    for (col,(J,alpha,ell)) in enumerate(cands)
        for mu=-ell:ell
            m=Mi-mu;abs(m)<=J || continue
            coupling=cg0(J,m,ell,mu,Li,Mi);abs(coupling)>1e-15 || continue
            # One-body action on the newly attached pair.
            for (ell2,t) in transfercoeff(ctx,k,q,ell,mu)
                R=get(layer.D,(Lo,J,ell2),nothing);R===nothing && continue
                fac=coupling*t*cg0(J,m,ell2,mu+q,Lo,Mo)
                @views out[:,col] .+= fac.*R[:,alpha]
            end
            # One-body action on the already orthonormal parent.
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
    out*layer.W[Li]/angular
end

function build_layer!(ctx; final_L=nothing, gram_tolerance=2e-10, parallel=true)
    prev=last(ctx.layers);p=prev.p+1;tstart=time()
    # No final-L pruning on intermediate layers: all angular parents are needed.
    channels=Dict{Int,Vector{NTuple{3,Int}}}()
    for J in sort!(collect(keys(prev.dims))),ell in ctx.allowed,L=abs(J-ell):J+ell
        final_L===nothing || L==final_L || continue
        for a=1:prev.dims[J];push!(get!(()->NTuple{3,Int}[],channels,L),(J,a,ell));end
    end
    dims=Dict{Int,Int}();Ds=Dict{NTuple{3,Int},Matrix{Float64}}();Ws=Dict{Int,Matrix{Float64}}()
    metrics=Dict{String,Any}("particle_pairs"=>p,"blocks"=>Any[])
    for L in sort!(collect(keys(channels)))
        cs=channels[L];n=length(cs);G=zeros(n,n);tg=time()
        # Cache small orbital products before threaded read-only Gram assembly.
        for a in ctx.allowed,ma=-a:a,b in ctx.allowed,mb=-b:b;commcoeff(ctx,a,ma,b,mb);end
        if parallel && Threads.nthreads()>1
            Threads.@threads for j=1:n
                for i=1:j;G[i,j]=gram_entry(ctx,prev,L,cs[i],cs[j]);G[j,i]=G[i,j];end
            end
        else
            for j=1:n,i=1:j;G[i,j]=gram_entry(ctx,prev,L,cs[i],cs[j]);G[j,i]=G[i,j];end
        end
        eg=eigen(Symmetric(G));scale=max(1.0,maximum(abs,eg.values));tol=gram_tolerance*scale
        minimum(eg.values)>=-tol || error("negative Gram at p=$p L=$L: $(minimum(eg.values))")
        keep=findall(>(tol),eg.values);r=length(keep)
        push!(metrics["blocks"],Dict("L"=>L,"candidates"=>n,"rank"=>r,"minimum_eigenvalue"=>minimum(eg.values),"rank_threshold"=>tol,"seconds"=>time()-tg))
        r==0 && continue
        W=eg.vectors[:,keep]*Diagonal(1 ./sqrt.(eg.values[keep]));D=W'*G
        dims[L]=r;Ws[L]=W
        for (j,(J,a,ell)) in enumerate(cs)
            block=get!(()->zeros(r,prev.dims[J]),Ds,(L,J,ell));block[:,a]=D[:,j]
        end
        err=norm(W'*G*W-I);err<2e-8 || error("orthogonality loss $err")
    end
    filter!(kv->haskey(dims,kv.first),channels)
    layer=Layer(p,dims,Ds,Dict(),Ws,channels,metrics)
    for Lo in sort!(collect(keys(dims))),Li in sort!(collect(keys(dims))),k=abs(Lo-Li):min(ctx.N-1,Lo+Li)
        layer.E[(Lo,Li,k)]=onebody(ctx,prev,layer,Lo,Li,k)
    end
    scalar_error=maximum((norm(get(layer.E,(L,L,0),zeros(d,d))-(2p/sqrt(ctx.N))*I) for (L,d) in dims);init=0.0)
    scalar_error<2e-8 || error("number operator consistency failed: $scalar_error")
    metrics["number_operator_error"]=scalar_error;metrics["seconds"]=time()-tstart;metrics["bytes"]=Base.summarysize(layer)
    push!(ctx.layers,layer)
    println("N=$(ctx.N) p=$p dims=$(sort!(collect(dims))) seconds=",metrics["seconds"]);flush(stdout)
    layer
end
function build!(ctx,p;kwargs...)
    while last(ctx.layers).p<p;build_layer!(ctx;kwargs...);end
    last(ctx.layers)
end
end
