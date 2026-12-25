module LocalFactorActions
using LinearAlgebra
export LocalFactorAction, action_metrics

const FactorMatrix=Union{Matrix{Float64},Transpose{Float64,Matrix{Float64}}}
struct LocalContraction
    input::Int
    coefficient::Float64
    left::FactorMatrix
    right::FactorMatrix
    scratch::Matrix{Float64}
end
"""The original two-factor Hv on reduced cluster coordinates.
It owns only reduced factors, group ranges and scratch; no original sector,
global H matrix, global Casimir matrix or lift to the original space is stored.
One action instance owns mutable scratch and must not serve concurrent calls.
"""
struct LocalFactorAction <: AbstractMatrix{Float64}
    dim::Int
    ranges::Vector{UnitRange{Int}}
    shapes::Vector{Tuple{Int,Int}}
    owners::Vector{Vector{LocalContraction}}
    bins::Vector{Vector{Int}}
    parallel::Bool
    coupling::Float64
    component::Symbol
end
Base.size(A::LocalFactorAction)=(A.dim,A.dim)
LinearAlgebra.issymmetric(::LocalFactorAction)=true
LinearAlgebra.ishermitian(::LocalFactorAction)=true

function LocalFactorAction(b,g::Real;parallel=true,component=:hamiltonian)
    component in (:hamiltonian,:density,:pair) || throw(ArgumentError("unknown component"))
    ranges=[q.range for q in b.groups];shapes=[(q.dim24,q.dim13) for q in b.groups]
    owners=[LocalContraction[] for _ in b.groups]
    work=[Dict{Tuple{Int,Int},Matrix{Float64}}() for _ in b.groups]
    function add(t,weight,reverse=false)
        iszero(weight) && return
        oi,ii=reverse ? (t.in_group,t.out_group) : (t.out_group,t.in_group)
        left=reverse ? transpose(t.R24) : t.R24
        right=reverse ? transpose(t.R13) : t.R13
        size(left)==(shapes[oi][1],shapes[ii][1]) || throw(DimensionMismatch("R24 local dimensions"))
        size(right)==(shapes[oi][2],shapes[ii][2]) || throw(DimensionMismatch("R13 local dimensions"))
        scratch=get!(() -> zeros(size(left,1),size(right,2)),work[oi],(size(left,1),size(right,2)))
        push!(owners[oi],LocalContraction(ii,Float64(weight*t.coefficient),left,right,scratch))
    end
    den=component==:pair ? 0.0 : 1.0
    pair=component==:density ? 0.0 : component==:pair ? 1.0 : Float64(g)
    for t in b.hden_tasks;add(t,den);end
    for t in b.hpair_base_tasks;add(t,pair);end
    for t in b.transfer_forward_tasks;add(t,pair);add(t,pair,true);end
    costs=[sum(2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+
               2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts;init=0.0) for ts in owners]
    bins=[Int[] for _ in 1:max(1,min(Threads.nthreads(),length(owners)))];loads=zeros(length(bins))
    for gi in sortperm(costs;rev=true);j=argmin(loads);push!(bins[j],gi);loads[j]+=costs[gi];end
    sum(length,ranges;init=0)==b.dim || error("local group dimension mismatch")
    LocalFactorAction(b.dim,ranges,shapes,owners,bins,parallel,Float64(g),component)
end

function contract_owner!(y,A,x,gi,alpha,beta)
    Y=reshape(view(y,A.ranges[gi]),A.shapes[gi])
    if iszero(beta);fill!(Y,0.0);else;Y .*= beta;end
    for t in A.owners[gi]
        X=reshape(view(x,A.ranges[t.input]),A.shapes[t.input])
        mul!(t.scratch,t.left,X)
        mul!(Y,t.scratch,transpose(t.right),alpha*t.coefficient,1.0)
    end
    nothing
end
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::LocalFactorAction,x::AbstractVector{Float64},
                            alpha::Number=true,beta::Number=false)
    length(x)==length(y)==A.dim || throw(DimensionMismatch())
    xx=Base.mightalias(y,x) ? copy(x) : x
    if A.parallel && Threads.nthreads()>1
        Threads.@threads :dynamic for bin in eachindex(A.bins)
            for gi in A.bins[bin];contract_owner!(y,A,xx,gi,alpha,beta);end
        end
    else
        for gi in eachindex(A.owners);contract_owner!(y,A,xx,gi,alpha,beta);end
    end
    y
end
Base.:*(A::LocalFactorAction,x::AbstractVector{Float64})=mul!(zeros(A.dim),A,x)
function action_metrics(A::LocalFactorAction)
    factors=IdDict{Matrix{Float64},Nothing}();scratch=IdDict{Matrix{Float64},Nothing}()
    for ts in A.owners,t in ts
        factors[t.left isa Matrix ? t.left : parent(t.left)]=nothing
        factors[t.right isa Matrix ? t.right : parent(t.right)]=nothing
        scratch[t.scratch]=nothing
    end
    Dict("dimension"=>A.dim,"groups"=>length(A.ranges),"contractions"=>sum(length,A.owners;init=0),
         "unique_factor_payload_bytes"=>sum(sizeof,keys(factors);init=0),
         "scratch_payload_bytes"=>sum(sizeof,keys(scratch);init=0),
         "action_summarysize_bytes"=>Base.summarysize(A),"retains_original_sector"=>false,
         "original_space_lifts_per_Hv"=>0,"stores_dense_H"=>false)
end
end
