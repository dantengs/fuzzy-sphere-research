module FactorRootActions
using LinearAlgebra,Serialization
export RootFactors, FactorRootAction, load_root_factors, action_metrics
const FactorMatrix=Union{Matrix{Float64},Transpose{Float64,Matrix{Float64}}}

struct RootGroup
    rows::Int
    cols::Int
    range::UnitRange{Int}
end
struct RootEdge
    source::Int
    target::Int
    coefficient::Float64
    A::Matrix{Float64}
    B::Matrix{Float64}
end
struct RootFactors
    N::Int
    L::Int
    representation::Symbol
    source::Vector{RootGroup}
    target::Vector{RootGroup}
    edges::Vector{RootEdge}
    source_dimension::Int
    target_dimension::Int
end

function checked_groups(groups)
    result=RootGroup[];cursor=0
    for g in groups
        g.offset==cursor || error("noncontiguous or reordered group offsets")
        g.dimension==g.dim13*g.dim24 || error("group dimension inconsistent with vec convention")
        push!(result,RootGroup(g.dim24,g.dim13,cursor+1:cursor+g.dimension));cursor+=g.dimension
    end
    result,cursor
end
function RootFactors(p)
    p.metadata.schema_version==1 || error("unsupported factor schema")
    p.metadata.coordinate_order=="vec: cluster24 fastest" || error("unknown coordinate order")
    p.metadata.factors_untrimmed && !p.metadata.C_X_applied || error("expected untrimmed raw-group factors")
    source,ns=checked_groups(p.source);target,nt=checked_groups(p.target)
    edges=RootEdge[]
    for e in p.edges
        1<=e.source<=length(source) && 1<=e.target<=length(target) || error("edge group index out of bounds")
        s=p.source[e.source];t=p.target[e.target]
        ka=(t.k13,s.k13,t.power13,e.kinds[1],e.kinds[2])
        kb=(t.k24,s.k24,t.power24,e.kinds[3],e.kinds[4])
        A=p.cache[ka];B=p.cache[kb]
        size(A)==(t.dim13,s.dim13) && size(B)==(t.dim24,s.dim24) || throw(DimensionMismatch("cached factor shape"))
        all(isfinite,A) && all(isfinite,B) && isfinite(e.coefficient) || error("nonfinite factor")
        # Keep every saved edge, including tiny entries and exact-zero factors.
        push!(edges,RootEdge(e.source,e.target,e.coefficient,A,B))
    end
    RootFactors(p.N,p.L,p.representation,source,target,edges,ns,nt)
end
load_root_factors(path)=RootFactors(deserialize(path))

struct RootContraction
    input::Int
    coefficient::Float64
    left::FactorMatrix
    right::FactorMatrix
    scratch::Matrix{Float64}
end
"""Direct F or F† on raw local group coordinates, with cluster24 fastest.
F uses B*X*A'; F† uses B'*Y*A. Owners have disjoint output ranges and own
scratch, so owner-parallel reduction has no cross-thread scatter races.
One instance must not be invoked concurrently; create a separate workspace.
"""
struct FactorRootAction <: AbstractMatrix{Float64}
    factors::RootFactors
    reversed::Bool
    input_groups::Vector{RootGroup}
    output_groups::Vector{RootGroup}
    owners::Vector{Vector{RootContraction}}
    bins::Vector{Vector{Int}}
    parallel::Bool
end
function FactorRootAction(f::RootFactors;reversed=false,parallel=true)
    input=reversed ? f.target : f.source;output=reversed ? f.source : f.target
    owners=[RootContraction[] for _ in output]
    scratch=[Dict{Tuple{Int,Int},Matrix{Float64}}() for _ in output]
    for e in f.edges
        oi,ii=reversed ? (e.source,e.target) : (e.target,e.source)
        left=reversed ? transpose(e.B) : e.B
        right=reversed ? transpose(e.A) : e.A
        work=get!(() -> zeros(size(left,1),size(right,2)),scratch[oi],(size(left,1),size(right,2)))
        push!(owners[oi],RootContraction(ii,e.coefficient,left,right,work))
    end
    costs=[sum(2.0*size(t.left,1)*size(t.left,2)*size(t.right,2)+
               2.0*size(t.left,1)*size(t.right,2)*size(t.right,1) for t in ts;init=0.0) for ts in owners]
    bins=[Int[] for _ in 1:max(1,min(Threads.nthreads(),length(output)))];loads=zeros(length(bins))
    for oi in sortperm(costs;rev=true);bin=argmin(loads);push!(bins[bin],oi);loads[bin]+=costs[oi];end
    FactorRootAction(f,reversed,input,output,owners,bins,parallel)
end
Base.size(A::FactorRootAction)=A.reversed ? (A.factors.source_dimension,A.factors.target_dimension) : (A.factors.target_dimension,A.factors.source_dimension)
Base.adjoint(A::FactorRootAction)=FactorRootAction(A.factors;reversed=!A.reversed,parallel=A.parallel)
function contract_owner!(y,A,x,oi,alpha,beta)
    o=A.output_groups[oi];Y=reshape(view(y,o.range),o.rows,o.cols)
    iszero(beta) ? fill!(Y,0.0) : (Y .*= beta)
    for t in A.owners[oi]
        g=A.input_groups[t.input];X=reshape(view(x,g.range),g.rows,g.cols)
        mul!(t.scratch,t.left,X)
        mul!(Y,t.scratch,transpose(t.right),alpha*t.coefficient,1.0)
    end
    nothing
end
function LinearAlgebra.mul!(y::AbstractVector{Float64},A::FactorRootAction,x::AbstractVector{Float64},alpha::Number=true,beta::Number=false)
    length(x)==size(A,2) && length(y)==size(A,1) || throw(DimensionMismatch())
    xx=Base.mightalias(y,x) ? copy(x) : x
    if A.parallel && Threads.nthreads()>1
        Threads.@threads :dynamic for bin in eachindex(A.bins)
            for oi in A.bins[bin];contract_owner!(y,A,xx,oi,alpha,beta);end
        end
    else
        for oi in eachindex(A.owners);contract_owner!(y,A,xx,oi,alpha,beta);end
    end
    y
end
Base.:*(A::FactorRootAction,x::AbstractVector{Float64})=mul!(zeros(size(A,1)),A,x)
function action_metrics(A::FactorRootAction)
    factors=IdDict{Matrix{Float64},Nothing}();work=IdDict{Matrix{Float64},Nothing}()
    for e in A.factors.edges;factors[e.A]=nothing;factors[e.B]=nothing;end
    for terms in A.owners,t in terms;work[t.scratch]=nothing;end
    Dict("input_dimension"=>size(A,2),"output_dimension"=>size(A,1),
        "caller_input_payload_bytes"=>8size(A,2),"caller_output_payload_bytes"=>8size(A,1),
        "owned_input_workspace_bytes"=>0,"owned_output_workspace_bytes"=>0,
        "scratch_payload_bytes"=>sum(sizeof,keys(work);init=0),
        "shared_unique_factor_payload_bytes"=>sum(sizeof,keys(factors);init=0),
        "action_summarysize_bytes"=>Base.summarysize(A),"edges_kept"=>length(A.factors.edges),
        "output_owners"=>length(A.output_groups),"parallel_bins"=>length(A.bins),
        "adjoint"=>A.reversed,"Kronecker_matrix_constructed"=>false,"global_dense_matrix_constructed"=>false)
end
end
