module GammaReducedAction
using LinearAlgebra
include("angular_coefficients.jl")
export BlockHamiltonian, build_action, action_storage

struct DensityBlock
    coefficient::Float64
    outward::Matrix{Float64}
    inward::Matrix{Float64}
    work::Vector{Float64}
end
struct PairBlock
    creation::Matrix{Float64}
    work::Vector{Float64}
end
"""Single-channel operator. Mutable scratch makes each instance non-reentrant.
Only reduced tensor blocks enter Hv; no full H, embedding, or basis context.
"""
struct BlockHamiltonian <: AbstractMatrix{Float64}
    N::Int
    pairs::Int
    L::Int
    R::Tuple{Int,Int}
    Ne::Int
    dim::Int
    density::Vector{DensityBlock}
    pair::Vector{PairBlock}
    shift::Float64
    g::Float64
    alias_work::Vector{Float64}
end
Base.size(H::BlockHamiltonian)=(H.dim,H.dim)
LinearAlgebra.issymmetric(::BlockHamiltonian)=true
LinearAlgebra.ishermitian(::BlockHamiltonian)=true

function build_action(N,p,L,dims,parent_dims,D,E;R=(0,0),Ne::Int,g)
    R in ((0,0),(1,0),(1,1)) || throw(ArgumentError("Unsupported SO5 row-length label"))
    Ne==2p+(R==(0,0) ? 0 : 2) || throw(ArgumentError("particle number incompatible with primitive seed and pair count"))
    d=get(dims,L,0);d>0 || throw(ArgumentError("empty target channel"))
    w=density_weights(N);density=DensityBlock[];pair=PairBlock[]
    for k in 0:N-1,J in sort!(collect(keys(dims)))
        abs(L-k)<=J<=L+k || continue
        left=E[(L,J,k)];right=E[(J,L,k)]
        size(left)==(d,dims[J]) && size(right)==(dims[J],d) || error("E dimensions")
        a=sum(phase(q)*cg(J,L-q,k,q,L,L)*cg(L,L,k,-q,J,L-q) for q in -k:k)
        push!(density,DensityBlock(w[k+1]*a,left,right,zeros(dims[J])))
    end
    if p>0
        ell=N-1
        for J in sort!(collect(keys(parent_dims)))
            abs(J-ell)<=L<=J+ell || continue
            block=D[(L,J,ell)]
            size(block)==(d,parent_dims[J]) || error("D dimensions")
            push!(pair,PairBlock(block,zeros(parent_dims[J])))
        end
    end
    BlockHamiltonian(N,p,L,R,Ne,d,density,pair,(2N-1)*Ne/N,Float64(g),zeros(d))
end

function LinearAlgebra.mul!(y::AbstractVector{Float64},H::BlockHamiltonian,
                            x::AbstractVector{Float64},alpha::Number=true,beta::Number=false)
    length(x)==length(y)==H.dim || throw(DimensionMismatch())
    xx=Base.mightalias(y,x) ? copyto!(H.alias_work,x) : x
    for i in eachindex(y,xx)
        y[i]=-alpha*H.shift*xx[i]+(iszero(beta) ? 0.0 : beta*y[i])
    end
    for c in H.density
        mul!(c.work,c.inward,xx)
        mul!(y,c.outward,c.work,alpha*c.coefficient,1.0)
    end
    for c in H.pair
        mul!(c.work,transpose(c.creation),xx)
        mul!(y,c.creation,c.work,alpha*2H.g,1.0)
    end
    y
end
Base.:*(H::BlockHamiltonian,x::AbstractVector{Float64})=mul!(zeros(H.dim),H,x)
function action_storage(H)
    factors=IdDict{Matrix{Float64},Nothing}()
    for c in H.density;factors[c.outward]=nothing;factors[c.inward]=nothing;end
    for c in H.pair;factors[c.creation]=nothing;end
    Dict("dimension"=>H.dim,"density_blocks"=>length(H.density),"pair_blocks"=>length(H.pair),
         "unique_factor_payload_bytes"=>sum(sizeof,keys(factors);init=0),
         "scratch_payload_bytes"=>sizeof(H.alias_work)+sum(c->sizeof(c.work),H.density;init=0)+sum(c->sizeof(c.work),H.pair;init=0),
         "action_summarysize_bytes"=>Base.summarysize(H),"stores_full_H"=>false,
         "stores_embedding_W"=>false,"original_space_lifts_per_Hv"=>0)
end
end
