module ExactLReducedAction

using LinearAlgebra
export ReducedAction, at_coupling, dense_matrix, action_metrics

"""
Cached SO(5)-reduced H(g)=Hd+g*Hp. It contains only the two small matrices;
mul! never lifts a vector into the compact or raw space. Matrices are shared
read-only with the caller and with at_coupling; no source sector is retained.
Independent output vectors permit concurrent calls on the same action.
"""
struct ReducedAction <: AbstractMatrix{Float64}
    density::Matrix{Float64}
    pair::Matrix{Float64}
    coupling::Float64
    function ReducedAction(hd::Matrix{Float64},hp::Matrix{Float64},g::Real)
        size(hd)==size(hp) && size(hd,1)==size(hd,2) || throw(DimensionMismatch("Hd/Hp must be equally sized square matrices"))
        all(isfinite,hd) && all(isfinite,hp) && isfinite(g) || throw(ArgumentError("nonfinite operator or coupling"))
        new(hd,hp,Float64(g))
    end
end
ReducedAction(hd::AbstractMatrix,hp::AbstractMatrix,g::Real)=ReducedAction(Matrix{Float64}(hd),Matrix{Float64}(hp),g)
# SO5SingletAdapter.ReducedOperator is intentionally accepted by its public fields.
ReducedAction(op,g::Real)=ReducedAction(op.density,op.pair,g)
Base.size(A::ReducedAction)=size(A.density)
Base.getindex(A::ReducedAction,i::Int,j::Int)=A.density[i,j]+A.coupling*A.pair[i,j]
LinearAlgebra.issymmetric(A::ReducedAction)=issymmetric(A.density)&&issymmetric(A.pair)
LinearAlgebra.ishermitian(A::ReducedAction)=issymmetric(A)
at_coupling(A::ReducedAction,g::Real)=ReducedAction(A.density,A.pair,g)
dense_matrix(A::ReducedAction)=A.density+A.coupling*A.pair

function LinearAlgebra.mul!(y::AbstractVector,A::ReducedAction,x::AbstractVector,
                            alpha::Number=true,beta::Number=false)
    length(x)==size(A,2) && length(y)==size(A,1) || throw(DimensionMismatch())
    xx=Base.mightalias(y,x) ? copy(x) : x
    # Preserve BLAS alpha/beta semantics, including beta=0 with uninitialised y.
    mul!(y,A.density,xx,alpha,beta)
    iszero(A.coupling) || mul!(y,A.pair,xx,alpha*A.coupling,true)
    y
end
function Base.:*(A::ReducedAction,x::AbstractVector)
    y=Vector{promote_type(Float64,eltype(x))}(undef,size(A,1));mul!(y,A,x)
end

"""Array sizes only; these are not process peak RSS measurements."""
action_metrics(A::ReducedAction)=Dict("dimension"=>size(A,1),
    "component_array_bytes"=>sizeof(A.density)+sizeof(A.pair),
    "action_summarysize_bytes"=>Base.summarysize(A),
    "retained_source_basis_bytes"=>0,"coupling"=>A.coupling)

end
