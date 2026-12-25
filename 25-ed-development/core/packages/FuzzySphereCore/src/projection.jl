"""U_target' * operator * U_source without a dense projected matrix.
Isometries are read-only; action_workspace supplies independent scratch for each solve.
"""
struct IsometryAction{T,O,S,D} <: AbstractMatrix{T}
    operator::O
    source::S
    target::D
    source_work::Vector{T}
    target_work::Vector{T}
end
function IsometryAction(operator, source, target=source)
    size(operator)==(size(target,1),size(source,1)) ||
        throw(DimensionMismatch("operator and isometry ambient spaces"))
    T=promote_type(eltype(operator),eltype(source),eltype(target))
    IsometryAction{T,typeof(operator),typeof(source),typeof(target)}(
        operator,source,target,zeros(T,size(source,1)),zeros(T,size(target,1)))
end
Base.size(A::IsometryAction)=(size(A.target,2),size(A.source,2))
Base.size(A::IsometryAction,d::Int)=d<=2 ? size(A)[d] : 1
function LinearAlgebra.mul!(y::AbstractVector,A::IsometryAction,x::AbstractVector)
    T=promote_type(eltype(A),eltype(x))
    source=T==eltype(A) ? A.source_work : zeros(T,size(A.source,1))
    target=T==eltype(A) ? A.target_work : zeros(T,size(A.target,1))
    mul!(source,A.source,x)
    if eltype(A.operator)<:Real && T<:Complex
        target .= apply(A.operator,source)
    else
        mul!(target,A.operator,source)
    end
    mul!(y,adjoint(A.target),target)
    y
end
Base.:*(A::IsometryAction,x::AbstractVector)=mul!(zeros(promote_type(eltype(A),eltype(x)),size(A,1)),A,x)
# Batched action: one isometry GEMM per side for the whole RHS block instead
# of one GEMV per column. Block Krylov solvers call apply! with width-10+
# blocks; for a large isometry (memory-bandwidth-bound read) this is the
# difference between reading W once and reading it width times.
function apply!(Y::AbstractMatrix,A::IsometryAction,X::AbstractMatrix)
    FX = A.source * X
    FY = apply(A.operator, FX)
    mul!(Y, adjoint(A.target), FY)
    Y
end
action_workspace(A::IsometryAction)=IsometryAction(action_workspace(A.operator),A.source,A.target)
Base.adjoint(A::IsometryAction)=IsometryAction(adjoint(A.operator),A.target,A.source)
