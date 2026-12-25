module MemoryKernels
using LinearAlgebra
export residual_norm, hermitian_defect, orthogonality_defect, symmetrize_with_correction!

# Scaled sum of squares avoids the overflow/underflow of sum(abs2, ...), while
# requiring only scalar state. The public kernels return Float64 diagnostics.
@inline function norm_update(scale::Float64,ssq::Float64,a::Real)
    z=Float64(a)
    isnan(z) && return NaN,NaN
    isnan(scale) && return scale,ssq
    isinf(z) && return Inf,1.0
    isinf(scale) && return scale,ssq
    iszero(z) && return scale,ssq
    if scale<z
        return z,1.0+ssq*(scale/z)^2
    end
    scale,ssq+(z/scale)^2
end
@inline norm_finish(scale,ssq)=iszero(scale) ? 0.0 : scale*sqrt(ssq)

"""Euclidean/Frobenius norm of y-c*x without materializing a residual array."""
function residual_norm(y::AbstractArray,x::AbstractArray,c::Number)
    axes(y)==axes(x) || throw(DimensionMismatch("residual arrays must have the same axes"))
    scale=0.0;ssq=1.0
    @inbounds for i in eachindex(y,x)
        scale,ssq=norm_update(scale,ssq,abs(y[i]-c*x[i]))
    end
    norm_finish(scale,ssq)
end

"""Frobenius norm of A-A' without creating a square difference matrix."""
function hermitian_defect(A::AbstractMatrix)
    axes(A,1)==axes(A,2) || throw(DimensionMismatch("Hermitian check requires square matching axes"))
    scale=0.0;ssq=1.0
    @inbounds for j in axes(A,2),i in axes(A,1)
        scale,ssq=norm_update(scale,ssq,abs(A[i,j]-conj(A[j,i])))
    end
    norm_finish(scale,ssq)
end

"""Frobenius norm of W'W-I, allocating only one column-space Gram matrix."""
function orthogonality_defect(W::AbstractMatrix)
    G=adjoint(W)*W
    @inbounds for j in axes(G,1);G[j,j]-=one(eltype(G));end
    norm(G)
end

"""Replace H by (H+H')/2 in place; return the Frobenius norm of the change.
The caller must validate the original Hermitian defect before calling this.
No matrix temporary is created. Both conjugate entries are written together.
"""
function symmetrize_with_correction!(H::AbstractMatrix)
    axes(H,1)==axes(H,2) || throw(DimensionMismatch("symmetrization requires square matching axes"))
    scale=0.0;ssq=1.0
    @inbounds for j in axes(H,2)
        old=H[j,j];value=real(old)
        scale,ssq=norm_update(scale,ssq,abs(value-old));H[j,j]=value
        for i in first(axes(H,1)):j-1
            a=H[i,j];b=H[j,i];value=(a+conj(b))/2
            scale,ssq=norm_update(scale,ssq,abs(value-a))
            scale,ssq=norm_update(scale,ssq,abs(conj(value)-b))
            H[i,j]=value;H[j,i]=conj(value)
        end
    end
    norm_finish(scale,ssq)
end
end
