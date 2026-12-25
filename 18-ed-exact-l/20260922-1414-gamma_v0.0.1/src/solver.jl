module GammaSolver
using LinearAlgebra, Random
include("../../review/gamma_matrixfree_trial/callback_arpack.jl")
export low_states

"""Ordinary real-symmetric ARPACK on a single-channel action.
nev is requested explicitly; no bootstrap range, presolve, or default sector bundle.
The convergence checks certify returned Ritz pairs, not degeneracy completeness.
"""
function low_states(H;nev::Int,tol=1e-11,ncv=min(size(H,1),max(20,2nev+1)),
                    maxiter=1000,seed=20260922,residual_tol=2e-8)
    n=size(H,1)
    1<=nev<=n || throw(ArgumentError("nev must lie between 1 and channel dimension"))
    if n==1
        x=[1.0];e=only(H*x)
        return (;values=[e],vectors=reshape(x,1,1),nconv=1,iterations=0,
                 matvecs=1,residuals=[0.0],orthogonality_error=0.0,
                 method="one-dimensional scalar action")
    end
    nev<n || throw(ArgumentError("ARPACK requires nev < dimension; full-spectrum requests unsupported"))
    r=CallbackARPACK.solve((y,x)->mul!(y,H,x),n,nev;
        ncv,tol,maxiter,v0=randn(MersenneTwister(seed),n))
    residuals=[norm(H*r.vectors[:,i]-r.values[i]*r.vectors[:,i]) for i in 1:nev]
    maximum(residuals)<=residual_tol || error("target-coordinate solver residual failed")
    ortho=norm(r.vectors'*r.vectors-I)
    ortho<=1e-8 || error("Ritz vectors are not orthonormal")
    (;r...,residuals,orthogonality_error=ortho,method="FuzzifiED ARPACK dependency, matrix-free callback")
end
end
