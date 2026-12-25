module ReducedArpackSolver
using LinearAlgebra, Random, Arpack
using ..MinimalCFT: StateSet
export lowest_arpack

mutable struct CountedHermitian{T,A} <: AbstractMatrix{T}
    parent::A
    count::Int
    seconds::Float64
end
CountedHermitian(A)=CountedHermitian{eltype(A),typeof(A)}(A,0,0.0)
Base.size(A::CountedHermitian)=size(A.parent)
LinearAlgebra.issymmetric(A::CountedHermitian)=eltype(A)<:Real
LinearAlgebra.ishermitian(A::CountedHermitian)=true
function LinearAlgebra.mul!(y::AbstractVector,A::CountedHermitian,x::AbstractVector)
    t=time_ns()
    mul!(y,A.parent,x)
    A.seconds+=(time_ns()-t)*1e-9
    A.count+=1
    y
end
Base.:*(A::CountedHermitian,x::AbstractVector)=mul!(similar(x),A,x)

"""ARPACK smallest-real eigenpairs of an explicitly Hermitian operator.
External residuals and orthogonality are checked. This does not certify spectral
completeness. ncv and maxiter are ARPACK parameters, not block_ritz iterations.
"""
function lowest_arpack(H;nev,tol=1e-9,atol=2e-8,ncv=max(2nev+1,20),
                       maxiter=1200,rng=MersenneTwister(42))
    ishermitian(H) || error("ARPACK adapter requires a Hermitian operator")
    n=size(H,1)
    1<=nev<n-1 || error("ARPACK requires nev < dimension-1; use dense solve for tiny blocks")
    ncv=min(n,max(ncv,nev+2))
    A=CountedHermitian(H)
    v0=randn(rng,eltype(H),n);v0/=norm(v0)
    d,V,nconv,niter,nmult,_=Arpack.eigs(A;nev,ncv,which=:SR,tol,maxiter,v0)
    nconv==nev || error("ARPACK did not converge all requested states: $nconv/$nev")
    order=sortperm(real.(d)); E=real.(d[order]); V=V[:,order]
    solver_actions=A.count;solver_action_seconds=A.seconds
    absolute=Float64[];relative=Float64[]
    for j in 1:nev
        v=view(V,:,j);hv=H*v
        r=norm(hv-E[j]*v)
        push!(absolute,r);push!(relative,r/max(norm(hv),abs(E[j]),1))
    end
    all(isfinite,relative) && maximum(relative)<=tol && maximum(absolute)<=atol ||
        error("ARPACK external residual check failed")
    orth=norm(V'V-I)
    orth<=1e-8 || error("ARPACK orthogonality check failed: $orth")
    StateSet(E,V,relative;copy_vectors=false,info=(method=:arpack,complete=false,
        multiplicity_evidence=:residual_only,iterations=niter,matvecs=solver_actions+nev,
        solver_matvecs=solver_actions,arpack_nmult=nmult,nconv,ncv,
        absolute_residuals=absolute,orthogonality_error=orth,
        solver_action_seconds))
end
end
