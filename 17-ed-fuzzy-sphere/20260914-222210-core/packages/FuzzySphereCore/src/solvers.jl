"""Converged physical eigenpairs; info states how window completeness was assessed."""
struct StateSet{T,I}
    E::Vector{Float64}
    V::Matrix{T}
    residuals::Vector{Float64}
    info::I
end
StateSet(E,V,residuals; info=(method=:unspecified,)) =
    StateSet(Float64.(E),Matrix(V),Float64.(residuals),info)

function _residuals(H,E,V)
    W = apply(H,V)
    absolute = [norm(view(W,:,i)-E[i]*view(V,:,i)) for i in eachindex(E)]
    relative = [absolute[i]/max(norm(view(W,:,i)),abs(E[i]),1) for i in eachindex(E)]
    relative,absolute
end

# Twice modified Gram-Schmidt: preserve new directions after restart/deflation.
function _append_orthogonal!(Q,W,k,X; threshold=1e-12)
    for j in axes(X,2)
        k == size(Q,2) && break
        copyto!(W,view(X,:,j))
        for _ in 1:2, i in 1:k
            axpy!(-dot(view(Q,:,i),W),view(Q,:,i),W)
        end
        scale = norm(W)
        scale <= threshold && continue
        k += 1
        @views Q[:,k] .= W ./ scale
    end
    k
end

"""Lowest Hermitian eigenstates using dense oracle or restarted block Rayleigh–Ritz.

The iterative route never constructs H. Several independent starting directions
allow degenerate eigenspaces to be represented. Residual convergence alone is
not a proof that no lower/missing direction exists; info records this distinction.
tol is a normalized residual tolerance; atol optionally also bounds the absolute
residual. For excitation energies on top of a large identity offset, center H
before solving and set atol to the physical energy error budget.
seed vectors are optional hints.
"""
function lowest_states(H; nev=6,tol=1e-9,atol=Inf,method=:auto,dense_threshold=256,
                       blocksize=max(nev+2,4),maxspace=max(8nev+24,64),
                       maxiter=500,seed=nothing,rng=MersenneTwister(42))
    n = size(H,1)
    size(H,2)==n || throw(DimensionMismatch("Hamiltonian must be square"))
    1<=nev<=n || throw(ArgumentError("nev must lie in 1:dimension"))
    tol>0 || throw(ArgumentError("tol must be positive"))
    atol>0 || throw(ArgumentError("atol must be positive"))
    method in (:auto,:dense,:iterative) || throw(ArgumentError("unknown solver method"))
    dense = method==:dense || (method==:auto && n<=dense_threshold)
    if dense
        M = apply(H,Matrix{eltype(H)}(I,n,n))
        defect = norm(M-M')/max(norm(M),1)
        defect <= 1e-10 || error("Hamiltonian is not Hermitian: defect=$defect")
        F = eigen(Hermitian(M))
        E,V = F.values[1:nev],F.vectors[:,1:nev]
        residuals,absolute = _residuals(H,E,V)
        all(isfinite,residuals) && maximum(residuals)<=tol && maximum(absolute)<=atol ||
            error("dense eigenpair residual exceeds tol=$tol or atol=$atol")
        return StateSet(E,V,residuals; info=(method=:dense,complete=nev==n,
            multiplicity_evidence=:full_dense,iterations=1,matvecs=n+nev,
            absolute_residuals=absolute))
    end
    T = promote_type(eltype(H),Float64)
    width = min(n,max(blocksize,nev+2))
    capacity = min(n,max(maxspace,2width))
    Q = zeros(T,n,capacity)
    AQ = similar(Q)
    scratch = zeros(T,n)
    k = 0
    if !isnothing(seed)
        seeds = seed isa StateSet ? seed.V : seed isa AbstractVector ? reshape(seed,:,1) : seed
        if T<:Real && eltype(seeds)<:Complex
            # Global phases carry no physical information for a real H.
            seeds=hcat(real.(seeds),imag.(seeds))
        end
        # Reserve unseeded directions: an exact excited-state hint must not
        # satisfy the stopping condition before the lower spectrum is explored.
        k = _append_orthogonal!(view(Q,:,1:nev),scratch,k,seeds)
    end
    k = _append_orthogonal!(Q,scratch,k,randn(rng,T,n,width))
    acted = 0
    matvecs = 0
    lastres = Inf
    for iteration in 1:maxiter
        for j in acted+1:k
            mul!(view(AQ,:,j),H,view(Q,:,j))
            matvecs += 1
        end
        acted = k
        q,aq = view(Q,:,1:k),view(AQ,:,1:k)
        F = eigen(Hermitian(q'*aq))
        b = min(width,k)
        Z = view(F.vectors,:,1:b)
        V = q*Z
        AV = aq*Z
        E = F.values[1:b]
        R = AV - V*Diagonal(E)
        relative = [norm(view(R,:,j))/max(norm(view(AV,:,j)),abs(E[j]),1) for j in 1:b]
        lastres = maximum(relative)
        if all(isfinite,relative) && lastres<=tol && maximum(norm(view(R,:,j)) for j in 1:b)<=atol
            values,vectors = E[1:nev],V[:,1:nev]
            residuals,absolute = _residuals(H,values,vectors)
            if all(isfinite,residuals) && maximum(residuals)<=tol && maximum(absolute)<=atol
                return StateSet(values,vectors,residuals; info=(method=:block_ritz,
                    complete=k==n && nev==n,
                    multiplicity_evidence=k==n ? :full_space : :block_residual_only,
                    iterations=iteration,matvecs=matvecs+nev,absolute_residuals=absolute))
            end
        end
        if k+b>capacity
            # Restart with the low Ritz block and its already computed images.
            Q[:,1:b] .= V
            AQ[:,1:b] .= AV
            k=acted=b
        end
        oldk=k
        k=_append_orthogonal!(Q,scratch,k,R)
        if k==oldk
            k=_append_orthogonal!(Q,scratch,k,randn(rng,T,n,width))
        end
    end
    error("block eigensolver did not converge after $maxiter iterations; residual=$lastres")
end

"""Grow only this sector until the energy cutoff and its boundary cluster have guards.

Reuse of prior eigenvectors is a warm start, not completeness certification.
cutoff is in raw Hamiltonian energy units; the model/experiment supplies any CFT scale.
"""
function spectral_window(H; cutoff,initial_nev=8,guard=2,cluster_tol=1e-8,
                         maxstates=size(H,1),tol=1e-9,kwargs...)
    n=size(H,1)
    requested=min(initial_nev,maxstates,n)
    seed=nothing
    while true
        s=lowest_states(H;nev=requested,tol,seed,kwargs...)
        stop=searchsortedlast(s.E,cutoff)
        while 0<stop<length(s.E) && abs(s.E[stop+1]-s.E[stop])<=cluster_tol
            stop+=1
        end
        if (length(s.E)-stop>=guard) || requested==n
            info=merge(s.info,(window_cutoff=Float64(cutoff),guard_states=length(s.E)-stop,
                solved_states=length(s.E),window_closed=true,
                absolute_residuals=s.info.absolute_residuals[1:stop]))
            return StateSet(s.E[1:stop],s.V[:,1:stop],s.residuals[1:stop];info)
        end
        requested==maxstates && error("energy window has insufficient guards at maxstates=$maxstates")
        seed=s
        requested=min(n,maxstates,max(requested+guard,2requested))
    end
end

"""One cache belongs to one fixed basis and affine family. Numerical arrays only.

It is deliberately task-owned. Share completed StateSets read-only between
contractions; prepare independent actions when solving parameter points in parallel.
"""
mutable struct SpectrumCache{F}
    family::F
    states::Dict{Any,Any}
end
SpectrumCache(family)=SpectrumCache(family,Dict{Any,Any}())
function cached_lowest!(cache::SpectrumCache,theta;nev=6,tol=1e-9,atol=Inf,kwargs...)
    old=get(cache.states,theta,nothing)
    if old!==nothing && length(old.E)>=nev && maximum(old.residuals[1:nev])<=tol &&
        maximum(old.info.absolute_residuals[1:nev])<=atol
        return old
    end
    s=lowest_states(at(cache.family,theta);nev,tol,atol,seed=old,kwargs...)
    cache.states[theta]=s
    s
end
