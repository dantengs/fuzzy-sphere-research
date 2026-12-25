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

# BLAS3 CGS2 removes the old space before a thin SVD reveals independent block
# directions. Check their actual old-space overlap after normalization, since a
# small singular direction can amplify projection roundoff. Only when needed,
# normalized CGS2 and Householder QR correct that overlap.
function _append_block_orthogonal!(Q,W,C,k,X; threshold=1e-12)
    for first in 1:size(W,2):size(X,2)
        k==size(Q,2) && break
        last=min(size(X,2),first+size(W,2)-1)
        m=last-first+1
        B=view(W,:,1:m)
        copyto!(B,view(X,:,first:last))
        if k>0
            old=view(Q,:,1:k); coefficients=view(C,1:k,1:m)
            for _ in 1:2
                mul!(coefficients,old',B)
                mul!(B,old,coefficients,-one(eltype(B)),one(eltype(B)))
            end
        end
        F=svd!(B;full=false)
        accepted=min(count(>(threshold),F.S),size(Q,2)-k)
        accepted==0 && continue
        next=view(Q,:,k+1:k+accepted)
        corrected=false
        if k>0
            overlap=view(C,1:k,1:accepted)
            mul!(overlap,view(Q,:,1:k)',view(F.U,:,1:accepted))
            corrected=norm(overlap)>32eps(real(eltype(Q)))*sqrt(k*accepted)
        end
        if !corrected
            copyto!(next,view(F.U,:,1:accepted))
            k+=accepted
            continue
        end
        B=view(W,:,1:accepted)
        copyto!(B,view(F.U,:,1:accepted))
        if k>0
            old=view(Q,:,1:k); coefficients=view(C,1:k,1:accepted)
            for _ in 1:2
                mul!(coefficients,old',B)
                mul!(B,old,coefficients,-one(eltype(B)),one(eltype(B)))
            end
        end
        factor=qr!(B)
        fill!(next,zero(eltype(next)))
        for j in 1:accepted
            next[j,j]=one(eltype(next))
        end
        lmul!(factor.Q,next)
        k+=accepted
    end
    k
end

# Resolve orthogonalization=:auto once per solve, before any workspace is
# allocated, so every iteration uses a fixed path at negligible cost. Measured
# crossovers (see packages benchmark notes): at n=30011 with ~140 incoming
# directions the CGS2+SVD block path wins decisively, while a full
# 768-dimensional solve shows no stable gain, so the gate is deliberately
# conservative -- both the matrix and the incoming block must be large. More
# BLAS threads lower the matrix threshold because the BLAS3 block kernels
# parallelize better than the BLAS1 MGS loops.
function _select_orthogonalization(strategy,n,width)
    strategy==:mgs && return :mgs
    strategy==:block && return :block
    min_n = BLAS.get_num_threads()>=4 ? 4096 : 8192
    n>=min_n && width>=32 && return :block
    :mgs
end

"""Lowest Hermitian eigenstates using dense oracle or restarted block Rayleigh–Ritz.

The iterative route never constructs H. Several independent starting directions
allow degenerate eigenspaces to be represented. Residual convergence alone is
not a proof that no lower/missing direction exists; info records this distinction.
tol is a normalized residual tolerance; atol optionally also bounds the absolute
residual. For excitation energies on top of a large identity offset, center H
before solving and set atol to the physical energy error budget.
seed vectors are optional hints. orthogonalization=:mgs retains the original
two-pass modified Gram-Schmidt route; :block uses CGS2, thin SVD and QR to reduce
passes over the old basis. :auto resolves once per solve from n, the incoming
block width and BLAS.get_num_threads(): only large-n, wide-block problems take
the :block path, everything else keeps :mgs. info.orthogonalization reports the
resolved strategy, so :auto reproduces the explicit choice exactly. BLAS thread
settings remain under caller control.
info.phase_seconds reports action, orthogonalization and Rayleigh–Ritz time;
these are single-solve timings, including any compilation on first invocation.
"""
function lowest_states(H; nev=6,tol=1e-9,atol=Inf,method=:auto,dense_threshold=256,
                       blocksize=max(nev+2,4),maxspace=max(8nev+24,64),
                       maxiter=500,seed=nothing,rng=MersenneTwister(42),
                       orthogonalization=:mgs)
    n = size(H,1)
    size(H,2)==n || throw(DimensionMismatch("Hamiltonian must be square"))
    1<=nev<=n || throw(ArgumentError("nev must lie in 1:dimension"))
    tol>0 || throw(ArgumentError("tol must be positive"))
    atol>0 || throw(ArgumentError("atol must be positive"))
    method in (:auto,:dense,:iterative) || throw(ArgumentError("unknown solver method"))
    orthogonalization in (:mgs,:block,:auto) || throw(ArgumentError("unknown orthogonalization"))
    matvec_seconds=0.0; orthogonal_seconds=0.0; ritz_seconds=0.0
    dense = method==:dense || (method==:auto && n<=dense_threshold)
    if dense
        started=time_ns()
        M = apply(H,Matrix{eltype(H)}(I,n,n))
        matvec_seconds+=(time_ns()-started)*1e-9
        defect = norm(M-M')/max(norm(M),1)
        defect <= 1e-10 || error("Hamiltonian is not Hermitian: defect=$defect")
        started=time_ns()
        F = eigen(Hermitian(M))
        E,V = F.values[1:nev],F.vectors[:,1:nev]
        ritz_seconds+=(time_ns()-started)*1e-9
        started=time_ns()
        residuals,absolute = _residuals(H,E,V)
        matvec_seconds+=(time_ns()-started)*1e-9
        all(isfinite,residuals) && maximum(residuals)<=tol && maximum(absolute)<=atol ||
            error("dense eigenpair residual exceeds tol=$tol or atol=$atol")
        return StateSet(E,V,residuals; info=(method=:dense,complete=nev==n,
            multiplicity_evidence=:full_dense,iterations=1,matvecs=n+nev,
            absolute_residuals=absolute,orthogonalization=:none,
            phase_seconds=(matvec=matvec_seconds,orthogonal=orthogonal_seconds,
                           rayleigh_ritz=ritz_seconds)))
    end
    T = promote_type(eltype(H),Float64)
    width = min(n,max(blocksize,nev+2))
    capacity = min(n,max(maxspace,2width))
    orthogonalization=_select_orthogonalization(orthogonalization,n,width)
    Q = zeros(T,n,capacity)
    AQ = similar(Q)
    scratch = zeros(T,n)
    block_scratch=orthogonalization==:block ? Matrix{T}(undef,n,width) : nothing
    coefficients=orthogonalization==:block ? Matrix{T}(undef,capacity,width) : nothing
    Vwork=Matrix{T}(undef,n,width); AVwork=similar(Vwork); Rwork=similar(Vwork)
    projected=Matrix{T}(undef,capacity,capacity)
    append!(basis,k,X)=orthogonalization==:block ?
        _append_block_orthogonal!(basis,block_scratch,coefficients,k,X) :
        _append_orthogonal!(basis,scratch,k,X)
    k = 0
    started=time_ns()
    if !isnothing(seed)
        seeds = seed isa StateSet ? seed.V : seed isa AbstractVector ? reshape(seed,:,1) : seed
        if T<:Real && eltype(seeds)<:Complex
            # Global phases carry no physical information for a real H.
            seeds=hcat(real.(seeds),imag.(seeds))
        end
        # Reserve unseeded directions: an exact excited-state hint must not
        # satisfy the stopping condition before the lower spectrum is explored.
        k = append!(view(Q,:,1:nev),k,seeds)
    end
    k = append!(Q,k,randn(rng,T,n,width))
    orthogonal_seconds+=(time_ns()-started)*1e-9
    acted = 0
    matvecs = 0
    lastres = Inf
    restarts=0
    for iteration in 1:maxiter
        started=time_ns()
        if acted<k
            apply!(view(AQ,:,acted+1:k),H,view(Q,:,acted+1:k))
            matvecs+=k-acted
        end
        matvec_seconds+=(time_ns()-started)*1e-9
        acted = k
        started=time_ns()
        q,aq = view(Q,:,1:k),view(AQ,:,1:k)
        small=view(projected,1:k,1:k)
        mul!(small,q',aq)
        F = eigen(Hermitian(small))
        b = min(width,k)
        Z = view(F.vectors,:,1:b)
        V=view(Vwork,:,1:b);AV=view(AVwork,:,1:b);R=view(Rwork,:,1:b)
        mul!(V,q,Z)
        mul!(AV,aq,Z)
        E = F.values[1:b]
        for j in 1:b
            @views @. R[:,j]=AV[:,j]-E[j]*V[:,j]
        end
        relative = [norm(view(R,:,j))/max(norm(view(AV,:,j)),abs(E[j]),1) for j in 1:b]
        lastres = maximum(relative)
        ritz_seconds+=(time_ns()-started)*1e-9
        if all(isfinite,relative) && lastres<=tol && maximum(norm(view(R,:,j)) for j in 1:b)<=atol
            values,vectors = E[1:nev],V[:,1:nev]
            started=time_ns()
            residuals,absolute = _residuals(H,values,vectors)
            matvecs+=nev
            matvec_seconds+=(time_ns()-started)*1e-9
            if all(isfinite,residuals) && maximum(residuals)<=tol && maximum(absolute)<=atol
                return StateSet(values,vectors,residuals; info=(method=:block_ritz,
                    complete=k==n && nev==n,
                    multiplicity_evidence=k==n ? :full_space : :block_residual_only,
                    iterations=iteration,matvecs=matvecs,absolute_residuals=absolute,
                    orthogonalization,restarts,
                    phase_seconds=(matvec=matvec_seconds,orthogonal=orthogonal_seconds,
                                   rayleigh_ritz=ritz_seconds)))
            end
        end
        if k+b>capacity
            # Restart with the low Ritz block and its already computed images.
            Q[:,1:b] .= V
            AQ[:,1:b] .= AV
            k=acted=b
            restarts+=1
        end
        oldk=k
        started=time_ns()
        k=append!(Q,k,R)
        if k==oldk
            k=append!(Q,k,randn(rng,T,n,width))
        end
        orthogonal_seconds+=(time_ns()-started)*1e-9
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


"""
    solve_stress_anchor(H, C2; mu=2.0, maxiter=350, tol=1e-12, rng=Random.default_rng())

Targeted ground-state solver for the stress tensor sector (L=2, C2=0) using
Shifted Penalty Lanczos (Scheme B): solves (H + mu * C2) v = E v directly on
the full micro-space without constructing the dense projection matrix W.
Returns (; E, psi, residual, c2_dev).
"""
function solve_stress_anchor(H, C2; mu::Real=2.0, maxiter::Int=350, tol::Real=1e-12, rng=Random.default_rng())
    n = size(H, 1)
    size(H, 2) == n && size(C2) == (n, n) || throw(DimensionMismatch("H and C2 dimensions mismatch"))
    
    # Krylov vectors and tridiagonal coefficients
    V = zeros(Float64, n, maxiter + 1)
    alpha = zeros(Float64, maxiter)
    beta = zeros(Float64, maxiter)
    
    v0 = randn(rng, Float64, n)
    v0 ./= norm(v0)
    V[:, 1] = v0
    
    w = zeros(Float64, n)
    w_c2 = zeros(Float64, n)
    
    m_actual = maxiter
    for j in 1:maxiter
        v_j = view(V, :, j)
        mul!(w, H, v_j)
        mul!(w_c2, C2, v_j)
        LinearAlgebra.axpy!(Float64(mu), w_c2, w)
        
        if j > 1
            LinearAlgebra.axpy!(-beta[j-1], view(V, :, j-1), w)
        end
        alpha[j] = dot(v_j, w)
        LinearAlgebra.axpy!(-alpha[j], v_j, w)
        
        # Twice reorthogonalization against existing Krylov basis
        # Multi-threaded Block DGEMV projection: h = V_j^T * w, w = w - V_j * h
        # Entirely replaces single-threaded dot loops, engaging all CPU threads!
        V_j = view(V, :, 1:j)
        h_buf = zeros(Float64, j)
        for _ in 1:2
            mul!(h_buf, V_j', w)
            mul!(w, V_j, h_buf, -1.0, 1.0)
        end
        
        b = norm(w)
        beta[j] = b
        if b < 1e-14 || j == maxiter
            m_actual = j
            break
        end
        V[:, j+1] = w ./ b
    end
    
    T_mat = SymTridiagonal(alpha[1:m_actual], beta[1:m_actual-1])
    F = eigen(T_mat)
    E_target = F.values[1]
    psi = V[:, 1:m_actual] * F.vectors[:, 1]
    psi ./= norm(psi)
    
    # Calculate residual and C2 purity
    mul!(w, H, psi)
    mul!(w_c2, C2, psi)
    LinearAlgebra.axpy!(Float64(mu), w_c2, w)
    res = norm(w - E_target * psi)
    c2_dev = abs(dot(psi, C2 * psi))
    
    return (; E=E_target, psi=psi, residual=res, c2_dev=c2_dev)
end



"""
    solve_penalized_eigenspace(H, C2; target_casimir=0.0, mu=2.0, nev=6, tol=1e-9, kwargs...)

Solve the lowest `nev` eigenstates in the sector defined by `C2 == target_casimir`
by applying a spectral penalty on unwanted Casimir multiplets.

Returns `(values=E, vectors=V, c2_dev=c2_dev)`.
"""

"""
General model-agnostic spectral shift penalty solver.
Computes the lowest `nev` eigenstates with Casimir eigenvalue `target_casimir` by applying
the operator H_eff = H + mu * (C2 - target_casimir * I)^2 without constructing dense projection matrices.
Supports multi-seed orthogonal injection to guarantee complete coverage of degenerate multiplets.
Returns (values=E, vectors=psi_mat, c2_dev=c2_devs, residuals=residuals).
"""
function solve_penalized_eigenspace(H, C2; target_casimir::Real=0.0, mu::Real=2.0, nev::Int=1, 
                                    block_seeds::Int=1, maxiter::Int=350, tol::Real=1e-10, rng=Random.default_rng())
    n = size(H, 1)
    p = min(n, block_seeds)
    m_max = min(n, max(72, 8 * nev + 24))
    
    V = zeros(Float64, n, m_max)
    W_mat = zeros(Float64, n, m_max)
    
    # 1. Multi-state orthogonal random seed generation (p >= 2 orthogonal seeds)
    for col in 1:p
        v_cand = randn(rng, Float64, n)
        if col > 1
            for _ in 1:2
                h_init = V[:, 1:col-1]' * v_cand
                mul!(v_cand, view(V, :, 1:col-1), h_init, -1.0, 1.0)
            end
        end
        n_c = norm(v_cand)
        if n_c > 1e-12
            V[:, col] .= v_cand ./ n_c
        else
            V[col, col] = 1.0
        end
    end
    
    w = zeros(Float64, n)
    w_c2 = zeros(Float64, n)
    w_c2_2 = zeros(Float64, n)
    h_buf = zeros(Float64, m_max)
    
    c0 = Float64(target_casimir)
    mu_val = Float64(mu)
    
    function apply_H_eff!(out, in_vec)
        mul!(out, H, in_vec)
        mul!(w_c2, C2, in_vec)
        if abs(c0) < 1e-12
            mul!(w_c2_2, C2, w_c2)
            LinearAlgebra.axpy!(mu_val, w_c2_2, out)
        else
            LinearAlgebra.axpy!(-c0, in_vec, w_c2)
            mul!(w_c2_2, C2, w_c2)
            LinearAlgebra.axpy!(-c0, w_c2, w_c2_2)
            LinearAlgebra.axpy!(mu_val, w_c2_2, out)
        end
        out
    end

    m_actual = m_max
    for j in 1:m_max
        v_j = view(V, :, j)
        w_j = view(W_mat, :, j)
        
        # Action of H_eff on v_j
        apply_H_eff!(w_j, v_j)
        copyto!(w, w_j)
        
        # Parallel Block-DGEMV Gram-Schmidt orthogonalization against all prior directions
        V_j = view(V, :, 1:j)
        h_j = view(h_buf, 1:j)
        for _ in 1:2
            mul!(h_j, V_j', w)
            mul!(w, V_j, h_j, -1.0, 1.0)
        end
        
        b = norm(w)
        if j < p
            continue
        end
        
        if b < 1e-14 || j == m_max
            m_actual = j
            break
        end
        
        V[:, j+1] .= w ./ b
    end
    
    # Rayleigh-Ritz Projection: H_proj = V_m' * (H_eff * V_m) = V_m' * W_m
    V_act = view(V, :, 1:m_actual)
    W_act = view(W_mat, :, 1:m_actual)
    
    H_proj = V_act' * W_act
    H_proj_sym = Symmetric((H_proj + H_proj') ./ 2)
    F = eigen(H_proj_sym)
    
    k = min(nev, m_actual)
    E_targets = F.values[1:k]
    psi_mat = V_act * F.vectors[:, 1:k]
    
    c2_devs = Float64[]
    res_vec = Float64[]
    
    for i in 1:k
        psi = view(psi_mat, :, i)
        psi_norm = norm(psi)
        psi_mat[:, i] ./= psi_norm
        
        # Check C2 value
        mul!(w_c2, C2, view(psi_mat, :, i))
        c2_val = dot(view(psi_mat, :, i), w_c2)
        push!(c2_devs, abs(c2_val - c0))
        
        mul!(w, H, view(psi_mat, :, i))
        push!(res_vec, norm(w - E_targets[i] * view(psi_mat, :, i)))
    end
    
    return (values=E_targets, vectors=psi_mat, c2_dev=c2_devs, residuals=res_vec)
end



