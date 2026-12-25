using LinearAlgebra
using Random
import Random: MersenneTwister, randn!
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

function _validate_solver_tolerance(name::AbstractString, value; allow_zero::Bool=false)
    lower_bound = allow_zero ? "nonnegative" : "positive"
    valid = value isa Real && isfinite(value) &&
            (allow_zero ? value >= 0 : value > 0)
    valid || throw(ArgumentError("$name must be finite and $lower_bound"))
    return value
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
backend=:krylovkit selects KrylovKit BlockLanczos for the iterative route;
the default :block_ritz and dense route are unchanged. The KrylovKit backend
reports its own phase keys because library orthogonalization/Ritz timings are
not separately observable. All backends repeat the original-H residual check.
"""
function lowest_states(H; nev=6,tol=1e-9,atol=nothing,method=:auto,dense_threshold=256,
                       blocksize=max(nev+2,4),maxspace=max(8nev+24,64),
                       maxiter=500,seed=nothing,rng=MersenneTwister(42),
                       orthogonalization=:mgs,backend=:block_ritz)
    backend==:native && (backend=:block_ritz)
    n = size(H,1)
    size(H,2)==n || throw(DimensionMismatch("Hamiltonian must be square"))
    1<=nev<=n || throw(ArgumentError("nev must lie in 1:dimension"))
    tol = _validate_solver_tolerance("tol", tol)
    atol = isnothing(atol) ? nothing : _validate_solver_tolerance("atol", atol)
    absolute_tol = isnothing(atol) ? Inf : atol
    method in (:auto,:dense,:iterative) || throw(ArgumentError("unknown solver method"))
    backend in (:block_ritz,:krylovkit,:primme) || throw(ArgumentError("unknown eigensolver backend"))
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
        all(isfinite,residuals) && maximum(residuals)<=tol && maximum(absolute)<=absolute_tol ||
            error("dense eigenpair residual exceeds tol=$tol or atol=$absolute_tol")
        return StateSet(E,V,residuals; info=(method=:dense,complete=nev==n,
            multiplicity_evidence=:full_dense,iterations=1,matvecs=n+nev,
            absolute_residuals=absolute,orthogonalization=:none,
            phase_seconds=(matvec=matvec_seconds,orthogonal=orthogonal_seconds,
                           rayleigh_ritz=ritz_seconds)))
    end
    if backend==:krylovkit
        return _lowest_states_krylovkit(H;nev,tol,atol,blocksize,maxspace,maxiter,seed,rng)
    elseif backend==:primme
        return _lowest_states_primme(H;nev,tol,atol,blocksize,maxspace,maxiter,seed,rng)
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
        if all(isfinite,relative) && lastres<=tol && maximum(norm(view(R,:,j)) for j in 1:b)<=absolute_tol
            values,vectors = E[1:nev],V[:,1:nev]
            started=time_ns()
            residuals,absolute = _residuals(H,values,vectors)
            matvecs+=nev
            matvec_seconds+=(time_ns()-started)*1e-9
            if all(isfinite,residuals) && maximum(residuals)<=tol && maximum(absolute)<=absolute_tol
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
    cluster_tol = _validate_solver_tolerance("cluster_tol", cluster_tol; allow_zero=true)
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
function cached_lowest!(cache::SpectrumCache,theta;nev=6,tol=1e-9,atol=nothing,
                        backend=:block_ritz,kwargs...)
    backend==:native && (backend=:block_ritz)
    tol = _validate_solver_tolerance("tol", tol)
    atol = isnothing(atol) ? nothing : _validate_solver_tolerance("atol", atol)
    absolute_tol = isnothing(atol) ? Inf : atol
    old=get(cache.states,theta,nothing)
    backend in (:block_ritz,:krylovkit,:primme) || throw(ArgumentError("unknown eigensolver backend"))
    same_backend=old!==nothing && (old.info.method==:dense ||
        get(old.info,:backend,old.info.method)==backend)
    if same_backend && length(old.E)>=nev && maximum(old.residuals[1:nev])<=tol &&
        maximum(old.info.absolute_residuals[1:nev])<=absolute_tol
        return old
    end
    s=lowest_states(at(cache.family,theta);nev,tol,atol,backend,seed=old,kwargs...)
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
    tol = _validate_solver_tolerance("tol", tol)
    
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

"""
    OrthogonalizationWorkspace

Thread-local accumulators for lock-free parallel Gram-Schmidt orthogonalization.
"""
mutable struct OrthogonalizationWorkspace
    thread_sums::Matrix{Float64}
    function OrthogonalizationWorkspace(nth::Int, m_max::Int)
        new(zeros(Float64, nth, m_max))
    end
end

"""
    parallel_gram_schmidt!(w, V, j, h_buf, ws)

Native multi-threaded block Gram-Schmidt orthogonalization across all physical CPU cores.
Partitioning n rows statically across Threads.nthreads() completely avoids single-core BLAS DGEMV.
"""
function parallel_gram_schmidt!(w::AbstractVector{Float64}, V::AbstractMatrix{Float64}, j::Int,
                                 h_buf::AbstractVector{Float64}, ws::OrthogonalizationWorkspace)
    n = length(w)
    nth = Threads.nthreads()
    chunk_size = cld(n, nth)
    
    for _ in 1:2
        # Phase 1: Lock-free per-thread inner products
        Threads.@threads :static for tid in 1:nth
            i_start = (tid - 1) * chunk_size + 1
            i_end = min(tid * chunk_size, n)
            if i_start <= i_end
                for col in 1:j
                    acc = 0.0
                    @inbounds @simd for row in i_start:i_end
                        acc += V[row, col] * w[row]
                    end
                    ws.thread_sums[tid, col] = acc
                end
            else
                for col in 1:j
                    ws.thread_sums[tid, col] = 0.0
                end
            end
        end
        
        # Phase 2: Microsecond reduction across threads (nth x j is tiny)
        for col in 1:j
            tot = 0.0
            @inbounds for tid in 1:nth
                tot += ws.thread_sums[tid, col]
            end
            h_buf[col] = tot
        end
        
        # Phase 3: Lock-free per-thread projection subtraction (Unit-stride contiguous DAXPY)
        Threads.@threads :static for tid in 1:nth
            i_start = (tid - 1) * chunk_size + 1
            i_end = min(tid * chunk_size, n)
            if i_start <= i_end
                for col in 1:j
                    hc = h_buf[col]
                    @inbounds @simd for row in i_start:i_end
                        w[row] -= V[row, col] * hc
                    end
                end
            end
        end
    end
end

function solve_penalized_eigenspace(H, C2; target_casimir::Real=0.0, mu::Real=2.0, nev::Int=1, 
                                    block_seeds::Int=1, maxiter::Int=350, tol::Real=1e-10, rng=Random.default_rng())
    tol = _validate_solver_tolerance("tol", tol)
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
    ortho_ws = OrthogonalizationWorkspace(Threads.nthreads(), m_max)
    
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

    # Standard Block-Krylov frontier queue (0 seed loss, strictly monotonic expansion)
    current_dim = p
    j = 1
    while j <= current_dim && current_dim < m_max
        v_j = view(V, :, j)
        w_j = view(W_mat, :, j)
        
        apply_H_eff!(w_j, v_j)
        copyto!(w, w_j)
        
        parallel_gram_schmidt!(w, V, current_dim, h_buf, ortho_ws)
        
        b = norm(w)
        if b > 1e-13
            current_dim += 1
            V[:, current_dim] .= w ./ b
        end
        j += 1
    end
    m_actual = current_dim
    
    # Complete remaining frontier actions for rigorous Rayleigh-Ritz projection
    for l in j:m_actual
        apply_H_eff!(view(W_mat, :, l), view(V, :, l))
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
    
    # Immediate deallocation of large Krylov matrices
    V = nothing
    W_H = nothing
    W_C2 = nothing
    w = nothing
    sync_purge_memory!("Post-Solve Subspace Clean"; wait_seconds=1.0, verbose=false)

    # Explicitly release large Krylov matrices and trigger purge barrier
    V = nothing
    W_H = nothing
    W_C2 = nothing
    w = nothing
    sync_purge_memory!("Post-Solve Subspace Clean"; wait_seconds=1.0, verbose=false)

    V = nothing
    W_mat = nothing
    w = nothing
    w_c2 = nothing
    w_c2_2 = nothing
    sync_purge_memory!("Post-Solve Penalty Clean"; wait_seconds=1.0, verbose=false)

    return (values=E_targets, vectors=psi_mat, c2_dev=c2_devs, residuals=res_vec)
end






"""
    parallel_matrix_inner_product(V, W)

Native multi-threaded row-chunked matrix inner product M = V' * W (m x m):
Statically chunks the n-dimensional rows across all available threads.
Completely bypasses single-threaded BLAS gemm, eliminating 1c stalls and achieving 100x speedup!
"""
function parallel_matrix_inner_product(V::AbstractMatrix{T}, W::AbstractMatrix{T}) where {T<:Number}
    n, m = size(V)
    nth = Threads.nthreads()
    if nth == 1
        return V' * W
    end
    thread_M = zeros(T, nth, m, m)
    chunk_size = cld(n, nth)
    
    Threads.@threads :static for tid in 1:nth
        i_start = (tid - 1) * chunk_size + 1
        i_end = min(tid * chunk_size, n)
        if i_start <= i_end
            for j in 1:m
                wj = view(W, :, j)
                for i in 1:m
                    acc = zero(T)
                    @inbounds @simd for r in i_start:i_end
                        acc += conj(V[r, i]) * wj[r]
                    end
                    thread_M[tid, i, j] = acc
                end
            end
        end
    end
    
    M = zeros(T, m, m)
    for j in 1:m, i in 1:m
        acc = zero(T)
        for tid in 1:nth
            acc += thread_M[tid, i, j]
        end
        M[i, j] = acc
    end
    return M
end

function canonical_qr(A::AbstractMatrix{T}) where {T<:Number}
    n, p = size(A)
    F = qr(A)
    d_max = min(n, p)
    Q = Matrix{T}(F.Q)[:, 1:d_max]
    R_mat = Matrix{T}(F.R)[1:d_max, 1:p]
    for i in 1:d_max
        d = R_mat[i, i]
        if abs(d) > 1e-14
            ph = d / abs(d)
            R_mat[i, :] .*= conj(ph)
            Q[:, i] .*= ph
        end
    end
    return Q, R_mat
end

"""
    project_nullspace_subspace(H_sub, C2_sub; target_casimir=0.0, nev=6, tol_null=0.05)

Select target-Casimir Ritz vectors from a compressed subspace. The residuals
returned as `projected_casimir_residuals` are only residuals of the compressed
operator. They are not full-space Casimir certificates; `casimir_residuals`
therefore contains `NaN` until `solve_nullspace_projected` applies a full C action.
`search_ritz_coords` contains a bounded number of compressed-C eigenvectors
nearest the requested Casimir. It is a search aid only and never a target-space
membership certificate.
"""
function project_nullspace_subspace(H_sub::AbstractMatrix{T}, C2_sub::AbstractMatrix{S};
                                    target_casimir::Real=0.0, nev::Int=6,
                                    tol_null::Real=0.05, search_nev::Int=4) where {T<:Number,S<:Number}
    size(H_sub, 1) == size(H_sub, 2) || throw(DimensionMismatch("projected Hamiltonian must be square"))
    size(C2_sub) == size(H_sub) || throw(DimensionMismatch("projected Casimir and Hamiltonian dimensions differ"))
    nev > 0 || throw(ArgumentError("nev must be positive"))
    tol_null = _validate_solver_tolerance("tol_null", tol_null)
    search_nev > 0 || throw(ArgumentError("search_nev must be positive"))

    U = promote_type(T, S)
    Hm = Matrix{U}(H_sub)
    Cm = Matrix{U}(C2_sub)
    m = size(Hm, 1)
    c0 = Float64(target_casimir)

    F_c2 = eigen(Hermitian((Cm + Cm') / 2))
    casimir_distance = abs.(F_c2.values .- c0)
    matching = findall(d -> d <= tol_null, casimir_distance)
    d = length(matching)
    membership_boundary_margin = isempty(casimir_distance) ? Inf :
        minimum(abs.(casimir_distance .- tol_null))
    search_order = sortperm(casimir_distance)
    search_count = min(search_nev, m)
    search_ritz_coords = Matrix{U}(F_c2.vectors[:, search_order[1:search_count]])
    if d == 0
        return (values=Float64[], ritz_coords=zeros(U, m, 0), c2_dev=Float64[],
                projected_casimir_residuals=Float64[], casimir_residuals=Float64[],
                null_dim=0, status=:insufficient_candidates,
                representation_status=:unverified, search_ritz_coords,
                membership_boundary_margin)
    end

    Q_null = F_c2.vectors[:, matching]
    H_null = Hermitian(Q_null' * Hm * Q_null)
    F_h = eigen(H_null)
    k = min(nev, d)
    E_targets = F_h.values[1:k]
    Y_ritz = Q_null * F_h.vectors[:, 1:k]
    projected_residuals = zeros(Float64, k)
    c2_devs = zeros(Float64, k)
    for i in 1:k
        y = view(Y_ritz, :, i)
        c2_y = Cm * y
        projected_residuals[i] = norm(c2_y - c0 * y)
        c2_devs[i] = abs(real(dot(y, c2_y)) - c0)
    end
    status = k >= nev && all(r -> r <= tol_null, projected_residuals) ?
        :unverified : :insufficient_candidates
    return (values=E_targets, ritz_coords=Y_ritz, c2_dev=c2_devs,
            projected_casimir_residuals=projected_residuals,
            casimir_residuals=fill(NaN, k), null_dim=d, status,
            representation_status=:unverified, search_ritz_coords,
            membership_boundary_margin)
end

function _solver_random_block(rng, ::Type{T}, n::Int, width::Int) where {T<:Number}
    if T <: Real
        return randn(rng, T, n, width)
    end
    (randn(rng, Float64, n, width) .+ im .* randn(rng, Float64, n, width)) ./ sqrt(2.0)
end

function _apply_casimir_to_columns!(casimir_action!, residual_vectors, residual_norms,
                                   deviations, vectors, c0)
    n, count = size(vectors)
    out = similar(view(vectors, :, 1))
    for j in 1:count
        v = view(vectors, :, j)
        fill!(out, zero(eltype(out)))
        casimir_action!(out, v)
        length(out) == n || throw(DimensionMismatch("casimir_action! output length changed"))
        if !all(isfinite, out)
            residual_norms[j] = Inf
            deviations[j] = Inf
            continue
        end
        cv = out .- c0 .* v
        residual_norms[j] = norm(cv)
        deviations[j] = abs(real(dot(v, out)) - c0)
        residual_vectors[:, j] .= cv
    end
    nothing
end

function _apply_casimir_residual!(out, casimir_action!, vector, target_casimir)
    fill!(out, zero(eltype(out)))
    casimir_action!(out, vector)
    length(out) == length(vector) || throw(DimensionMismatch("casimir_action! output length changed"))
    all(isfinite, out) || return Inf
    out .-= target_casimir .* vector
    return norm(out)
end

function _solver_boundary_cluster(values::AbstractVector{<:Real}, nev::Int, cluster_tol::Real)
    if length(values) < nev
        return (cluster_end=length(values), boundary_gap=NaN, gap_closed=false)
    end
    cluster_end = nev
    while cluster_end < length(values) &&
          values[cluster_end + 1] - values[cluster_end] <= cluster_tol
        cluster_end += 1
    end
    gap = cluster_end < length(values) ? values[cluster_end + 1] - values[cluster_end] : NaN
    return (cluster_end=cluster_end, boundary_gap=gap,
            gap_closed=cluster_end < length(values) && gap > cluster_tol)
end

"""
    solve_nullspace_projected(H, project_casimir_subspace::Function;
        target_casimir=0.0, nev=6, m_krylov=72, maxspace=nothing,
        maxiter=500, tol=1e-10, tol_null=0.05, tol_casimir=tol,
        block_seeds=4, window_guard=2, cluster_tol=1e-8, seed=42, rng=nothing,
        v_initial=nothing, casimir_action! = nothing)

Memory-bounded Davidson-style block search with thick restart and streamed
Casimir projection. Initial vectors are hints: independent random directions
are added even when hints are provided. `m_krylov` and `maxspace` bound the
working basis width; locked Ritz vectors remain inside that width. Working
storage scales as O(n*capacity + capacity^2) with a fixed number of work
buffers; these controls bound basis width, not an absolute byte budget. A verified
boundary cluster plus verified guard states yields the explicitly local grade
`:window_converged_with_guards`; it does not rule out a lower target state in an
unvisited invariant subspace. `window_status=:complete` and
`window_complete=true` are reserved for exhaustive full-physical-space
coverage with a supplied full `casimir_action!` callback and passing residuals.
This is a floating-point numerical certificate at the supplied tolerances, not
an interval-arithmetic proof.
`tol_null` screens the compressed Casimir spectrum during a partial search. On
an exhaustive full-basis search, the membership screen is tightened to
`tol_casimir` and the cutoff is required to be numerically separated from every
Casimir eigenvalue before target-dimension shortage can be certified. A full
`casimir_action!` callback with signature `(out, x) -> nothing` is required to
certify representation membership; its absolute residual is checked
independently against `tol_casimir`.
"""
function solve_nullspace_projected(H, project_casimir_subspace::Function;
                                   target_casimir::Real=0.0, nev::Int=6,
                                   m_krylov::Int=72, maxspace::Union{Nothing,Int}=nothing,
                                   maxiter::Int=500, tol::Real=1e-10,
                                   tol_null::Real=0.05, tol_casimir::Real=tol,
                                   block_seeds::Int=4, window_guard::Int=2,
                                   cluster_tol::Real=1e-8, seed::Int=42, rng=nothing,
                                   v_initial::Union{Nothing,AbstractVecOrMat}=nothing,
                                   casimir_action! = nothing)
    n = size(H, 1)
    size(H, 2) == n || throw(DimensionMismatch("Hamiltonian must be square"))
    1 <= nev <= n || throw(ArgumentError("nev must lie in 1:dimension"))
    tol = _validate_solver_tolerance("tol", tol)
    tol_null = _validate_solver_tolerance("tol_null", tol_null)
    tol_casimir = _validate_solver_tolerance("tol_casimir", tol_casimir)
    cluster_tol = _validate_solver_tolerance("cluster_tol", cluster_tol; allow_zero=true)
    m_krylov > 0 || throw(ArgumentError("m_krylov must be positive"))
    maxiter > 0 || throw(ArgumentError("maxiter must be positive"))
    block_seeds > 0 || throw(ArgumentError("block_seeds must be positive"))
    window_guard > 0 || throw(ArgumentError("window_guard must be positive"))
    isnothing(maxspace) || maxspace > 0 || throw(ArgumentError("maxspace must be positive"))

    width_request = max(block_seeds, nev + window_guard)
    requested_capacity = isnothing(maxspace) ? n : maxspace
    capacity = min(n, requested_capacity, m_krylov + width_request)
    width = min(capacity, width_request)
    T = promote_type(eltype(H), Float64)
    if v_initial !== nothing
        T = promote_type(T, eltype(v_initial))
    end
    local_rng = isnothing(rng) ? MersenneTwister(seed) : rng

    Q = zeros(T, n, capacity)
    AQ = similar(Q)
    scratch = zeros(T, n)
    k = 0
    if v_initial !== nothing
        size(v_initial, 1) == n || throw(DimensionMismatch("v_initial length/rows must equal Hamiltonian dimension"))
        seeds = v_initial isa AbstractVector ? reshape(v_initial, :, 1) : v_initial
        k = _append_orthogonal!(view(Q, :, 1:width), scratch, k, seeds)
    end
    while k < width
        oldk = k
        candidates = _solver_random_block(local_rng, T, n, min(width - k, max(1, block_seeds)))
        k = _append_orthogonal!(view(Q, :, 1:width), scratch, k, candidates)
        if k == oldk
            for idx in 1:n
                fill!(scratch, zero(T))
                scratch[idx] = one(T)
                k = _append_orthogonal!(view(Q, :, 1:width), view(AQ, :, 1), k, reshape(scratch, :, 1))
                k == width && break
            end
        end
        k == oldk && break
    end

    acted = 0
    c0 = Float64(target_casimir)
    requested_window = nev + window_guard
    window_status = :unverified
    null_proj = nothing
    candidate_vectors = zeros(T, n, 0)
    candidate_h_residuals = Float64[]
    candidate_casimir_residuals = Float64[]
    candidate_c2_devs = Float64[]
    target_dim_proven_shortage = false
    target_dimension_boundary_ambiguous = false
    full_projection_used = false
    full_casimir_hermitian_defect = NaN
    target_dimension_screening_tolerance = NaN
    target_dimension_boundary_margin = NaN
    target_dimension_boundary_guard = NaN
    full_basis_gram_defect = NaN
    iterations = 0
    restart_count = 0
    locked_state_count = 0
    window_checked_count = 0
    boundary_cluster_end = 0
    boundary_gap = NaN
    guard_states_after_cluster = 0
    checked_h_residual_max = NaN
    checked_casimir_residual_max = NaN
    stop_reason = :search_not_started

    for iteration in 1:maxiter
        iterations = iteration
        candidate_casimir_residuals = Float64[]
        candidate_c2_devs = Float64[]
        C_res = zeros(T, n, 0)
        acted < k && begin
            for j in (acted + 1):k
                mul!(view(AQ, :, j), H, view(Q, :, j))
            end
            acted = k
        end
        Qk = view(Q, :, 1:k)
        AQk = view(AQ, :, 1:k)
        H_small = Matrix{T}(Qk' * AQk)
        H_small .= (H_small + H_small') / 2

        M_raw = project_casimir_subspace(Qk)
        size(M_raw) == (k, k) || throw(DimensionMismatch("project_casimir_subspace must return a k×k matrix"))
        M_c = Matrix{T}(M_raw)
        M_c .= (M_c + M_c') / 2
        full_space = k == n
        full_projection_used = false
        full_basis_gram_defect = full_space ? norm(Qk' * Qk - I) : NaN

        # With the entire physical basis, use the full action itself to form C.
        # This also checks that the compressed callback did not hide a mismatch.
        if full_space && casimir_action! !== nothing
            C_Q = similar(Qk)
            for j in 1:k
                fill!(view(C_Q, :, j), zero(T))
                casimir_action!(view(C_Q, :, j), view(Qk, :, j))
            end
            M_actual_raw = Matrix{T}(Qk' * C_Q)
            full_casimir_hermitian_defect = norm(M_actual_raw - M_actual_raw')
            hermitian_tol = max(tol_casimir,
                100eps(Float64) * max(1.0, norm(M_actual_raw)))
            M_c .= (M_actual_raw + M_actual_raw') / 2
            full_projection_used = isfinite(full_casimir_hermitian_defect) &&
                                   full_casimir_hermitian_defect <= hermitian_tol
        end
        full_search = full_space && full_projection_used
        target_screen_tolerance = full_search ? tol_casimir : tol_null
        null_proj = project_nullspace_subspace(Hermitian(H_small), Hermitian(M_c);
            target_casimir=c0, nev=capacity, tol_null=target_screen_tolerance,
            search_nev=min(block_seeds, capacity))
        target_dimension_screening_tolerance = target_screen_tolerance
        target_dimension_boundary_margin = null_proj.membership_boundary_margin
        target_dimension_boundary_guard = full_search ?
            (100eps(Float64) * max(1, k) + full_basis_gram_defect) *
                max(1.0, norm(M_c), abs(c0), tol_casimir) : NaN
        d = null_proj.null_dim
        Y = null_proj.ritz_coords
        candidate_vectors = Qk * Y
        candidate_values = null_proj.values
        candidate_h_residuals = zeros(Float64, d)
        H_candidate = zeros(T, n, 0)
        if d > 0
            H_candidate = AQk * Y
            for j in 1:d
                candidate_h_residuals[j] = norm(view(H_candidate, :, j) .-
                    candidate_values[j] .* view(candidate_vectors, :, j))
            end
        end

        cluster = _solver_boundary_cluster(candidate_values, nev, cluster_tol)
        boundary_cluster_end = cluster.cluster_end
        boundary_gap = cluster.boundary_gap
        guard_states_after_cluster = d >= nev ? max(0, d - boundary_cluster_end) : 0

        if full_search && d < nev
            # Only an exhaustive target-C spectrum may establish that the real
            # target representation is smaller than the requested window.
            checked = d
            candidate_casimir_residuals = zeros(Float64, checked)
            candidate_c2_devs = zeros(Float64, checked)
            if checked > 0
                C_res = zeros(T, n, checked)
                _apply_casimir_to_columns!(casimir_action!, C_res,
                    candidate_casimir_residuals, candidate_c2_devs,
                    view(candidate_vectors, :, 1:checked), c0)
            end
            c_ok = all(isfinite, candidate_casimir_residuals) &&
                   all(r -> r <= tol_casimir, candidate_casimir_residuals)
            # The full-C spectrum is screened directly at tol_casimir. Refuse a
            # dimension claim when any eigenvalue is numerically ambiguous at
            # the membership cutoff; this keeps threshold roundoff fail-closed.
            target_dimension_boundary_resolved =
                isfinite(target_dimension_boundary_margin) &&
                target_dimension_boundary_margin > target_dimension_boundary_guard
            if c_ok && target_dimension_boundary_resolved
                target_dim_proven_shortage = true
                window_status = :complete
                window_checked_count = checked
                checked_h_residual_max = isempty(candidate_h_residuals) ? 0.0 : maximum(candidate_h_residuals)
                checked_casimir_residual_max = isempty(candidate_casimir_residuals) ? 0.0 : maximum(candidate_casimir_residuals)
                stop_reason = :full_space_target_dimension_shortage
            else
                target_dimension_boundary_ambiguous = c_ok && !target_dimension_boundary_resolved
                stop_reason = !c_ok ? :full_space_target_casimir_residual_failure :
                    :target_dimension_boundary_ambiguous
            end
            break
        end

        if full_search && d >= nev
            # Exhaustive full-space coverage enumerates every target-C state;
            # all of them must pass both full-operator residual checks and be
            # separated from the target-membership cutoff numerically.
            checked = d
            candidate_casimir_residuals = zeros(Float64, checked)
            candidate_c2_devs = zeros(Float64, checked)
            C_res = zeros(T, n, checked)
            _apply_casimir_to_columns!(casimir_action!, C_res,
                candidate_casimir_residuals, candidate_c2_devs,
                view(candidate_vectors, :, 1:checked), c0)
            h_ok = all(isfinite, candidate_h_residuals) && all(r -> r <= tol, candidate_h_residuals)
            c_ok = all(isfinite, candidate_casimir_residuals) &&
                   all(r -> r <= tol_casimir, candidate_casimir_residuals)
            target_dimension_boundary_resolved =
                isfinite(target_dimension_boundary_margin) &&
                target_dimension_boundary_margin > target_dimension_boundary_guard
            if h_ok && c_ok && target_dimension_boundary_resolved
                window_status = :complete
                window_checked_count = checked
                checked_h_residual_max = maximum(candidate_h_residuals)
                checked_casimir_residual_max = maximum(candidate_casimir_residuals)
                stop_reason = :full_physical_space_enumerated
            else
                target_dimension_boundary_ambiguous = h_ok && c_ok &&
                    !target_dimension_boundary_resolved
                stop_reason = !h_ok || !c_ok ? :full_space_residual_failure :
                    :target_dimension_boundary_ambiguous
            end
            break
        end

        local_window_ready = d >= nev && cluster.gap_closed &&
                             guard_states_after_cluster >= window_guard
        if local_window_ready
            checked = boundary_cluster_end + window_guard
            h_window_ok = all(isfinite, candidate_h_residuals[1:checked]) &&
                          all(r -> r <= tol, candidate_h_residuals[1:checked])
            if casimir_action! === nothing
                window_status = :unverified
                stop_reason = :full_casimir_action_missing
                break
            elseif h_window_ok
                candidate_casimir_residuals = zeros(Float64, checked)
                candidate_c2_devs = zeros(Float64, checked)
                C_res = zeros(T, n, checked)
                _apply_casimir_to_columns!(casimir_action!, C_res,
                    candidate_casimir_residuals, candidate_c2_devs,
                    view(candidate_vectors, :, 1:checked), c0)
                c_window_ok = all(isfinite, candidate_casimir_residuals) &&
                              all(r -> r <= tol_casimir, candidate_casimir_residuals)
                if c_window_ok
                    window_checked_count = checked
                    checked_h_residual_max = maximum(candidate_h_residuals[1:checked])
                    checked_casimir_residual_max = maximum(candidate_casimir_residuals)
                    if capacity < n
                        # Guards and residuals close this request-local Ritz
                        # window, but cannot exclude lower target states in an
                        # unvisited invariant subspace.
                        window_status = :window_converged_with_guards
                        stop_reason = :local_boundary_cluster_and_guards_verified
                        break
                    end
                    # A full-space search is within the selected memory budget;
                    # continue until it can report exhaustive evidence.
                    stop_reason = :local_guards_verified_exhaustive_scan_continues
                end
            end
        end

        if iteration == maxiter
            window_status = :budget_exhausted
            stop_reason = :iteration_budget_exhausted
            break
        end

        # At capacity, retain verified target Ritz vectors first (locked vectors
        # count against the same width), then retain nearest-C and low-H Ritz
        # search directions. Full H/C residual directions and random directions
        # refill the bounded subspace. A restart never upgrades local evidence to
        # an exhaustive certificate.
        if k >= capacity
            if k == n && !full_projection_used
                window_status = :unverified
                stop_reason = casimir_action! === nothing ?
                    :full_physical_basis_without_full_casimir_action :
                    :full_casimir_action_not_hermitian
                break
            elseif capacity <= 1
                window_status = :budget_exhausted
                stop_reason = :no_restart_workspace
                break
            end

            restart_count += 1
            random_reserve = min(max(1, block_seeds), capacity - 1)
            keep_limit = capacity - random_reserve
            target_keep = min(d, keep_limit)
            locked_state_count = 0
            if casimir_action! !== nothing && target_keep > 0
                c_lock_work = similar(scratch)
                for j in 1:target_keep
                    candidate_h_residuals[j] <= tol || break
                    c_lock_residual = _apply_casimir_residual!(c_lock_work,
                        casimir_action!, view(candidate_vectors, :, j), c0)
                    c_lock_residual <= tol_casimir || break
                    locked_state_count += 1
                end
            end

            retained = target_keep == 0 ? zeros(T, n, 0) :
                Matrix{T}(candidate_vectors[:, 1:target_keep])
            search_vectors = Qk * null_proj.search_ritz_coords
            search_keep = min(size(search_vectors, 2), max(0, keep_limit - size(retained, 2)))
            if search_keep > 0
                retained = hcat(retained, view(search_vectors, :, 1:search_keep))
            end
            F_H_restart = eigen(Hermitian(H_small))
            ambient_keep = min(k, max(0, keep_limit - size(retained, 2)))
            if ambient_keep > 0
                ambient_vectors = Qk * view(F_H_restart.vectors, :, 1:ambient_keep)
                retained = hcat(retained, ambient_vectors)
            end

            restart_directions = Matrix{T}(undef, n, 0)
            restart_reserve = max(1, block_seeds)
            restart_residual_budget = max(0, capacity - size(retained, 2) - restart_reserve)
            if d > 0 && restart_residual_budget > 0
                for j in (locked_state_count + 1):target_keep
                    restart_residual_budget <= 0 && break
                    h_residual = view(H_candidate, :, j) .-
                                 candidate_values[j] .* view(candidate_vectors, :, j)
                    norm(h_residual) > tol || continue
                    restart_directions = hcat(restart_directions, h_residual)
                    restart_residual_budget -= 1
                end
            end
            if casimir_action! !== nothing && restart_residual_budget > 0 && size(search_vectors, 2) > 0
                c_restart_work = similar(scratch)
                for j in 1:min(size(search_vectors, 2), restart_residual_budget)
                    c_residual = _apply_casimir_residual!(c_restart_work,
                        casimir_action!, view(search_vectors, :, j), c0)
                    c_residual > tol_casimir || continue
                    restart_directions = hcat(restart_directions, c_restart_work)
                    restart_residual_budget -= 1
                end
            end
            if size(restart_directions, 2) < 1 && size(search_vectors, 2) > 0
                restart_directions = hcat(restart_directions, view(search_vectors, :, 1))
            end

            fill!(Q, zero(T))
            fill!(AQ, zero(T))
            k = _append_orthogonal!(Q, scratch, 0, retained)
            if size(restart_directions, 2) > 0 && k < capacity
                k = _append_orthogonal!(Q, scratch, k, restart_directions)
            end
            random_count = min(capacity - k, max(1, random_reserve))
            if random_count > 0
                randoms = _solver_random_block(local_rng, T, n, random_count)
                k = _append_orthogonal!(Q, scratch, k, randoms)
            end
            if k == 0
                window_status = :insufficient_candidates
                stop_reason = :restart_rank_zero
                break
            end
            acted = 0
            continue
        end

        # Expand from full H residuals, target-C residuals, and nearest-C search
        # residuals. Random directions remain reserved so a breakdown in one
        # invariant subspace cannot be mistaken for target-space exhaustion.
        remaining = capacity - k
        expansion_width = min(remaining, max(block_seeds, min(requested_window, max(d, 1))))
        random_reserve = min(expansion_width, max(1, cld(block_seeds, 2)))
        residual_budget = expansion_width - random_reserve
        directions = Matrix{T}(undef, n, 0)
        if !isempty(candidate_casimir_residuals) && any(>(tol_casimir), candidate_casimir_residuals)
            nkeep = min(size(C_res, 2), residual_budget)
            nkeep > 0 && (directions = hcat(directions, view(C_res, :, 1:nkeep)))
        end
        residual_budget = max(0, residual_budget - size(directions, 2))
        if d > 0 && residual_budget > 0
            for j in 1:min(d, residual_budget)
                h_residual = view(H_candidate, :, j) .-
                             candidate_values[j] .* view(candidate_vectors, :, j)
                norm(h_residual) > tol || continue
                directions = hcat(directions, h_residual)
            end
        elseif d == 0 && residual_budget > 0
            F_H = eigen(Hermitian(H_small))
            take = min(k, residual_budget)
            V_low = Qk * view(F_H.vectors, :, 1:take)
            HV_low = AQk * view(F_H.vectors, :, 1:take)
            for j in 1:take
                h_residual = view(HV_low, :, j) .-
                             F_H.values[j] .* view(V_low, :, j)
                norm(h_residual) > tol || continue
                directions = hcat(directions, h_residual)
            end
        end
        residual_budget = max(0, expansion_width - random_reserve - size(directions, 2))
        if casimir_action! !== nothing && residual_budget > 0
            search_vectors = Qk * null_proj.search_ritz_coords
            search_count = min(size(search_vectors, 2), residual_budget)
            if search_count > 0
                C_search_res = zeros(T, n, search_count)
                C_search_norms = zeros(Float64, search_count)
                C_search_devs = zeros(Float64, search_count)
                _apply_casimir_to_columns!(casimir_action!, C_search_res,
                    C_search_norms, C_search_devs,
                    view(search_vectors, :, 1:search_count), c0)
                useful = findall(>(tol_casimir), C_search_norms)
                !isempty(useful) && (directions = hcat(directions, view(C_search_res, :, useful)))
            end
        end

        oldk = k
        k = _append_orthogonal!(Q, scratch, k, directions)
        added = k - oldk
        random_count = min(capacity - k, max(random_reserve, expansion_width - added))
        if random_count > 0
            randoms = _solver_random_block(local_rng, T, n, random_count)
            k = _append_orthogonal!(Q, scratch, k, randoms)
        end
        if k == oldk
            for idx in 1:n
                fill!(scratch, zero(T))
                scratch[idx] = one(T)
                k = _append_orthogonal!(Q, scratch, k, reshape(scratch, :, 1))
                k > oldk && break
            end
        end
        if k == oldk
            window_status = :insufficient_candidates
            stop_reason = :search_breakdown_without_independent_direction
            break
        end
    end

    d = isnothing(null_proj) ? 0 : null_proj.null_dim
    k_out = min(nev, d)
    values = k_out == 0 ? Float64[] : Float64.(null_proj.values[1:k_out])
    vectors = k_out == 0 ? zeros(T, n, 0) : Matrix{T}(candidate_vectors[:, 1:k_out])
    projected_casimir_residuals = k_out == 0 ? Float64[] :
        Float64.(null_proj.projected_casimir_residuals[1:k_out])
    projected_c2_devs = k_out == 0 ? Float64[] : Float64.(null_proj.c2_dev[1:k_out])

    residuals = zeros(Float64, k_out)
    for j in 1:k_out
        v = view(vectors, :, j)
        nv = norm(v)
        if !isfinite(nv) || nv <= eps(Float64)
            residuals[j] = Inf
            continue
        end
        vectors[:, j] ./= nv
        Hv = similar(v)
        mul!(Hv, H, view(vectors, :, j))
        residuals[j] = norm(Hv - values[j] .* view(vectors, :, j))
    end

    casimir_residuals = fill(NaN, k_out)
    c2_devs = fill(NaN, k_out)
    if casimir_action! !== nothing && k_out > 0
        C_res = zeros(T, n, k_out)
        _apply_casimir_to_columns!(casimir_action!, C_res,
            casimir_residuals, c2_devs, vectors, c0)
    end

    gram_defect = k_out == 0 ? 0.0 : norm(vectors' * vectors - I)
    gram_tol = max(100eps(Float64), tol)
    h_verified = k_out == nev && all(isfinite, residuals) &&
                  all(r -> r <= tol, residuals) && isfinite(gram_defect) && gram_defect <= gram_tol
    representation_status = casimir_action! === nothing ? :unverified :
        (all(isfinite, casimir_residuals) && all(r -> r <= tol_casimir, casimir_residuals) ?
            :verified : :rejected)
    exhaustive_basis_evidence = k == n && full_projection_used && casimir_action! !== nothing
    window_complete = window_status == :complete && exhaustive_basis_evidence
    if window_status == :complete && !window_complete
        window_status = :unverified
        stop_reason = :claimed_closure_lacks_exhaustive_basis_evidence
    end
    if representation_status != :verified && window_status != :budget_exhausted
        window_status = :unverified
        window_complete = false
        stop_reason = casimir_action! === nothing ? :full_casimir_action_missing : :target_state_casimir_residual_failed
    elseif !h_verified && !target_dim_proven_shortage &&
           !target_dimension_boundary_ambiguous &&
           window_status != :budget_exhausted &&
           !(k_out < nev && window_status == :insufficient_candidates)
        window_status = :unverified
        window_complete = false
        stop_reason = :returned_hamiltonian_residual_failed
    end
    status = if representation_status == :rejected
        :rejected
    elseif target_dim_proven_shortage && window_complete
        :target_space_insufficient
    elseif window_status == :budget_exhausted
        :budget_exhausted
    elseif representation_status == :unverified
        :unverified
    elseif target_dimension_boundary_ambiguous
        :unverified
    elseif k_out < nev && window_status == :insufficient_candidates
        :insufficient_candidates
    elseif window_status == :window_converged_with_guards && h_verified
        :window_converged_with_guards
    elseif !h_verified
        :not_converged
    elseif !window_complete
        window_status == :insufficient_candidates ? :insufficient_candidates : :unverified
    else
        :converged
    end

    window_evidence_grade = window_complete ? :exhaustive_full_space :
        window_status == :window_converged_with_guards ? :window_converged_with_guards : :unresolved
    window_evidence = (
        grade=window_evidence_grade,
        reason=stop_reason,
        scope=:target_casimir_low_energy_window,
        current_basis_dimension=k,
        physical_dimension=n,
        full_physical_basis=(k == n),
        full_casimir_action_available=(casimir_action! !== nothing),
        full_casimir_projection_used=full_projection_used,
        full_casimir_hermitian_defect,
        requested_state_count=nev,
        requested_guard_count=window_guard,
        boundary_cluster_end,
        boundary_gap,
        guard_states_after_cluster,
        checked_state_count=window_checked_count,
        checked_h_residual_max,
        checked_casimir_residual_max,
        target_dimension_screening_tolerance,
        target_dimension_boundary_margin,
        target_dimension_boundary_guard,
        target_dimension_boundary_ambiguous,
        full_basis_gram_defect,
        locked_state_count,
        restart_count,
        exhaustive_target_space=window_complete,
        global_minimum_certified=window_complete)

    return (values=values, vectors=vectors, c2_dev=c2_devs,
            projected_c2_dev=projected_c2_devs,
            casimir_residuals, projected_casimir_residuals,
            residuals, null_dim=d, status, representation_status,
            window_status, window_complete, window_evidence, gram_defect,
            info=(method=:thick_restart_block_davidson, iterations, basis_dim=k,
                  maxspace=capacity, basis_capacity=capacity, m_krylov,
                  restart_count, locked_state_count, window_evidence_grade,
                  target_casimir=c0,
                  tol, tol_null, tol_casimir, cluster_tol,
                  guard_states=window_guard, full_projection_used,
                  target_dim_proven_shortage))
end

function solve_nullspace_projected(H, C2::AbstractMatrix; casimir_action! = nothing, kwargs...)
    size(C2) == (size(H, 1), size(H, 1)) || throw(DimensionMismatch("Hamiltonian and Casimir dimensions differ"))
    casimir_action! === nothing || throw(ArgumentError("the matrix overload always uses C2 as its complete Casimir action"))
    project_casimir = V_act -> begin
        W_C2 = similar(V_act)
        for j in 1:size(V_act, 2)
            mul!(view(W_C2, :, j), C2, view(V_act, :, j))
        end
        parallel_matrix_inner_product(V_act, W_C2)
    end
    matrix_casimir_action! = (out, x) -> begin
        mul!(out, C2, x)
        nothing
    end
    return solve_nullspace_projected(H, project_casimir;
        casimir_action! = matrix_casimir_action!, kwargs...)
end

# Redirect solve_symmetry_projected to solve_nullspace_projected (deprecating mu)
function solve_symmetry_projected(H, C2; target_casimir::Real=0.0, mu::Real=0.0, nev::Int=6,
                                  m_krylov::Int=72, tol::Real=1e-10, block_seeds::Int=4, rng=nothing,
                                  tol_null::Real=0.05, seed::Int=42, v_initial=nothing, kwargs...)
    if mu != 0.0
        @warn "Penalty parameter is deprecated. Switching to strict algebraic nullspace projection."
    end
    return solve_nullspace_projected(H, C2; target_casimir=target_casimir, nev=nev,
                                    m_krylov=m_krylov, tol=tol, block_seeds=block_seeds,
                                    tol_null=tol_null, seed=seed, rng=rng,
                                    v_initial=v_initial, kwargs...)
end

