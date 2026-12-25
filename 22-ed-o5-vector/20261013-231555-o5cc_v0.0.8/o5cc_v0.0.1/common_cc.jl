# Shared helpers for the o5cc_v0.0.1 tests.  Frozen o5_v0.0.2/4/6 code is included unchanged.
include(joinpath(@__DIR__, "..", "o5_v0.0.6", "common.jl"))
include(joinpath(@__DIR__, "symmetry.jl"))
using .O5ccSymmetry

function cc_setup!(threads)
    FuzzifiED.ElementType = Float64; FuzzifiED.NumThreads = threads
    FuzzifiED.SilentStd = true; FuzzifiED.ObsMomIncr = true; BLAS.set_num_threads(1)
end

const CHANNELS = (  # name, L, q1, q2, p, C2 target, target count
    ("vacuum_S", 0, 0, 0, 0, 0.0, 2), ("phi", 0, 1, 0, 1, 2.0, 1), ("T2", 0, 2, 0, 0, 5.0, 1),
    ("J", 1, 1, 1, 0, 3.0, 1), ("stress", 2, 0, 0, 0, 0.0, 1), ("dphi", 1, 1, 0, 1, 2.0, 1),
    ("dS", 1, 0, 0, 0, 0.0, 1), ("dT2", 1, 2, 0, 0, 5.0, 1), ("ddphi", 2, 1, 0, 1, 2.0, 1))

"""(space, H action, C2 action, timings, sizes) of one block; y1/y2/nothing select reflection sectors."""
function cc_block(n, L, q1, q2, p; y1=nothing, y2=nothing, workers=Threads.nthreads(), native=workers, casimir=true)
    tb = @elapsed seg = build_reflected_segments(n; L, q1, q2, parity=p, y1, y2, num_th=native)
    space = build_reflected_space(seg)
    model = build_model(n)
    th = @elapsed (H, hs) = make_action(space, model.hamiltonian; workers, native_threads=native)
    C = nothing; tc = 0.0; cs = nothing
    if casimir
        tc = @elapsed (C, cs) = make_action(space, build_casimir(n).couplings; workers, native_threads=native)
    end
    (; space, seg, H, C, dim=space.dim, t_basis=tb, t_H=th, t_C=tc,
       bytes_H=Base.summarysize(H), bytes_C=C === nothing ? 0 : Base.summarysize(C),
       tasks_H=length((H isa O5ThreadedAction.ThreadedAction ? H.prepared : H).tasks))
end

"""Baseline o5_v0.0.4/6 block (no reflection code path at all)."""
function cc_baseline(n, L, q1, q2, p; workers=Threads.nthreads(), native=workers, casimir=true)
    tb = @elapsed seg = build_pruned_segments(n; L, q1, q2, parity=p, num_th=native)
    space = build_pruned_space(seg)
    model = build_model(n)
    th = @elapsed (H, _) = make_action(space, model.hamiltonian; workers, native_threads=native)
    C = nothing; tc = 0.0
    casimir && (tc = @elapsed (C, _) = make_action(space, build_casimir(n).couplings; workers, native_threads=native))
    (; space, H, C, dim=space.dim, t_basis=tb, t_H=th, t_C=tc,
       bytes_H=Base.summarysize(H), bytes_C=C === nothing ? 0 : Base.summarysize(C),
       tasks_H=length((H isa O5ThreadedAction.ThreadedAction ? H.prepared : H).tasks))
end

function cc_dense(action, d)
    M = Matrix{Float64}(undef, d, d); x = zeros(d)
    for j in 1:d
        x[j] = 1; mul!(view(M, :, j), action, x); x[j] = 0
    end
    M
end

"""Full dense spectrum with C2 labels (C2 diagonalised inside every energy cluster)."""
function cc_dense_spectrum(H, C, d)
    Hm = cc_dense(H, d); herr = norm(Hm - Hm') / max(1, norm(Hm))
    F = eigen(Symmetric((Hm + Hm') / 2)); E = F.values; V = F.vectors
    c2 = zeros(length(E))
    if C !== nothing
        Cm = cc_dense(C, d)
        for g in energy_clusters(E; tol=1e-8)
            P = V[:, g]' * Cm * V[:, g]
            c2[g] = eigvals(Symmetric((P + P') / 2))
        end
    end
    (; E, c2, herr)
end

"""x -> H x + lambda (C - c) x."""
struct PenaltyAction{A,B}
    H::A
    C::B
    lambda::Float64
    c::Float64
    tmp::Vector{Float64}
end
PenaltyAction(H, C, lambda, c) = PenaltyAction(H, C, Float64(lambda), Float64(c), zeros(size(H, 1)))
Base.size(a::PenaltyAction) = size(a.H); Base.size(a::PenaltyAction, k::Int) = size(a.H, k)
Base.eltype(::PenaltyAction) = Float64
function LinearAlgebra.mul!(y::AbstractVector{Float64}, a::PenaltyAction, x::AbstractVector{Float64})
    mul!(y, a.H, x); mul!(a.tmp, a.C, x)
    l = a.lambda; c = a.c
    @inbounds @simd for i in eachindex(y); y[i] += l * (a.tmp[i] - c * x[i]); end
    y
end
(a::PenaltyAction)(x::AbstractVector) = mul!(similar(x), a, x)

cc_krylovdim(k) = k <= 90 ? min(max(2k, k + 10), 100) : k + max(30, k ÷ 2)   # Tcc rule

"""Ordinary (single-vector) Lanczos, lowest k; counts operator applications."""
function cc_lanczos(A, d, k; seed=1, tol=1e-10, maxiter=500)
    calls = Ref(0)
    f(x) = (calls[] += 1; A(x))
    alg = KrylovKit.Lanczos(krylovdim=min(d, cc_krylovdim(k)), tol=tol, maxiter=maxiter, verbosity=0)
    t = @elapsed (E, V, info) = KrylovKit.eigsolve(f, normalize(randn(MersenneTwister(seed), d)), k, :SR, alg)
    info.converged >= k || error("Lanczos converged $(info.converged) < $k")
    o = sortperm(E)[1:k]
    (; E=E[o], V=hcat(V[o]...), calls=calls[], seconds=t, converged=info.converged)
end

"""o5_v0.0.6-style BlockLanczos for the lowest `want` states."""
function cc_block_lanczos(A, d, want; blocksize=24, ncv=192, seed=20261036, tol=1e-10, maxiter=800)
    calls = Ref(0)
    f(x) = (calls[] += 1; A(x))
    b = min(blocksize, d); ncv = min(d, max(ncv, want + 2b))
    rng = MersenneTwister(seed)
    init = KrylovKit.Block([randn(rng, d) for _ in 1:b])
    alg = KrylovKit.BlockLanczos(tol=tol, krylovdim=ncv, maxiter=maxiter, verbosity=0)
    t = @elapsed (E, V, info) = KrylovKit.eigsolve(f, init, want, :SR, alg)
    info.converged >= want || error("BlockLanczos converged $(info.converged) < $want")
    o = sortperm(E)
    (; E=E[o], V=hcat(V[o]...), calls=calls[], seconds=t, converged=info.converged)
end

"""Residuals and C2 labels of columns V."""
function cc_check(H, C, V, E)
    rh = [norm(H(Vector(V[:, i])) - E[i] * V[:, i]) for i in axes(V, 2)]
    c2 = Float64[]; rc = Float64[]
    if C !== nothing
        for i in axes(V, 2)
            v = Vector(V[:, i]); cv = C(v); c = dot(v, cv)
            push!(c2, c); push!(rc, norm(cv - c * v))
        end
    end
    (; rh, c2, rc, orth=norm(V' * V - I))
end
