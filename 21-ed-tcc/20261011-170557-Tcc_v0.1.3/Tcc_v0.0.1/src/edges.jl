# Matrix-element "edges" for KK and OPE (Tcc v0.0.1).
#
# An edge (source block L_i -> target block L_f, local operator candidates t_1..t_n of rank r)
# produces exactly the arrays the v0.0.5 / n11 pipelines store:
#   overlaps[p][:, j] = T' * (O_p * S[:, j])      image_gram[p, q, j] = <O_p S_j, O_q S_j>
# Differences from the frozen implementation are only in how the same numbers are produced:
#   * segment operators come from the shared SegLibrary (no rebuild per edge / per term),
#   * each O_p acts on a block of source columns at once (tcc_mul_block!),
#   * source columns are processed in chunks to bound image memory (Dt * chunk * 8 bytes per term).

"""Rank-`rank` Gamma^2 density insertion used by the OPE pipeline (n_A - n_B component)."""
function gamma2_terms(N::Int, rank::Int)
    n = FuzzifiED.AngModes(GetDensityObs(N, 2, Matrix{Int}(I, 2, 2); norm_r2=Float64(N)))
    part = FilterL2(n, rank); q = [0, 0, 0]
    [SingleSegCouple(2, 1, part, 2rank, q) - SingleSegCouple(2, 2, part, 2rank, q)]
end

"""
    kk_terms(N; cache="")

KK generator candidates (density^2, symplectic pair^2) of rank 1.  With `cache` a directory,
the CoupleDecomps are stored once per (N, ZhouGenerator source, FuzzifiED source tree, Julia
version) and reloaded (v0.1.3: 23/38/85 s at N = 10/11/12 become a file read).
"""
function kk_terms(N::Int; cache::AbstractString="")
    build() = (c = ZhouGenerator.generator_candidates(N); [c.density_squared, c.symplectic_pair_squared])
    isempty(cache) && return build()
    key = bytes2hex(sha256(string("kk_terms-v1|N=", N, "|gen=", file_digest(joinpath(@__DIR__, "ZhouGenerator.jl")),
                                  "|fz=", tree_digest(dirname(pathof(FuzzifiED))), "|jl=", VERSION)))
    dir = joinpath(cache, "kk_terms_N$(N)_$(key[1:16])")
    isdir(dir) && return _checked_load(dir).terms
    t = build()
    try
        _atomic_save(dir, (key=key, N=N, terms=t))
    catch err
        isdir(dir) || rethrow()      # a concurrent writer won the race: fine
    end
    t
end

function edge_arrays(lib::SegLibrary, ss::AbstractVector, sp, tp, terms, ltot2::Int,
                     S::AbstractMatrix{Float64}, T::AbstractMatrix{Float64};
                     workers::Int=Threads.nthreads(), chunk::Int=size(S, 2), st=nothing)
    tm(f, label) = st === nothing ? f() : stage!(f, st, label)
    sgs = tm("edge_segops") do; [segops_shared!(lib, ss, t) for t in terms]; end
    ops = tm("edge_assembly") do
        [absorb!(BuildCompOperator(sp, tp, t, sg, ltot2; disp_std=false, num_th=workers), fac)
         for (t, (sg, fac)) in zip(terms, sgs)]
    end
    plans = [matvec_plan(op; workers=workers, granularity=1) for op in ops]
    nS = size(S, 2); nT = size(T, 2); np = length(ops)
    Ms = [zeros(nT, nS) for _ in 1:np]; G = zeros(np, np, nS)
    nb0 = BLAS.get_num_threads()
    for c0 in 1:chunk:nS
        cols = c0:min(c0 + chunk - 1, nS)
        Xs = Matrix(view(S, :, cols))
        Ys = tm("edge_action_$(first(cols))") do
            [tcc_mul_block!(zeros(tp.dim, length(cols)), op, Xs, pl; workers) for (op, pl) in zip(ops, plans)]
        end
        BLAS.set_num_threads(min(32, Threads.nthreads()))
        tm("edge_projection_$(first(cols))") do
            for p in 1:np
                mul!(view(Ms[p], :, cols), transpose(T), Ys[p])
                for q in 1:np, (k, j) in enumerate(cols)
                    G[p, q, j] = dot(view(Ys[p], :, k), view(Ys[q], :, k))
                end
            end
        end
        BLAS.set_num_threads(nb0)
    end
    (overlaps=Ms, image_gram=G)
end

"""Frozen reference: per-edge BuildSegOperators and one source vector at a time (v0.0.5 tuned_postprocess)."""
function edge_arrays_reference(ss::AbstractVector, sp, tp, terms, ltot2::Int,
                               S::AbstractMatrix{Float64}, T::AbstractMatrix{Float64};
                               native::Int=8, action::Int=64, st=nothing)
    tm(f, label) = st === nothing ? f() : stage!(f, st, label)
    ops = tm("ref_edge_build") do
        [BuildCompOperator(sp, tp, t, BuildSegOperators(ss, t; num_th=native), ltot2; disp_std=false, num_th=native) for t in terms]
    end
    np = length(ops); nS = size(S, 2)
    Ms = [zeros(size(T, 2), nS) for _ in 1:np]; G = zeros(np, np, nS)
    tm("ref_edge_actions") do
        for j in 1:nS
            imgs = [*(op, S[:, j]; num_th=action) for op in ops]
            for p in 1:np
                Ms[p][:, j] = T' * imgs[p]
                for q in 1:np; G[p, q, j] = dot(imgs[p], imgs[q]); end
            end
        end
    end
    (overlaps=Ms, image_gram=G)
end
