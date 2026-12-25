# KK primary projection and OPE insertion edges on Tcc runs (v0.1.7).
#
# Port of the n11 production KK flow (kk/run_kk.jl: make_edge, calibration, classify_edges,
# export_pair) onto Tcc run directories:
#   source windows  = out/blocks/<key>/eig.ckpt (+ result.ckpt C2 labels)
#   target windows  = out/targets/<key>.ckpt (extend_targets)
#   generator edges = edge_arrays on the shared segment-operator library
# The mathematics (C2-preservation check, vacuum calibration with fit_vacuum_generator,
# K^2 = sum_lf (2lf+1)/(2li+1) K'K with strictly lowering mask, thresholds .05/.1/.25/.5,
# CSV exports) is unchanged.  The frozen N=11 legacy-coefficient regression is applied
# when the config provides it (kk.legacy_calibration).

include(joinpath(@__DIR__, "..", "kk", "KKProjection.jl"))   # verbatim n11 module
using .KKProjection: fit_vacuum_generator

_ckpt_sha(path) = strip(read(joinpath(path, "sha256.txt"), String))
_ids(C, c) = findall(x -> abs(x - c) < 1e-5, C)

"""Source window of a run block: energies, vectors, C2 labels and H residual bound."""
function source_window(out, a, b, l; vectors=true)
    d = joinpath(out, "blocks", "s$(a)_s$(b)_L$(l)")
    isdir(joinpath(d, "eig.ckpt")) || return nothing
    e = _checked_load(joinpath(d, "eig.ckpt")); r = _checked_load(joinpath(d, "result.ckpt"))
    rows = sort(r.rows; by=x -> x.energy)
    [x.energy for x in rows] == e.energy || error("eig/result energy order differs in $d")
    (E=e.energy, V=vectors ? e.vectors : nothing, C2=[x.c2 for x in rows], dim=e.dim, parity=e.parity,
     sha=_ckpt_sha(joinpath(d, "eig.ckpt")), max_h=maximum((x.rh for x in rows); init=0.0), basis_sha=e.basis_sha)
end

"""Target window written by extend_targets (nothing when the block is empty or unneeded)."""
function target_window(out, a, b, l; vectors=true)
    p = joinpath(out, "targets", "s$(a)_s$(b)_L$(l).ckpt")
    isdir(p) || return nothing
    t = _checked_load(p)
    isempty(t.energy) && return nothing
    (E=t.energy, V=vectors ? t.vectors : nothing, C2=t.c2, dim=t.dim, frontier=t.frontier, sha=_ckpt_sha(p),
     max_h=maximum(t.rh; init=0.0), basis_sha=t.basis_sha)
end

mutable struct KKContext
    cfg::Dict{String,Any}
    out::String
    N::Int
    spaces::Any
    basis_sha::String
    lib::SegLibrary
    terms::Any
    workers::Int
end

function KKContext(cfg, spaces, basis_sha)
    N = cfg["N"]; native = get(cfg, "native", 8)
    lib = SegLibrary(builder=:tiled, tile_width=get(cfg, "tile", 64), workers=get(cfg, "workers", Threads.nthreads()),
                     opmat_threads=native)
    KKContext(cfg, cfg["out"], N, spaces, basis_sha, lib, kk_terms(N; cache=get(cfg, "kk_cache", "")),
              get(cfg, "action", Threads.nthreads()))
end

"""Generator overlaps <T|K_p|S> and image Gram for one (pair, li -> lf) edge (checkpointed)."""
function kk_edge!(ctx::KKContext, a, b, li, lf)
    path = joinpath(ctx.out, "kk", "edges", "s$(a)_s$(b)_L$(li)_to_L$(lf).ckpt")
    S = source_window(ctx.out, a, b, li; vectors=false); T = target_window(ctx.out, a, b, lf; vectors=false)
    (S === nothing || T === nothing) && return nothing
    identity = (source_sha=S.sha, target_sha=T.sha, basis_sha=ctx.basis_sha, tcc=string(TCC_VERSION),
                generator=file_digest(joinpath(@__DIR__, "ZhouGenerator.jl")))
    if isdir(path)
        old = _checked_load(path)
        (old.identity.source_sha, old.identity.target_sha, old.identity.basis_sha) ==
            (identity.source_sha, identity.target_sha, identity.basis_sha) || error("KK edge identity changed: $path")
        return old
    end
    S = source_window(ctx.out, a, b, li); T = target_window(ctx.out, a, b, lf)
    S.basis_sha == T.basis_sha == ctx.basis_sha || error("source/target computed in another segment basis")
    ss = [ctx.spaces[a+1], ctx.spaces[b+1]]
    cs = BuildCompSpace(ss, [2ctx.N, 0, 0], 2li); ct = BuildCompSpace(ss, [2ctx.N, 0, 0], 2lf)
    cs.dim == S.dim && ct.dim == T.dim || error("source/target basis dimensions differ")
    A = edge_arrays(ctx.lib, ss, cs, ct, ctx.terms, 2, S.V, T.V; workers=ctx.workers,
                    chunk=get(ctx.cfg, "kk_chunk", size(S.V, 2)))
    Ms, G = A.overlaps, A.image_gram
    mask = [abs(t - s) > 1e-5 for t in T.C2, s in S.C2]
    all(norm(M .* mask) <= 1e-6 * max(1, norm(M)) for M in Ms) || error("Generator changes C2 in $path")
    e = (identity=identity, a=a, b=b, li=li, lf=lf, source_E=S.E, source_C2=S.C2, target_E=T.E, target_C2=T.C2,
         source_dim=S.dim, target_dim=T.dim, overlaps=Ms, image_gram=G, energy_atol=max(1e-8, 10(S.max_h + T.max_h)),
         target_full=T.frontier == Inf, target_frontier=T.frontier, basis_overlap=li == lf ? T.V' * S.V : zeros(0, 0))
    _atomic_save(path, e); e
end

"""Vacuum calibration of the two generator candidates (frozen n11 rule)."""
function kk_calibration!(ctx::KKContext)
    path = joinpath(ctx.out, "kk", "calibration.ckpt")
    isdir(path) && return _checked_load(path)
    e = kk_edge!(ctx, 0, 0, 0, 1); e === nothing && error("Missing (0,0) L0 -> L1 calibration edge")
    J = source_window(ctx.out, 0, 1, 1; vectors=false); J === nothing && error("Missing (0,1) L1 block for the current")
    sing = _ids(e.source_C2, 0); length(sing) >= 2 || error("Missing S (second singlet) in (0,0) L0")
    v, s = sing[1:2]; js = _ids(J.C2, 3); isempty(js) && error("Missing current (C2=3) in (0,1) L1")
    current = js[argmin(J.E[js])]; alpha = 2 / (J.E[current] - e.source_E[v]); alpha > 0 || error("Invalid energy scale")
    delta = alpha * (e.source_E[s] - e.source_E[v]); ds = _ids(e.target_C2, 0); isempty(ds) && error("Missing descendant")
    descendant = ds[argmin(abs.(e.target_E[ds] .- e.source_E[s] .- 1 / alpha))]
    amplitudes = [M[descendant, s] for M in e.overlaps]; sgn = sign(amplitudes[argmax(abs.(amplitudes))])
    sgn != 0 || error("Zero calibration")
    D = eigen(Hermitian(e.image_gram[:, :, v])); factor = Diagonal(sqrt.(max.(D.values, 0))) * D.vectors'
    fit = fit_vacuum_generator(factor, amplitudes * sgn, sqrt(2delta))
    coefficients = fit.coefficients
    legacy = get(get(ctx.cfg, "kk", Dict()), "legacy_calibration", nothing)
    if legacy !== nothing
        norm(coefficients - legacy["coefficients"]) <= 1e-5 || error("Frozen generator coefficient regression failed")
        abs(alpha - legacy["alpha"]) <= 1e-10 || error("Frozen energy scale regression failed")
        coefficients = Float64.(legacy["coefficients"])
    end
    r = (coefficients=coefficients, alpha=alpha, E0=e.source_E[v], current_sha=J.sha, edge_identity=e.identity,
         vacuum=v, singlet=s, current=current, descendant=descendant,
         descendant_gap_error=alpha * (e.target_E[descendant] - e.source_E[s]) - 1, leakage=fit.leakage,
         calibration_error=fit.calibration_error)
    _atomic_save(path, r); r
end

"""Per-C2 K^2 classification of one source block (frozen n11 classify_edges)."""
function kk_classify(edges, S, li, coeff; threshold=0.25)
    required = li == 0 ? [1] : [li - 1, li, li + 1]
    missing = setdiff(required, [e.lf for e in edges]); result = Any[]
    for c in sort(unique(round.(Int, S.C2)))
        allids = _ids(S.C2, c)
        guarded = isempty(missing) ? [i for i in allids if all(S.E[i] < e.target_frontier - e.energy_atol for e in edges)] : Int[]
        excluded = setdiff(allids, guarded)
        if isempty(guarded)
            push!(result, (C2=c, source_ids=guarded, excluded_ids=excluded, missing_L=missing, status="incomplete",
                           K2=nothing, Q=nothing, energies=nothing)); continue
        end
        K2 = zeros(length(guarded), length(guarded)); emptychannels = Int[]
        for e in edges
            ti = _ids(e.target_C2, c); isempty(ti) && push!(emptychannels, e.lf)
            M = coeff[1] * e.overlaps[1][ti, guarded] + coeff[2] * e.overlaps[2][ti, guarded]
            K = M .* [e.target_E[t] < S.E[s] - e.energy_atol for t in ti, s in guarded]
            K2 .+= (2e.lf + 1) / (2li + 1) * (K' * K)
        end
        F = eigen(Hermitian(K2)); minimum(F.values) >= -1e-8 || error("Negative K2")
        keep = findall(<=(threshold), F.values); Q = F.vectors[:, keep]
        D = eigen(Hermitian(Q' * Diagonal(S.E[guarded]) * Q)); Q = Q * D.vectors
        residual = [norm(Diagonal(S.E[guarded]) * Q[:, i] - D.values[i] * Q[:, i]) for i in eachindex(D.values)]
        push!(result, (C2=c, source_ids=guarded, excluded_ids=excluded, missing_L=missing,
                       status=isempty(excluded) ? "finite_saved_window_complete_K_action" : "partial_source_coverage",
                       K2=K2, k2_values=F.values, Q=Q, energies=D.values, energy_mixing_residual=residual,
                       globally_guarded_empty_target_L=emptychannels, CFT_primary_certified=false))
    end
    result
end

function _csv(path, header, rows)
    io = IOBuffer(); println(io, join(header, ","))
    for row in rows; println(io, join(("\"" * replace(string(x), '"' => "\"\"") * "\"" for x in row), ",")); end
    mkpath(dirname(path)); write(path, String(take!(io)))
end

"""KK for every pair of the run: edges, calibration, classification, CSV exports."""
function run_kk_stage(cfg, spaces, basis_sha)
    ctx = KKContext(cfg, spaces, basis_sha); out = ctx.out; lmax = get(cfg, "lmax", 2)
    thresholds = get(get(cfg, "kk", Dict()), "thresholds", [0.05, 0.1, 0.25, 0.5])
    fit = kk_calibration!(ctx)
    pairs = sort(unique([(parse(Int, m[1]), parse(Int, m[2])) for m in
                         (match(r"^s(\d)_s(\d)_L\d$", d) for d in readdir(joinpath(out, "blocks"))) if m !== nothing]))
    states = Any[]; coverage = Any[]
    for (a, b) in pairs
        for li in 0:lmax
            S = source_window(out, a, b, li; vectors=false); S === nothing && continue
            path = joinpath(out, "kk", "projections", "s$(a)_s$(b)_L$(li).ckpt")
            r = if isdir(path)
                _checked_load(path)
            else
                edges = Any[]
                for lf in (li == 0 ? [1] : [li - 1, li, li + 1])
                    e = kk_edge!(ctx, a, b, li, lf); e === nothing || push!(edges, e)
                end
                tc = [(t, kk_classify(edges, S, li, fit.coefficients; threshold=t)) for t in thresholds]
                x = (a=a, b=b, L=li, source_sha=S.sha, source_E=S.E, source_C2=S.C2, calibration=fit, threshold_channels=tc,
                     edge_identities=[e.identity for e in edges])
                _atomic_save(path, x); x
            end
            for (t, chans) in r.threshold_channels, ch in chans
                push!(coverage, (a, b, li, ch.C2, t, join(ch.source_ids, ";"), join(ch.excluded_ids, ";"), join(ch.missing_L, ";"), ch.status))
                ch.Q === nothing && continue
                for j in axes(ch.Q, 2)
                    push!(states, ("s$(a)_s$(b)", li, ch.C2, j, t, ch.energies[j], fit.alpha * (ch.energies[j] - fit.E0),
                                   dot(ch.Q[:, j], ch.K2 * ch.Q[:, j]), ch.status))
                end
            end
        end
        for s in unique((a, b)); release!(ctx.lib, spaces[s+1]); end
    end
    _csv(joinpath(out, "kk", "projected_states.csv"), ["pair", "L", "C2", "mode", "threshold", "energy", "delta", "K2", "status"], states)
    _csv(joinpath(out, "kk", "channel_coverage.csv"), ["sA", "sB", "L", "C2", "threshold", "source_ids", "excluded_ids", "missing_L", "status"], coverage)
    (calibration=fit, nstates=length(states))
end

"""Gamma^2 density-insertion edges on (0,0) between saved run windows (OPE inputs)."""
function run_ope_stage(cfg, spaces, basis_sha)
    out = cfg["out"]; N = cfg["N"]
    lib = SegLibrary(builder=:tiled, tile_width=get(cfg, "tile", 64), workers=get(cfg, "workers", Threads.nthreads()),
                     opmat_threads=get(cfg, "native", 8))
    edges = get(get(cfg, "ope", Dict()), "edges", [[0, 0, 0], [2, 0, 2]])     # [rank, li, lf] on (0,0)
    ss = [spaces[1], spaces[1]]; done = String[]
    for (rank, li, lf) in edges
        path = joinpath(out, "ope", "edges", "g2_r$(rank)_L$(li)_to_L$(lf).ckpt")
        isdir(path) && (push!(done, basename(path)); continue)
        S = source_window(out, 0, 0, li); T = source_window(out, 0, 0, lf)
        (S === nothing || T === nothing) && continue
        S.basis_sha == T.basis_sha == basis_sha || error("OPE windows computed in another segment basis")
        cs = BuildCompSpace(ss, [2N, 0, 0], 2li); ct = BuildCompSpace(ss, [2N, 0, 0], 2lf)
        A = edge_arrays(lib, ss, cs, ct, gamma2_terms(N, rank), 2rank, S.V, T.V; workers=get(cfg, "action", Threads.nthreads()))
        _atomic_save(path, (rank=rank, li=li, lf=lf, source_sha=S.sha, target_sha=T.sha, source_E=S.E, source_C2=S.C2,
                            target_E=T.E, target_C2=T.C2, overlaps=A.overlaps, image_gram=A.image_gram))
        push!(done, basename(path))
    end
    done
end
