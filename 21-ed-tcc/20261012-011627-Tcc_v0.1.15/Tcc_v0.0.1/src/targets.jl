# KK target windows on the Tcc library (v0.1.6; replaces n11 production extend_targets.jl).
#
# For every (sA,sB) pair the KK projection of a source block (L = s) needs complete target
# windows in L' in {s-1, s, s+1} up to the highest source energy.  For each target block
# L' = 0..Lmax+1 the run's own window is reused when it is provably complete up to the
# required energy; otherwise the lowest window is solved with growing k (exchange-parity
# sectors on diagonal blocks), re-checked with an independent seed (energies and subspace),
# C2 resolved inside numerically degenerate clusters, and checkpointed atomically.
# Same acceptance rules as the frozen implementation (frontier_status / requests).

"""States requested per attempt: initial, then x1.5 (at least +8) up to cap (frozen rule)."""
function target_requests(initial::Int, cap::Int, dim::Int)
    out = Int[]; n = min(initial, dim)
    while true
        push!(out, n); n >= min(cap, dim) && break
        n = min(cap, dim, max(n + 8, ceil(Int, 1.5n)))
    end
    unique(out)
end

"""Energy up to which a sector window is complete (Inf: whole sector; -Inf: cut inside a cluster)."""
function sector_frontier(E::AbstractVector, dim::Int; guard=1e-5)
    isempty(E) && return dim == 0 ? Inf : -Inf
    length(E) == dim && return Inf
    length(E) > 1 && E[end] - E[end-1] > guard ? E[end] : -Inf
end

"""Frontier of a (possibly parity-resolved) window: minimum over its sectors."""
function window_frontier(E, parity, sector_dims::Dict{Int,Int}; guard=1e-5)
    minimum(sector_frontier(sort(E[parity .== s]), n; guard) for (s, n) in sector_dims; init=Inf)
end

"""Rotate each numerically degenerate cluster so that C2 is diagonal inside it."""
function resolve_c2!(E, V, parity, C; tol=1e-7, workers=Threads.nthreads(), frozen=nothing, H=nothing)
    # frozen (v0.1.14): columns kept from a prior window; clusters made only of frozen columns are
    # left bit-identical (they were resolved when that window was written)
    i = 1
    while i <= length(E)
        j = i
        while j < length(E) && E[j+1] - E[i] <= tol; j += 1; end
        if j > i
            for s in unique(parity[i:j])                       # never mix exchange parities
                idx = [k for k in i:j if parity[k] == s]; length(idx) < 2 && continue
                frozen !== nothing && all(frozen[idx]) && continue
                W = V[:, idx]; CW = zeros(size(W))
                tcc_mul_block!(CW, C, W, matvec_plan(C; workers); workers)
                U = eigen(Hermitian(W' * CW)).vectors; V[:, idx] = W * U
            end
        end
        i = j + 1
    end
    H === nothing || polish_c2!(E, V, parity, H, C; workers)
    V
end

"""
    polish_c2!(E, V, parity, H, C; window=1e-3, trigger=1e-7) -> number of polished groups

v0.1.15: accidental near-degeneracies between different SO(5) irreps (N9 (0,0) L4: C2 = 5 and 14
states 1.8e-5 apart) leave converged eigenvectors mixed at the Lanczos tolerance (mixing ~ r/gap,
C2 residual 1.3e-6).  For every column whose C2 residual exceeds `trigger`, the same-parity states
within `window` in energy are rotated jointly: C2 is diagonalised in their span, then H inside each
C2 eigenspace (Rayleigh-Ritz).  Energies are replaced by the Ritz values (changes ~1e-12); columns
outside such groups are untouched.
"""
function polish_c2!(E, V, parity, H, C; window=1e-3, trigger=1e-7, workers=Threads.nthreads())
    isempty(E) && return 0
    _, rc = post_c(C, V; workers)
    done = falses(length(E)); ngroups = 0
    for i in sortperm(rc; rev=true)
        (rc[i] <= trigger || done[i]) && continue
        idx = [j for j in eachindex(E) if parity[j] == parity[i] && abs(E[j] - E[i]) < window]
        length(idx) < 2 && continue
        W = V[:, idx]; CW = zeros(size(W)); tcc_mul_block!(CW, C, W, matvec_plan(C; workers); workers)
        F = eigen(Hermitian((W' * CW + CW' * W) / 2)); U = W * F.vectors
        groups = Vector{Int}[]                              # clusters of C2 eigenvalues
        for (k, c) in enumerate(F.values)
            isempty(groups) || abs(c - F.values[last(groups)[1]]) > 1e-6 ? push!(groups, [k]) : push!(last(groups), k)
        end
        newV = Vector{Float64}[]; newE = Float64[]
        for gk in groups
            Ug = U[:, gk]; HU = zeros(size(Ug)); tcc_mul_block!(HU, H, Ug, matvec_plan(H; workers); workers)
            G = eigen(Hermitian((Ug' * HU + HU' * Ug) / 2)); R = Ug * G.vectors
            append!(newE, G.values); append!(newV, [R[:, q] for q in axes(R, 2)])
        end
        o = sortperm(newE); ix = sort(idx; by=j -> E[j])
        for (q, j) in enumerate(ix); E[j] = newE[o[q]]; V[:, j] = newV[o[q]]; end
        done[idx] .= true; ngroups += 1
    end
    ngroups
end

_parity_set(p) = p == "plus" ? (1,) : p == "minus" ? (-1,) : p == "both" ? (1, -1) : error("target parity must be both | plus | minus")

function _target_window(H, cp, a, b, k::Int, seed::Int, useX::Bool, act::Int, tol; parity="both", prior=nothing)
    # prior (v0.1.14): an existing window (energy, parity, full-D vectors, optional `frozen` mask of
    # columns already C2-resolved); its columns are kept bit-identical and each sector only computes
    # the states that follow them (lowest_deflated).  Returned `frozen`: resolved prior columns.
    D = cp.dim
    secs = if useX && a == b
        perm, sgn = exchange_map(cp)
        [(s, ExchangeSector(perm, sgn, s)) for s in _parity_set(parity)]
    else
        [(0, nothing)]
    end
    E = Float64[]; P = Int[]; vecs = Vector{Float64}[]; dims = Dict{Int,Int}(); old = Bool[]
    for (s, x) in secs
        n = x === nothing ? D : length(x); dims[s] = n; n == 0 && continue
        f = x === nothing ? (v -> *(H, v; num_th=act)) : reduced_action(H, x; num_th=act)
        oc = prior === nothing ? Int[] : findall(==(s), prior.parity)
        for c in oc
            push!(E, prior.energy[c]); push!(P, s); push!(vecs, prior.vectors[:, c])
            push!(old, hasproperty(prior, :frozen) && prior.frozen[c])
        end
        kadd = k - length(oc); kadd <= 0 && continue
        e, V = if isempty(oc)
            lowest(f, n, k, seed + 7(s + 1); tol)[1:2]
        else
            V0 = zeros(n, length(oc))
            for (j, c) in enumerate(oc)
                x === nothing ? (V0[:, j] .= prior.vectors[:, c]) : sector_reduce!(view(V0, :, j), x, prior.vectors[:, c])
            end
            r = lowest_deflated(f, n, kadd, V0, seed + 7(s + 1) + 104729; tol, Eref=prior.energy[oc])
            !isempty(r[1]) && minimum(r[1]) < maximum(prior.energy[oc]) - 1e-8 &&
                error("target window sector $s: a deflated state lies below the prior window")
            r[1:2]
        end
        for (i, v) in enumerate(V)
            push!(E, e[i]); push!(P, s); push!(vecs, x === nothing ? v : sector_expand!(zeros(D), x, v)); push!(old, false)
        end
    end
    o = sortperm(E)
    (energy=E[o], parity=P[o], vectors=isempty(vecs) ? zeros(D, 0) : reduce(hcat, vecs[o]), sector_dims=dims, frozen=old[o])
end

"""
    extend_targets(cfg) -> Dict(key => status)

cfg: N, g, out (run_spectrum directory: blocks/*/eig.ckpt, result.ckpt), pairs (default: every pair
of the run), lmax (largest source L, default 2), initial_nev (default 12), max_nev (default 100),
guard (1e-5), independent_check (true), exchange (true), native, action, tile, tol, and the
segment source of the run (segment_checkpoint, or out/segment_spaces.ckpt).
Writes out/targets/s{a}_s{b}_L{l}.ckpt.
"""
function extend_targets(cfg)
    N = cfg["N"]; g = cfg["g"]; out = cfg["out"]; lmax = get(cfg, "lmax", 2)
    guard = get(cfg, "guard", 1e-5); tol = get(cfg, "tol", 1e-10)
    init = get(cfg, "initial_nev", 12); cap = get(cfg, "max_nev", 100)
    useX = get(cfg, "exchange", true); native = get(cfg, "native", 8); action = get(cfg, "action", 64)
    st = Stage(joinpath(out, "stages_targets.tsv")); FuzzifiED.NumThreads = native
    seg = get(cfg, "segment_checkpoint", "")
    split = joinpath(out, "segment_split")
    store = (get(cfg, "residency", "all") != "all" && isdir(joinpath(split, "space_2"))) ? SpaceStore(split) : nothing
    spaces, basis_sha = if store !== nothing
        (nothing, _checked_load(joinpath(split, "bases")).source_sha)
    elseif isempty(seg)
        own = joinpath(out, "segment_spaces.ckpt")
        (_checked_load(own).spaces, strip(read(joinpath(own, "sha256.txt"), String)))
    else
        s = load_segment_spaces(seg); (s.spaces, s.sha)
    end
    tpl = hamiltonian_template(N)
    lib = SegLibrary(builder=:tiled, tile_width=get(cfg, "tile", 64), workers=get(cfg, "workers", Threads.nthreads()),
                     opmat_threads=native)
    blockdir(a, b, l) = joinpath(out, "blocks", "s$(a)_s$(b)_L$(l)")
    pairs = get(cfg, "pairs", nothing)
    pairs === nothing && (pairs = unique([(parse(Int, m[1]), parse(Int, m[2])) for m in
                                          (match(r"^s(\d)_s(\d)_L\d$", d) for d in readdir(joinpath(out, "blocks"))) if m !== nothing]))
    status = Dict{String,Any}()
    nbrs(s) = s == 0 ? [1] : [s - 1, s, s + 1]
    for (a, b) in sort(collect(pairs))
        win = Dict{Int,Any}()
        for s in 0:lmax
            isdir(joinpath(blockdir(a, b, s), "eig.ckpt")) || continue
            e = _checked_load(joinpath(blockdir(a, b, s), "eig.ckpt"))
            e.basis_sha == basis_sha || error("block $(a)$(b)L$s was computed in another segment basis")
            win[s] = e
        end
        required = Dict(l => maximum((maximum(win[s].energy; init=-Inf) for s in keys(win) if l in nbrs(s)); init=-Inf) for l in 0:lmax+1)
        if store !== nothing                         # residency pair/minimal: <= 2 spaces resident
            for s in collect(keys(store.live)); s in (a, b) || dropspace!(store, lib, s); end
        end
        ss = store === nothing ? [spaces[a+1], spaces[b+1]] : [getspace!(store, a), getspace!(store, b)]
        sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
        for l in 0:lmax+1
            key = "s$(a)_s$(b)_L$(l)"; dest = joinpath(out, "targets", key * ".ckpt")
            need = required[l]
            prev = nothing                                  # window to deflate from (v0.1.14)
            if isdir(dest)
                t = _checked_load(dest)
                # still complete for the (possibly enlarged) source windows -> keep it
                if t.status in ("empty_block",) || t.frontier > need + guard || need == -Inf
                    status[key] = "exists"; continue
                end
                # a guarded window was C2-resolved when written: its columns stay frozen
                isempty(t.energy) || (prev = (energy=t.energy, parity=t.parity, vectors=t.vectors,
                                             frozen=fill(t.status == "guarded_lowest_window", length(t.energy)), src=string(t.status)))
                status[key] = "extending"
            end
            cp = BuildCompSpace(ss, [2N, 0, 0], 2l); D = cp.dim
            supersede!() = isdir(dest) && (n0 = length(_checked_load(dest).energy);       # never deleted
                                            d2 = joinpath(out, "targets", "$key.k$(n0).ckpt"); n1 = 1;
                                            while ispath(d2); d2 = joinpath(out, "targets", "$key.k$(n0).ckpt.$n1"); n1 += 1; end;
                                            mv(dest, d2))
            if D == 0 || need == -Inf
                supersede!()
                _atomic_save(dest, (key=key, N=N, g=g, dim=D, energy=Float64[], parity=Int[], vectors=zeros(D, 0),
                                    c2=Float64[], rh=Float64[], rc=Float64[], required_energy=need, frontier=Inf,
                                    status=D == 0 ? "empty_block" : "no_source", basis_sha=basis_sha))
                status[key] = D == 0 ? "empty_block" : "no_source"; continue
            end
            H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=action), tpl, g), fH)
            C = absorb!(BuildCompOperator(cp, tpl.c2, sC; num_th=action), fC)
            # v0.1.12: target_parity restricts diagonal targets to one exchange sector (e.g. the singlet
            # tower lives in X = +1 of (0,0)); the window frontier is then taken over that sector only.
            tpar = get(cfg, "target_parity", "both")
            secdims = useX && a == b ? (p = exchange_map(cp); Dict(s => length(ExchangeSector(p[1], p[2], s)) for s in _parity_set(tpar))) : Dict(0 => D)
            # 1. reuse the run's window when it is complete up to the requirement
            if haskey(win, l)
                e = win[l]
                keep = [i for i in eachindex(e.parity) if haskey(secdims, e.parity[i])]
                e = (energy=e.energy[keep], parity=e.parity[keep], vectors=e.vectors[:, keep])
                fr = window_frontier(e.energy, e.parity, secdims; guard)
                if fr > need + guard
                    c2, rc = post_c(C, e.vectors; workers=action); rh = post_h(H, e.vectors, e.energy; workers=action)
                    supersede!()
                    _atomic_save(dest, (key=key, N=N, g=g, dim=D, energy=e.energy, parity=e.parity, vectors=e.vectors,
                                        c2=c2, rh=rh, rc=rc, required_energy=need, frontier=fr, status="reused_run_window",
                                        basis_sha=basis_sha))
                    status[key] = "reused_run_window"; continue
                end
            end
            if haskey(win, l)
                e = win[l]; keep = [i for i in eachindex(e.parity) if haskey(secdims, e.parity[i])]
                # the run window replaces the old target only when it is its own lineage (reused run window:
                # the extended run block keeps those vectors bit-identical); a guarded target keeps its own
                if prev === nothing || (prev.src == "reused_run_window" && length(keep) > length(prev.energy))
                    prev = (energy=e.energy[keep], parity=e.parity[keep], vectors=e.vectors[:, keep],
                            frozen=falses(length(keep)), src="run_window")
                end
            end
            # 2. fresh lowest windows with growing k, independent re-check.
            # v0.1.13: every attempt is checkpointed (failed attempts: energies only; the accepted attempt
            # with its vectors until the final target is written), as is the independent check, so an
            # interrupted job resumes at the next untried k instead of restarting the block.
            # v0.1.14: each attempt is deflated from the previous one (its vectors are kept, only the
            # following states are solved); the latest failed attempt keeps its vectors, older ones
            # are reduced to energies.
            closed = false
            adir = joinpath(out, "targets", "attempts", key)
            pcount(p) = p === nothing ? 0 : maximum((count(==(s), p.parity) for s in keys(secdims)); init=0)
            lastap = ""
            for k in target_requests(init, cap, maximum(values(secdims)))
                k <= pcount(prev) && continue                # the prior window already holds k per sector
                ap = joinpath(adir, "k$k.ckpt")
                w = if isdir(ap)
                    x = _checked_load(ap)
                    if !x.passed                             # tried and too small: deflate the next k from it
                        hasproperty(x, :vectors) && (prev = (energy=x.energy, parity=x.parity, vectors=x.vectors,
                                                               frozen=x.frozen, src="attempt"); lastap = ap)
                        continue
                    end
                    x
                else
                    y = stage!(st, "target_$(key)_k$k"; detail="D=$D need=$need prior=$(pcount(prev))") do
                        _target_window(H, cp, a, b, k, 71231 + 100a + 10b + l, useX, action, tol; parity=tpar, prior=prev)
                    end
                    fry = window_frontier(y.energy, y.parity, secdims; guard)
                    _atomic_save(ap, (k=k, energy=y.energy, parity=y.parity, frontier=fry, passed=fry > need + guard, vectors=y.vectors,
                                      frozen=y.frozen))
                    if !isempty(lastap)          # its vectors now live in this attempt: keep only its energies
                        z = _checked_load(lastap); rm(lastap; recursive=true, force=true)
                        _atomic_save(lastap, (k=z.k, energy=z.energy, parity=z.parity, frontier=z.frontier, passed=false))
                    end
                    lastap = ap
                    if !(fry > need + guard)
                        prev = (energy=y.energy, parity=y.parity, vectors=y.vectors, frozen=y.frozen, src="attempt"); continue
                    end
                    y
                end
                fr = window_frontier(w.energy, w.parity, secdims; guard)
                ind = Dict{Symbol,Any}()
                if get(cfg, "independent_check", true)
                    cpth = joinpath(adir, "check_k$k.ckpt")
                    chk = if isdir(cpth)
                        _checked_load(cpth)
                    else
                        kc = pcount(w)                    # fresh, undeflated solve with as many states per sector
                        v = stage!(st, "target_$(key)_check"; detail="k=$kc") do
                            _target_window(H, cp, a, b, kc, 99871 + 100a + 10b + l, useX, action, tol; parity=tpar)
                        end
                        de = 0.0; sv = 1.0
                        for sct in keys(secdims)             # compare sector by sector
                            iw = findall(==(sct), w.parity); iv = findall(==(sct), v.parity); m = length(iw)
                            m == 0 && continue
                            if length(iv) < m; de = Inf; sv = 0.0; break; end
                            de = max(de, maximum(abs.(v.energy[iv[1:m]] - w.energy[iw])))
                            sv = min(sv, minimum(svdvals(v.vectors[:, iv[1:m]]' * w.vectors[:, iw])))
                        end
                        x = (k=k, energy=v.energy, max_energy_difference=de, min_singular_value=sv)
                        _atomic_save(cpth, x); x
                    end
                    chk.max_energy_difference <= 1e-7 || error("independent lowest-window mismatch in $key")
                    chk.min_singular_value >= 1 - 1e-5 || error("independent lowest-window subspace mismatch in $key")
                    ind[:independent_min_singular_value] = chk.min_singular_value
                end
                V = resolve_c2!(w.energy, copy(w.vectors), w.parity, C; workers=action,
                                frozen=hasproperty(w, :frozen) ? w.frozen : nothing, H=H)
                c2, rc = post_c(C, V; workers=action); rh = post_h(H, V, w.energy; workers=action)
                maximum(rh; init=0.0) <= 1e-6 && maximum(rc; init=0.0) <= 1e-6 ||
                    error("H/C2 residual failure in $key: max H residual $(maximum(rh; init=0.0)), max C2 residual $(maximum(rc; init=0.0))")
                supersede!()
                _atomic_save(dest, merge((key=key, N=N, g=g, dim=D, energy=w.energy, parity=w.parity, vectors=V, c2=c2, rh=rh,
                                          rc=rc, required_energy=need, frontier=fr, status="guarded_lowest_window", requested=k,
                                          basis_sha=basis_sha), NamedTuple(ind)))
                rm(ap; recursive=true, force=true)          # vectors now live in the final target checkpoint
                status[key] = "solved_k$k"; closed = true; break
            end
            closed || error("INCOMPLETE_TARGET_WINDOW $key: cap $cap reached (raise max_nev)")
            H = nothing; C = nothing; GC.gc(false)
        end
        store === nothing && for s in unique((a, b)); release!(lib, spaces[s+1]); end
    end
    store === nothing || for s in collect(keys(store.live)); dropspace!(store, lib, s); end
    status
end
