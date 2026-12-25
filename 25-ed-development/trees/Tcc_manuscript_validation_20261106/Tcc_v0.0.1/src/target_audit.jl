# Read-only certification of saved targets. The receipts live outside the input run;
# no target, basis, manifest or solver checkpoint in that run is modified.

function _audit_toml(path, value)
    mkpath(dirname(path)); tmp = path * ".tmp"
    open(io -> TOML.print(io, value), tmp, "w"); mv(tmp, path; force=true)
end

"""Locate a saved target or exact column witnesses for an archived reused-run payload.
This only reads small edge checkpoints; the (potentially large) eig payload is loaded later."""
function _audit_target_input(out, key, a, b, l, basis_sha)
    path = joinpath(out, "targets", key * ".ckpt")
    if isfile(joinpath(path, "payload.jls"))
        return (sha=_ckpt_sha(path), kind="target_checkpoint", path=path, witnesses=String[], edge=nothing)
    end
    ep = joinpath(out, "blocks", key, "eig.ckpt")
    isfile(joinpath(ep, "payload.jls")) || return nothing
    ed = joinpath(out, "kk", "edges"); isdir(ed) || return nothing
    want = isfile(joinpath(path, "sha256.txt")) ? _ckpt_sha(path) : nothing
    witnesses = String[]; ref = nothing
    for f in sort(readdir(ed))
        occursin(Regex("^s$(a)_s$(b)_L[0-9]+_to_L$(l)\\.ckpt\$"), f) || continue
        p = joinpath(ed, f); isfile(joinpath(p, "payload.jls")) || continue
        e = _checked_load(p)
        want === nothing || e.identity.target_sha == want || continue
        e.target_status == "reused_run_window" || continue
        e.identity.basis_sha == basis_sha && e.a == a && e.b == b && e.lf == l || gatefail("archived target witness identity mismatch")
        hasproperty(e, :target_colsha) && length(e.target_colsha) == length(e.target_E) || continue
        if ref === nothing
            ref = e; want = e.identity.target_sha
        else
            all(getproperty(e, k) == getproperty(ref, k) for k in
                (:target_colsha, :target_E, :target_C2, :target_dim, :target_parities, :target_frontier)) ||
                gatefail("conflicting exact witnesses for archived target $key")
        end
        push!(witnesses, f * ":" * _ckpt_sha(p))
    end
    ref === nothing && return nothing
    push!(witnesses, "eig:" * _ckpt_sha(ep))
    (sha=want, kind="exact_reused_run_columns", path=ep, witnesses=witnesses, edge=ref)
end

function _audit_load_target(input, key, N, g, basis_sha, useX, tpar, guard)
    input.kind == "target_checkpoint" && return _checked_load(input.path)
    e = _checked_load(input.path); w = input.edge
    e.N == N && e.g == g && e.basis_sha == basis_sha && e.dim == w.target_dim ||
        gatefail("archived target eig operator mismatch")
    hashes = column_shas(e.vectors); idx = Int[]
    for h in w.target_colsha
        hits = findall(==(h), hashes)
        length(hits) == 1 || gatefail("archived target column has $(length(hits)) exact matches")
        push!(idx, only(hits))
    end
    length(unique(idx)) == length(idx) || gatefail("archived target repeats a source column")
    e.energy[idx] == w.target_E || gatefail("archived target exact column energy mismatch")
    P = e.parity[idx]
    sort(unique(P)) == w.target_parities || gatefail("archived target exchange-sector mismatch")
    # In the usual reused window, retain the matrix itself. Subsetting only when necessary.
    V = idx == collect(eachindex(e.energy)) ? e.vectors : e.vectors[:, idx]
    m = length(idx)
    (key=key, N=N, g=g, dim=e.dim, basis_sha=basis_sha, energy=w.target_E, parity=P, vectors=V,
     c2=w.target_C2, rh=zeros(m), rc=zeros(m), frontier=w.target_frontier, status="reused_run_window",
     colsha=w.target_colsha)
end

"""
    audit_target_windows(cfg; receipt_out, blocks=nothing)

Recompute target completeness from saved vectors with the current convergence and full-H
residual gates. `blocks` optionally selects (sA,sB,L) tuples. Receipt statuses are `pass`,
`no_source`, `missing`, `failed` (a scientific gate), or `error` (an unavailable input/operation).
Only passing receipts with identical inputs/checker are resumed. The source energy cap is
recomputed from cfg.source_delta_max, not inherited from the target's stored requirement.
"""
function audit_target_windows(cfg; receipt_out, blocks=nothing)
    out = _canonical_future(cfg["out"]); receipt_out = _canonical_future(receipt_out)
    _contains_path(out, receipt_out) && error("receipt_out must be outside the input run")
    N = Int(cfg["N"]); g = resolved_g(cfg); lmax = source_lmax(cfg)
    guard = Float64(get(cfg, "guard", 1e-5)); tol = Float64(get(cfg, "tol", 1e-10))
    act = Int(get(cfg, "action", Threads.nthreads())); native = Int(get(cfg, "native", 8))
    chunk = Int(get(cfg, "audit_post_chunk", 4)); useX = get(cfg, "exchange", true)
    tpar = string(get(cfg, "target_parity", "both")); FuzzifiED.NumThreads = native
    selected = blocks === nothing ? nothing : Set(Tuple(Int.(x)) for x in blocks)
    if selected !== nothing
        isempty(selected) && error("at least one audit block must be requested")
        length(selected) == length(blocks) || error("duplicate audit block requests")
        all(x -> length(x) == 3 && 0 <= x[1] <= x[2] <= 2 && 0 <= x[3] <= lmax + 1, selected) ||
            error("audit blocks must be (sA,sB,L), 0 <= sA <= sB <= 2, 0 <= L <= $(lmax + 1)")
    end
    pairs = selected === nothing ? get(cfg, "pairs", unique([(Int(x[1]), Int(x[2])) for x in cfg["blocks"]])) :
                                  unique([(x[1], x[2]) for x in selected])
    expected = selected === nothing ? Set((Int(a), Int(b), l) for (a,b) in pairs for l in 0:lmax+1) : selected
    isempty(expected) && error("audit scope is empty")
    seg = get(cfg, "segment_checkpoint", ""); split = joinpath(out, "segment_split")
    store = (get(cfg, "residency", "all") != "all" && isdir(joinpath(split, "space_2"))) ? SpaceStore(split) : nothing
    basis_sha = store === nothing ? _ckpt_sha(isempty(seg) ? joinpath(out, "segment_spaces.ckpt") : seg) :
                                    _checked_load(joinpath(split, "bases")).source_sha
    spaces = nothing
    tpl = hamiltonian_template(N)
    lib = SegLibrary(builder=:tiled, tile_width=get(cfg, "tile", 64), workers=get(cfg, "workers", Threads.nthreads()), opmat_threads=native)
    dmax = get(cfg, "source_delta_max", nothing)
    ecap = Inf
    if dmax !== nothing
        F = tuning_F(run_rows(out)); F === nothing && error("source_delta_max needs ground/current/stress rows")
        ecap = F.E0 + Float64(dmax) * (F.EJ - F.E0) / 2
    end
    checker = _identity_digest((version=WINDOW_CERTIFICATE_VERSION,
        code=[file_digest(joinpath(@__DIR__, f)) for f in ("targets.jl", "target_audit.jl", "runner.jl", "gates.jl")]))
    results = Dict{String,Any}()
    nbrs(s) = s == 0 ? [1] : [s - 1, s, s + 1]
    for (a, b) in sort(collect(pairs))
        ss = nothing; sH = nothing; fH = nothing; sC = nothing; fC = nothing
        if store !== nothing
            for s in collect(keys(store.live)); s in (a, b) || dropspace!(store, lib, s); end
        end
        for l in 0:lmax+1
            selected === nothing || (a, b, l) in selected || continue
            key = "s$(a)_s$(b)_L$l"; path = joinpath(out, "targets", key * ".ckpt")
            receipt = joinpath(receipt_out, key * ".toml")
            r = Dict{String,Any}("key" => key, "N" => N, "g" => g, "basis_sha" => basis_sha,
                "input_run" => out, "target_path" => path, "checker" => checker, "guard" => guard, "tol" => tol,
                "certificate_version" => WINDOW_CERTIFICATE_VERSION, "status" => "error")
            try
                source_ids = String[]; need = -Inf
                for s in 0:lmax
                    l in nbrs(s) || continue
                    d = joinpath(out, "blocks", "s$(a)_s$(b)_L$s")
                    ep = joinpath(d, "eig.ckpt"); rp = joinpath(d, "result.ckpt")
                    if !isdir(ep) || !isdir(rp)
                        any(x -> Tuple(Int.(x)) == (a, b, s), cfg["blocks"]) &&
                            error("missing requested source block s$(a)_s$(b)_L$s")
                        continue
                    end
                    sr = _checked_load(rp)
                    push!(source_ids, "L$s:" * _ckpt_sha(ep) * ":" * _ckpt_sha(rp))
                    need = max(need, maximum((x.energy for x in sr.rows); init=-Inf))
                end
                need = min(need, ecap)
                r["required_energy"] = need; r["source_identities"] = source_ids
                input = _audit_target_input(out, key, a, b, l, basis_sha)
                if input === nothing
                    r["status"] = "missing"; r["reason"] = "saved target checkpoint unavailable"
                else
                    r["target_sha"] = input.sha; r["input_route"] = input.kind; r["witnesses"] = input.witnesses
                    identity = _identity_digest((N=N, g=g, basis_sha=basis_sha, target=r["target_sha"], sources=source_ids,
                        witnesses=input.witnesses, need=need, guard=guard, tol=tol, exchange=useX, target_parity=tpar, checker=checker))
                    r["identity"] = identity
                    old = isfile(receipt) ? TOML.parsefile(receipt) : Dict()
                    if get(old, "identity", "") == identity && get(old, "status", "") == "pass"
                        results[key] = old; println("TARGET_AUDIT_REUSE $key"); flush(stdout); continue
                    end
                    t = _audit_load_target(input, key, N, g, basis_sha, useX, tpar, guard)
                    if need == -Inf
                        r["status"] = "no_source"
                    else
                        if ss === nothing
                            if store === nothing
                                spaces === nothing && (spaces = load_segment_spaces(isempty(seg) ? joinpath(out, "segment_spaces.ckpt") : seg).spaces)
                                ss = [spaces[a+1], spaces[b+1]]
                            else
                                ss = [getspace!(store, a), getspace!(store, b)]
                            end
                            sH, fH = segops_shared!(lib, ss, tpl.template); sC, fC = segops_shared!(lib, ss, tpl.c2)
                        end
                        cp = BuildCompSpace(ss, [2N, 0, 0], 2l); D = cp.dim
                        tid = (N=N, g=g, basis_sha=basis_sha, key=key, dim=D, exchange=useX && a == b, target_parity=tpar)
                        _target_identity_ok(t, tid) || gatefail("target operator identity mismatch")
                        sd = useX && a == b ? (p = exchange_map(cp); Dict(s => length(ExchangeSector(p[1], p[2], s)) for s in _parity_set(tpar))) : Dict(0 => D)
                        r["dim"] = D; r["states"] = length(t.energy)
                        if D == 0
                            isempty(t.energy) || gatefail("nonempty target in an empty block")
                            r["status"] = "pass"; r["certificate"] = "whole_sector"; r["frontier"] = Inf
                        else
                            why = _target_invalid(t, sd, guard; independent=false)
                            why === nothing || gatefail(why)
                            H = absorb!(set_g!(BuildCompOperator(cp, tpl.template, sH; num_th=act), tpl, g), fH)
                            C = absorb!(BuildCompOperator(cp, tpl.c2, sC; num_th=act), fC)
                            rh = post_h(H, t.vectors, t.energy; workers=act, chunk=chunk)
                            cc, rc = post_c(C, t.vectors; workers=act, chunk=chunk)
                            gd = window_gate("target audit $key", t.energy, t.vectors; rh, rc, c2=cc)
                            r["max_H_residual"] = gd.max_H_residual; r["max_C2_residual"] = gd.max_C2_residual
                            fr = window_frontier(t.energy, t.parity, sd; guard); r["frontier"] = fr
                            fr > need + guard || gatefail("frontier $fr does not guard requirement $need")
                            if _whole_target(t.parity, sd)
                                r["certificate"] = "whole_sector"; r["min_margin"] = Inf
                            else
                                chk = _complement_check(H, cp, a, b, t, sd, useX, act, tol, 99871 + 100a + 10b + l)
                                r["certificate"] = "complement"; r["min_margin"] = chk.min_margin
                                r["worst_lambda"] = chk.worst_lambda; r["worst_top"] = chk.worst_top; r["numops"] = chk.numops
                                chk.min_margin > guard || gatefail("complement margin $(chk.min_margin) does not exceed guard")
                            end
                            r["status"] = "pass"; H = nothing; C = nothing
                        end
                    end
                    t = nothing
                end
            catch err
                err isa InterruptException && rethrow()
                r["status"] = err isa GateError ? "failed" : "error"
                r["reason"] = sprint(showerror, err)
            finally
                t = nothing; H = nothing; C = nothing
            end
            _audit_toml(receipt, r); results[key] = r
            println("TARGET_AUDIT $key status=$(r["status"]) receipt=$receipt"); flush(stdout); GC.gc()
        end
        store === nothing && spaces !== nothing && foreach(s -> release!(lib, spaces[s+1]), unique((a, b)))
    end
    store === nothing || foreach(s -> dropspace!(store, lib, s), collect(keys(store.live)))
    Set(keys(results)) == Set("s$(a)_s$(b)_L$l" for (a,b,l) in expected) || error("audit did not cover its exact requested scope")
    _audit_toml(joinpath(receipt_out, "summary.toml"), Dict("input_run" => out, "checker" => checker,
                "requested_window_count" => length(expected), "receipt_count" => length(results),
                "status" => all(r["status"] in ("pass", "no_source") for r in values(results)) ? "pass" : "incomplete",
                "windows" => results))
    results
end
