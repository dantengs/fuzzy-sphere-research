# Performance A/B on one channel, one mode per process (so peak RSS is per mode).
# usage: julia bench.jl N channel mode out.toml [ref.toml | none lambda]
#   mode = baseline : o5_v0.0.4/6 block, BlockLanczos(blocksize 24, ncv 192) for 24+8 states, C2 labels
#   mode = sector_block : G1+G2 sector only, same BlockLanczos window as baseline (ablation)
#   mode = o5cc     : G2 reflection sector (+ G1 X=+ when available) and G3 H+lambda(C2-c) ordinary Lanczos
#                     lambda = max(1, 2 (E_target_k - E_0)) from ref.toml (the baseline result)
include(joinpath(@__DIR__, "common_cc.jl"))
include(joinpath(@__DIR__, "zeroweight.jl"))

const ZW_OF = Dict("phi" => ("phi", 0), "dphi" => ("phi", 1), "ddphi" => ("phi", 2),
                   "T2" => ("T2", 0), "dT2" => ("T2", 1), "J" => ("J", 1))

function target_sector(q1, q2)
    (q1 == 0 ? 1 : nothing, q2 == 0 ? 1 : nothing)
end

function main(args)
    n = parse(Int, args[1]); chname = args[2]; mode = args[3]; out = args[4]
    ch = only(c for c in CHANNELS if c[1] == chname)
    _, L, q1, q2, p, c, count = ch
    cc_setup!(Threads.nthreads())
    r = Dict{String,Any}("n" => n, "channel" => chname, "mode" => mode, "threads" => Threads.nthreads(),
                         "baseline_memory" => memory())
    k = count + 2
    if mode == "zw"                          # v0.0.3: zero-weight placement in a neutral D4 sector
        tname, tL = ZW_OF[chname]; t = zw_target(tname, tL); tL == L || error("L mismatch")
        if args[5] == "none"
            tE = Float64[]; lambda = parse(Float64, args[6])
        else
            ref = TOML.parsefile(args[5]); tE = ref["target_E"]; k = min(k, length(tE))
            lambda = max(1.0, 2(tE[k] - ref["E"][1]))
        end
        b = cc_block(n, L, 0, 0, t.p; y1=t.y1, y2=t.y2)
        r["dim"] = b.dim; r["t_basis"] = b.t_basis; r["t_H"] = b.t_H; r["t_C"] = b.t_C
        r["bytes_H"] = b.bytes_H; r["bytes_C"] = b.bytes_C; r["tasks_H"] = b.tasks_H
        r["sector"] = "neutral p=$(t.p) y1=$(t.y1) y2=$(t.y2)" * (t.X ? " X=+" : "")
        A = t.two_sided ? Penalty2Action(b.H, b.C, lambda, t.c) : PenaltyAction(b.H, b.C, lambda, t.c)
        op = A; d = b.dim
        if t.X
            perm, sgn = exchange_map(b.space); op = ReducedAction(A, ExchangeSector(perm, sgn, 1)); d = length(op.sector)
        end
        r["solve_dim"] = d; r["memory_after_build"] = memory()
        s = cc_lanczos(op, d, k)
        r["solver"] = "Lanczos on H+lambda*" * (t.two_sided ? "(C2-c)^2" : "(C2-c)"); r["lambda"] = lambda; r["k"] = k
        r["solve_seconds"] = s.seconds; r["calls"] = s.calls
        V = op isa ReducedAction ? hcat((sector_expand!(zeros(b.dim), op.sector, Vector(s.V[:, i])) for i in 1:k)...) : s.V
        r["E"] = [dot(V[:, i], b.H(Vector(V[:, i]))) for i in 1:k]
        r["C2"] = [dot(V[:, i], b.C(Vector(V[:, i]))) for i in 1:k]
        r["max_rh"] = maximum(norm(b.H(Vector(V[:, i])) - r["E"][i] * V[:, i]) for i in 1:k)
        r["max_rc"] = maximum(norm(b.C(Vector(V[:, i])) - r["C2"][i] * V[:, i]) for i in 1:k)
        isempty(tE) || (r["max_dE_vs_baseline"] = maximum(abs.(r["E"] - tE[1:k])))
    elseif mode == "baseline"
        b = cc_baseline(n, L, q1, q2, p)
        r["dim"] = b.dim; r["t_basis"] = b.t_basis; r["t_H"] = b.t_H; r["t_C"] = b.t_C
        r["bytes_H"] = b.bytes_H; r["bytes_C"] = b.bytes_C; r["tasks_H"] = b.tasks_H
        r["memory_after_build"] = memory()
        want = min(b.dim, 32)
        s = cc_block_lanczos(b.H, b.dim, want)
        r["solver"] = "BlockLanczos b=24 ncv=192"; r["want"] = want
        r["solve_seconds"] = s.seconds; r["calls"] = s.calls
        chk = cc_check(b.H, b.C, s.V, s.E)
        r["max_rh"] = maximum(chk.rh); r["orth"] = chk.orth
        # C2 labels inside clusters
        V = s.V; E = s.E; c2 = copy(chk.c2)
        for g in energy_clusters(E; tol=1e-8)
            length(g) == 1 && continue
            CV = hcat((b.C(Vector(V[:, i])) for i in g)...)
            c2[g] = eigvals(Symmetric((V[:, g]' * CV + CV' * V[:, g]) / 2))
        end
        r["E"] = E; r["C2"] = c2
        t = findall(x -> abs(x - c) < 1e-5, c2)
        r["target_indices"] = t; r["target_E"] = E[t]
    else
        if args[5] == "none"                 # no baseline run (too large locally): lambda given explicitly
            tE = Float64[]; lambda = parse(Float64, args[6])
        else
            ref = TOML.parsefile(args[5])
            tE = ref["target_E"]; k = min(k, length(tE)); k >= count || error("baseline window holds only $(length(tE)) targets")
            lambda = max(1.0, 2(tE[k] - ref["E"][1]))
        end
        y1, y2 = target_sector(q1, q2)
        b = cc_block(n, L, q1, q2, p; y1, y2)
        r["dim"] = b.dim; r["t_basis"] = b.t_basis; r["t_H"] = b.t_H; r["t_C"] = b.t_C
        r["bytes_H"] = b.bytes_H; r["bytes_C"] = b.bytes_C; r["tasks_H"] = b.tasks_H
        r["sector"] = "y1=$(y1) y2=$(y2)"
        A = mode == "sector_block" ? b.H : PenaltyAction(b.H, b.C, lambda, c); op = A; d = b.dim
        tx = @elapsed if q1 == q2 == 0 && b.space.sgsp[1] === b.space.sgsp[2]
            perm, sgn = exchange_map(b.space)
            op = ReducedAction(A, ExchangeSector(perm, sgn, 1)); d = length(op.sector)
            r["sector"] *= " X=+"
        end
        r["t_exchange_map"] = tx; r["solve_dim"] = d
        r["memory_after_build"] = memory()
        if mode == "sector_block"           # G1+G2 only: same BlockLanczos window as the baseline
            s = cc_block_lanczos(op, d, min(d, 32))
            r["solver"] = "BlockLanczos b=24 ncv=192 in the reflection/exchange sector"; r["lambda"] = 0.0; r["k"] = k
            V = s.V; op isa ReducedAction && (V = hcat((sector_expand!(zeros(b.dim), op.sector, Vector(V[:, i])) for i in axes(V, 2))...))
            E = s.E; c2 = [dot(V[:, i], b.C(Vector(V[:, i]))) for i in axes(V, 2)]
            for g in energy_clusters(E; tol=1e-8)
                length(g) == 1 && continue
                CV = hcat((b.C(Vector(V[:, i])) for i in g)...)
                c2[g] = eigvals(Symmetric((V[:, g]' * CV + CV' * V[:, g]) / 2))
            end
            t = findall(x -> abs(x - c) < 1e-5, c2)
            r["solve_seconds"] = s.seconds; r["calls"] = s.calls; r["E"] = E; r["C2"] = c2; r["target_indices"] = t
            kk = min(k, length(t)); r["max_dE_vs_baseline"] = maximum(abs.(E[t[1:kk]] - tE[1:kk]))
            r["max_rh"] = maximum(norm(b.H(Vector(V[:, i])) - E[i] * V[:, i]) for i in axes(V, 2)); r["max_rc"] = NaN
            r["final_memory"] = memory(); save_atomic(out, r)
            println(chname, " ", mode, " dim=", r["dim"], " solve=", round(r["solve_seconds"]; digits=1), " calls=", r["calls"])
            return
        end
        s = cc_lanczos(op, d, k)
        r["solver"] = "Lanczos (Tcc krylovdim rule) on H+lambda(C2-c)"; r["lambda"] = lambda; r["k"] = k
        r["solve_seconds"] = s.seconds; r["calls"] = s.calls
        V = s.V
        if op isa ReducedAction
            V = hcat((sector_expand!(zeros(b.dim), op.sector, Vector(V[:, i])) for i in 1:k)...)
        end
        chk = cc_check(b.H, b.C, V, s.E .- 0.0)   # residual of H+lambda(C-c); C2 labels below
        rh = [norm(b.H(Vector(V[:, i])) - dot(V[:, i], b.H(Vector(V[:, i]))) * V[:, i]) for i in 1:k]
        r["E"] = [dot(V[:, i], b.H(Vector(V[:, i]))) for i in 1:k]
        r["C2"] = chk.c2; r["max_rc"] = maximum(chk.rc); r["max_rh"] = maximum(rh); r["orth"] = chk.orth
        isempty(tE) || (r["max_dE_vs_baseline"] = maximum(abs.(r["E"] - tE[1:k])))
    end
    r["final_memory"] = memory()
    save_atomic(out, r)
    println(chname, " ", mode, " dim=", r["dim"], " build=", round(r["t_basis"] + r["t_H"] + r["t_C"]; digits=1),
            " solve=", round(r["solve_seconds"]; digits=1), " calls=", r["calls"], " peak=",
            round(r["final_memory"]["peak_rss_bytes"] / 2^30; digits=2), "GiB")
end
main(ARGS)
