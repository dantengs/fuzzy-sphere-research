# Physical parity P of every stored eigenstate of a finished Tcc run (src/parity.jl).
#   julia --project=<env> --threads=T parity_run.jl RUN_TOML OUT_DIR [rules=none,halfA,halfAN] [targets=false]
# Writes OUT_DIR/parity.csv (one row per block state and sign rule) and OUT_DIR/parity_summary.toml.
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, TOML, LinearAlgebra, FuzzifiED, FuzzifiED.SO3lver
c = Tcc.pipeline_config(TOML.parsefile(ARGS[1])); c["g"] = Tcc.resolved_g(c)
od = abspath(ARGS[2]); mkpath(od); out = c["out"]; N = c["N"]
rules = Symbol.(split(length(ARGS) >= 3 ? ARGS[3] : "none", ","))
use_t = length(ARGS) >= 4 && ARGS[4] == "targets"
spaces, bsha = Tcc.ope3_spaces(c)
getsp(s) = spaces isa Tcc.SpaceStore ? Tcc.getspace!(spaces, s) : spaces[s+1]
F = Tcc.tuning_F(Tcc.run_rows(out)); alpha = 2 / (F.EJ - F.E0)
maps = Dict{Int,Any}(); worst = Dict{String,Any}()
for s in 0:2
    t0 = time(); m, w = Tcc.segment_ph_maps(getsp(s), N); maps[s] = m; worst["segment_s$s"] = w
    println("PARITY_SEGMENT s=$s sectors=$(length(m)) orth_err=$w seconds=$(round(time()-t0; digits=1))"); flush(stdout)
end
rows = Any[]; summ = Dict{String,Any}()
keys_ = sort([d for d in readdir(joinpath(out, "blocks")) if occursin(r"^s\d_s\d_L\d+$", d)])
for key in keys_
    m = match(r"^s(\d)_s(\d)_L(\d+)$", key); a, b, l = parse.(Int, m.captures)
    wins = Any[("block", Tcc.source_window(out, a, b, l))]
    use_t && push!(wins, ("target", Tcc.target_window(out, a, b, l)))
    for (kind, W) in wins
        W === nothing && continue
        W.basis_sha == bsha || error("$key: window in another basis")
        cs = BuildCompSpace([getsp(a), getsp(b)], [2N, 0, 0], 2l; disp_std=false)
        cs.dim == W.dim || error("$key: dimension mismatch")
        for r in rules
            plan = Tcc.comp_parity(cs, maps[a], maps[b]; sign_rule=r)
            p, res = Tcc.parity_values(plan, W.V)
            summ["$(key)_$(kind)_$(r)_max_residual"] = maximum(res; init=0.0)
            for i in eachindex(p)
                push!(rows, (a, b, l, kind, string(r), i, W.parity[i], W.E[i], alpha * (W.E[i] - F.E0), W.C2[i], p[i], res[i]))
            end
            println("PARITY_BLOCK $key $kind rule=$r states=$(length(p)) max_residual=$(maximum(res; init=0.0))"); flush(stdout)
        end
    end
end
open(joinpath(od, "parity.csv"), "w") do io
    println(io, "sA,sB,L,window,rule,index,X,energy,Delta,C2,P,residual")
    for r in rows; println(io, join(r, ",")); end
end
summ["segment_orthogonality"] = worst; summ["N"] = N; summ["g"] = c["g"]; summ["run"] = out
open(io -> TOML.print(io, summ), joinpath(od, "parity_summary.toml"), "w")
println("PARITY_DONE rows=$(length(rows))")
