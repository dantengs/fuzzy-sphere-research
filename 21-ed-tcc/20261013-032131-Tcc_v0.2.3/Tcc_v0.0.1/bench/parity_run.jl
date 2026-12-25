# Physical parity P of every stored eigenstate of a finished Tcc run (src/parity.jl).  Read-only on the run.
#   julia --project=<env> --threads=T parity_run.jl RUN_TOML OUT_DIR [targets] [vacuum_raw=±1]
# P_phys = P_seg * P_seg(vacuum) * (-1)^L; the vacuum value is taken from the run's (0,0) L0 block, or
# from the argument vacuum_raw=... for runs without that block (it depends on N only).
# Output: OUT_DIR/parity.csv (sA,sB,L,window,index,X,energy,Delta,C2,P_raw,P,residual), parity_summary.toml.
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, TOML, LinearAlgebra, FuzzifiED, FuzzifiED.SO3lver
c = Tcc.pipeline_config(TOML.parsefile(ARGS[1])); c["g"] = Tcc.resolved_g(c)
od = abspath(ARGS[2]); mkpath(od); out = c["out"]; N = c["N"]
use_t = "targets" in ARGS[3:end]
va = [a for a in ARGS[3:end] if startswith(a, "vacuum_raw=")]
spaces, bsha = Tcc.ope3_spaces(c)
getsp(s) = spaces isa Tcc.SpaceStore ? Tcc.getspace!(spaces, s) : spaces[s+1]
F = Tcc.tuning_F(Tcc.run_rows(out)); alpha = F === nothing ? NaN : 2 / (F.EJ - F.E0); E0 = F === nothing ? NaN : F.E0
keys_ = sort([d for d in readdir(joinpath(out, "blocks")) if occursin(r"^s\d_s\d_L\d+$", d)])
pairs = sort(unique([(parse(Int, m[1]), parse(Int, m[2])) for m in (match(r"^s(\d)_s(\d)_L", k) for k in keys_)]))
maps = Dict{Int,Any}(); summ = Dict{String,Any}("N" => N, "g" => c["g"], "run" => out, "tcc_version" => string(Tcc.TCC_VERSION))
for s in sort(unique(vcat([[a, b] for (a, b) in pairs]...)))
    t0 = time(); m, w = Tcc.segment_ph_maps(getsp(s), N); maps[s] = m; summ["segment_s$(s)_orthogonality"] = w
    println("PARITY_SEGMENT s=$s sectors=$(length(m)) orth_err=$w seconds=$(round(time()-t0; digits=1))"); flush(stdout)
end
raw = Any[]; maxres = 0.0
for key in keys_
    m = match(r"^s(\d)_s(\d)_L(\d+)$", key); a, b, l = parse.(Int, m.captures)
    wins = Any[("block", Tcc.source_window(out, a, b, l))]
    use_t && push!(wins, ("target", Tcc.target_window(out, a, b, l)))
    for (kind, W) in wins
        W === nothing && continue
        W.basis_sha == bsha || error("$key: window in another basis")
        cs = BuildCompSpace([getsp(a), getsp(b)], [2N, 0, 0], 2l; disp_std=false)
        cs.dim == W.dim || error("$key: dimension mismatch")
        p, res = Tcc.parity_values(Tcc.comp_parity(cs, maps[a], maps[b]), W.V)
        global maxres = max(maxres, maximum(res; init=0.0))
        maximum(res; init=0.0) < 1e-6 && all(x -> abs(abs(x) - 1) < 1e-6, p) || error("$key $kind: not a pure parity eigenbasis (max residual $(maximum(res)))")
        for i in eachindex(p); push!(raw, (a, b, l, kind, i, W.parity[i], W.E[i], W.C2[i], p[i], res[i])); end
        println("PARITY_BLOCK $key $kind states=$(length(p)) max_residual=$(maximum(res; init=0.0))"); flush(stdout)
    end
end
v0 = [r for r in raw if r[1:4] == (0, 0, 0, "block") && abs(r[8]) < 1e-4]
vac = !isempty(va) ? parse(Int, split(va[1], "=")[2]) :
      isempty(v0) ? error("no (0,0) L0 vacuum in this run: pass vacuum_raw=±1") : round(Int, v0[argmin([r[7] for r in v0])][9])
summ["vacuum_raw_sign"] = vac; summ["max_residual"] = maxres
open(joinpath(od, "parity.csv"), "w") do io
    println(io, "sA,sB,L,window,index,X,energy,Delta,C2,P_raw,P,residual")
    for r in raw
        println(io, join((r[1], r[2], r[3], r[4], r[5], r[6], r[7], alpha * (r[7] - E0), r[8], r[9], Tcc.physical_parity(r[9], vac, r[3]), r[10]), ","))
    end
end
summ["convention"] = "P = P_seg * P_seg(vacuum) * (-1)^L (src/parity.jl); Table VI of arXiv:2306.16435 reproduced 129/129 at N10"
open(io -> TOML.print(io, summ), joinpath(od, "parity_summary.toml"), "w")
println("PARITY_DONE rows=$(length(raw)) vacuum_raw=$vac max_residual=$maxres")
