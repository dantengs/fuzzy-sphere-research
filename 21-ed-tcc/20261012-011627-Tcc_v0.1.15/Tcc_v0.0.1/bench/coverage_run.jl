# Full pipeline with an operator-dimension coverage target (uses v0.1.14 window extension).
#
#   julia --threads=T coverage_run.jl run.toml DELTA_CUT [KMAX]
#
# 1. basis -> tune -> spectrum with the windows of run.toml;
# 2. Delta = 2 (E - E0) / (E_J - E0) of the highest state of every block and exchange sector; a
#    sector whose window ends below DELTA_CUT (and is not the whole sector) is enlarged
#    (x1.6, at least +8, at most KMAX) with spectrum.extend = true -- stored vectors are kept and
#    only the new states are solved -- until every sector reaches DELTA_CUT or is complete;
# 3. targets -> kk -> ope -> summary on the final windows;
# 4. out/coverage.toml (per block/sector: states, sector dimension, Delta of the window top,
#    complete flag, history of extensions) and out/coverage_run.toml (the final configuration).
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, TOML, Printf
cfgpath = ARGS[1]; cut = parse(Float64, ARGS[2]); kmax = length(ARGS) >= 3 ? parse(Int, ARGS[3]) : 3000
conf = TOML.parsefile(cfgpath)
sp = get!(conf, "spectrum", Dict{String,Any}())
c0 = Tcc.pipeline_config(conf); out = c0["out"]; useX = get(sp, "exchange", true)
nev = Int(get(sp, "nev", 12))
pn = Dict{String,Any}(get(sp, "parity_nev", Dict{String,Any}())); bn = Dict{String,Any}(get(sp, "block_nev", Dict{String,Any}()))
history = Any[]
# resume (v0.1.15): replay the window growth recorded in out/coverage.toml so that the configuration
# equals the one stored in the manifest; finished stages are then skipped.
resumed = false
if isfile(joinpath(out, "coverage.toml"))
    for h in get(TOML.parsefile(joinpath(out, "coverage.toml")), "history", Any[])
        for (k, v) in h["grow"]; v isa AbstractVector ? (pn[k] = Int.(v)) : (bn[k] = Int(v)); end
        push!(history, h)
    end
    global resumed = true; println("COVERAGE_RESUME ", length(history), " recorded extensions")
end
for it in 0:50
    conf["spectrum"]["parity_nev"] = pn; conf["spectrum"]["block_nev"] = bn
    (it > 0 || resumed) && (conf["spectrum"]["extend"] = true)
    stg = [s for s in ("basis", "tune", "spectrum") if s in c0["stages"]]
    run_pipeline(conf; stages=stg)
    rows = run_rows(out); F = tuning_F(rows); F === nothing && error("no ground/current/stress rows for the energy scale")
    a = 2 / (F.EJ - F.E0)
    grow = Dict{String,Any}(); rep = Dict{String,Any}()
    for (sa, sb, L) in unique([(r.sa, r.sb, r.L) for r in rows])
        key = "s$(sa)_s$(sb)_L$(L)"; diag = useX && sa == sb
        cnt = Dict{Int,Int}(); want = Dict{Int,Int}()
        for x in (diag ? (1, -1) : (0,))
            rs = sort([r for r in rows if (r.sa, r.sb, r.L, r.x) == (sa, sb, L, x)]; by=r -> r.energy)
            n = length(rs); dim = n == 0 ? 0 : rs[1].sector_dim
            top = n == 0 ? NaN : a * (rs[end].energy - F.E0)
            complete = n > 0 && n >= dim
            rep["$(key)_x$x"] = Dict("states" => n, "sector_dim" => dim, "delta_top" => top, "complete" => complete,
                                    "reached" => complete || top >= cut)
            cnt[x] = n; want[x] = n
            if n > 0 && !complete && top < cut
                k = min(dim, kmax, max(n + 8, ceil(Int, 1.6n)))
                k > n && (want[x] = k)
            end
        end
        any(want[x] > cnt[x] for x in keys(cnt)) || continue
        grow[key] = diag ? [want[1], want[-1]] : want[0]
    end
    @printf("COVERAGE it=%d alpha=%.8f blocks=%d grow=%d min_top=%.3f\n", it, a, length(rep) , length(grow),
            minimum((v["complete"] ? Inf : v["delta_top"]) for v in values(rep)))
    open(joinpath(out, "coverage.toml"), "w") do io
        TOML.print(io, Dict("delta_cut" => cut, "kmax" => kmax, "alpha" => a, "E0" => F.E0, "iteration" => it,
                            "sectors" => rep, "history" => history))
    end
    isempty(grow) && break
    push!(history, Dict("iteration" => length(history), "grow" => grow))
    for (k, v) in grow
        v isa AbstractVector ? (pn[k] = v) : (bn[k] = v)
    end
    flush(stdout)
end
open(io -> TOML.print(io, conf), joinpath(out, "coverage_run.toml"), "w")
rest = [s for s in ("targets", "kk", "ope", "summary") if s in c0["stages"]]
run_pipeline(conf; stages=rest)
r = TOML.parsefile(joinpath(out, "coverage.toml"))
bad = [k for (k, v) in r["sectors"] if !v["reached"]]
println(isempty(bad) ? "COVERAGE_DONE all sectors reach Delta >= $cut or are complete" : "COVERAGE_LIMITED (kmax) $(join(sort(bad), " "))")
