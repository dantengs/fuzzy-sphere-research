# v0.0.5: projected Lanczos vs G3 penalty Lanczos, same sector, same k.
# usage: julia test_projected.jl N out.toml [channels]
include(joinpath(@__DIR__, "common_cc.jl"))
include(joinpath(@__DIR__, "projected.jl"))

function main(args)
    n = parse(Int, args[1]); out = args[2]
    pick = length(args) >= 3 ? split(args[3], ",") : ["vacuum_S", "J", "phi", "stress"]
    cc_setup!(Threads.nthreads())
    res = Dict{String,Any}("n" => n, "cases" => Any[])
    for ch in CHANNELS
        ch[1] in pick || continue
        name, L, q1, q2, p, c, count = ch
        y1 = q1 == 0 ? 1 : nothing; y2 = q2 == 0 ? 1 : nothing
        b = cc_block(n, L, q1, q2, p; y1, y2)
        H = b.H; C = b.C; d = b.dim
        if q1 == q2 == 0
            perm, sgn = exchange_map(b.space); sec = ExchangeSector(perm, sgn, 1)
            H = ReducedAction(b.H, sec); C = ReducedAction(b.C, sec); d = length(sec)
        end
        k = count + 2; vals = c2_values(n)
        # warm both paths once on a tiny problem-independent call
        H(normalize(randn(d))); C(normalize(randn(d)))
        th = @elapsed H(normalize(randn(d))); tc = @elapsed C(normalize(randn(d)))
        g3 = cc_lanczos(PenaltyAction(H, C, 1.0, c), d, k)
        S = parse(Int, get(ENV, "O5CC_PROJ_S", "10"))
        pr = projected_lanczos(H, C, d, k, c, vals; s=S, maxdim=min(d, 300))
        row = Dict{String,Any}("channel" => name, "dim" => d, "k" => k, "C2_values" => length(vals),
            "H_call_s" => th, "C2_call_s" => tc,
            "G3_calls" => g3.calls, "G3_seconds" => g3.seconds,
            "proj_H_calls" => pr.hcalls, "proj_C2_calls" => pr.ccalls, "proj_seconds" => pr.seconds,
            "proj_krylov" => pr.krylov, "proj_max_res" => isempty(pr.res) ? NaN : maximum(pr.res), "reproject_every" => S,
            "max_dE" => length(pr.E) == k ? maximum(abs.(pr.E - g3.E)) : NaN)
        push!(res["cases"], row)
        println(name, " d=", d, " G3 ", g3.calls, " calls ", round(g3.seconds; digits=2), "s | proj H ", pr.hcalls,
                " + C2 ", pr.ccalls, " ", round(pr.seconds; digits=2), "s  dE=", row["max_dE"], " res=", row["proj_max_res"]); flush(stdout)
        save_atomic(out, res)
    end
    res["status"] = "complete"; save_atomic(out, res)
end
main(ARGS)
