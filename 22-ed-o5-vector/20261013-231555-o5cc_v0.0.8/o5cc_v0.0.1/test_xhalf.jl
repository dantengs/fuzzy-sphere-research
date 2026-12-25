# v0.0.4 correctness and cost of X inside the operator (neutral (+,+) sub-blocks).
# usage: julia test_xhalf.jl N out.toml [channels]
include(joinpath(@__DIR__, "common_cc.jl"))
include(joinpath(@__DIR__, "xhalf.jl"))

function main(args)
    n = parse(Int, args[1]); out = args[2]
    pick = length(args) >= 3 ? split(args[3], ",") : ["vacuum_S", "stress", "dS"]
    cc_setup!(Threads.nthreads())
    res = Dict{String,Any}("n" => n, "cases" => Any[])
    for ch in CHANNELS
        ch[1] in pick || continue
        name, L, q1, q2, p, c, count = ch
        (q1, q2) == (0, 0) || continue
        b = cc_block(n, L, 0, 0, p; y1=1, y2=1)
        perm, sgn = exchange_map(b.space); sec = ExchangeSector(perm, sgn, 1); d = length(sec)
        row = Dict{String,Any}("channel" => name, "subblock_dim" => b.dim, "sector_dim" => d)
        for (tag, A) in (("H", b.H), ("C2", b.C))
            full = A.prepared
            xhalf_check(full, perm) || error("task destinations straddle an exchange pair")
            hp = xhalf_prepared(full, perm)
            half = thread_action(hp; workers=Threads.nthreads())
            rf = ReducedAction(A, sec); rh = XReducedAction(half, sec)
            v = normalize(randn(MersenneTwister(3), d))
            err = norm(rf(v) - rh(v)) / norm(rf(v))
            rf(v); rh(v)                                   # warm
            tf = minimum(@elapsed(rf(v)) for _ in 1:5); th = minimum(@elapsed(rh(v)) for _ in 1:5)
            row[tag] = Dict("rel_error" => err, "tasks_full" => length(full.tasks), "tasks_half" => length(hp.tasks),
                            "scalars_full" => length(full.scalar_coefficient), "scalars_half" => length(hp.scalar_coefficient),
                            "bytes_full_GiB" => Base.summarysize(A) / 2^30, "bytes_half_GiB" => Base.summarysize(half) / 2^30,
                            "call_full_s" => tf, "call_half_s" => th)
            tag == "H" && (row["Hhalf"] = half)
            tag == "C2" && (row["Chalf"] = half)
        end
        # lowest target states with the half actions (G3) vs full
        k = count + 2; lambda = 1.0
        rfull = cc_lanczos(ReducedAction(PenaltyAction(b.H, b.C, lambda, c), sec), d, k)
        rhalf = cc_lanczos(XReducedAction(XPenalty(row["Hhalf"], row["Chalf"], lambda, c), sec), d, k)
        row["G3_max_dE"] = maximum(abs.(rfull.E - rhalf.E)); row["G3_seconds_full"] = rfull.seconds
        row["G3_seconds_half"] = rhalf.seconds; row["G3_calls"] = [rfull.calls, rhalf.calls]
        delete!(row, "Hhalf"); delete!(row, "Chalf")
        push!(res["cases"], row)
        println(name, " dim=", b.dim, " H tasks ", row["H"]["tasks_full"], "->", row["H"]["tasks_half"],
                " err=", row["H"]["rel_error"], " call ", round(row["H"]["call_full_s"]; sigdigits=3), "->",
                round(row["H"]["call_half_s"]; sigdigits=3), " G3 dE=", row["G3_max_dE"]); flush(stdout)
        save_atomic(out, res)
        GC.gc()
    end
    res["status"] = "complete"; save_atomic(out, res)
end
main(ARGS)
