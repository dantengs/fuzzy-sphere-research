# v0.0.6 correctness + cost: streaming assembly vs o5_v0.0.6 make_action (cached 9j CompOperator + prepare).
# usage: julia test_streaming.jl N out.toml [channels] [mode=o5cc|baseline]
include(joinpath(@__DIR__, "common_cc.jl"))
include(joinpath(@__DIR__, "streaming.jl"))
using .O5ccStreaming

function main(args)
    n = parse(Int, args[1]); out = args[2]
    pick = length(args) >= 3 ? split(args[3], ",") : [c[1] for c in CHANNELS]
    mode = length(args) >= 4 ? args[4] : "o5cc"
    cc_setup!(Threads.nthreads())
    res = Dict{String,Any}("n" => n, "mode" => mode, "cases" => Any[])
    for ch in CHANNELS
        ch[1] in pick || continue
        name, L, q1, q2, p, c, count = ch
        y1 = mode == "o5cc" && q1 == 0 ? 1 : nothing; y2 = mode == "o5cc" && q2 == 0 ? 1 : nothing
        seg = build_reflected_segments(n; L, q1, q2, parity=p, y1, y2, num_th=Threads.nthreads())
        space = build_reflected_space(seg)
        row = Dict{String,Any}("channel" => name, "dim" => space.dim)
        for (tag, cpd) in (("H", build_model(n).hamiltonian), ("C2", build_casimir(n).couplings))
            ident = space.sgsp[1] === space.sgsp[2] ? [1, 1, 2] : [1, 2, 3]
            GC.gc(); m0 = memory()["current_rss_bytes"]
            ts = @elapsed sgop = BuildSegOperators(space.sgsp, cpd; ident_seg=ident, num_th=Threads.nthreads(), disp_std=false)
            tstream = @elapsed S = build_streaming_action(space, space, cpd, sgop)
            sgop = nothing; GC.gc(); m1 = memory()["current_rss_bytes"]
            tref = @elapsed (R, _) = make_action(space, cpd; workers=Threads.nthreads(), native_threads=Threads.nthreads())
            x = normalize(randn(MersenneTwister(5), space.dim))
            yr = R(x); ys = S(x)
            err = norm(ys - yr) / norm(yr)
            S(x); R(x)
            tcs = minimum(@elapsed(S(x)) for _ in 1:3); tcr = minimum(@elapsed(R(x)) for _ in 1:3)
            row[tag] = Dict("rel_error" => err, "segops_s" => ts, "stream_build_s" => tstream, "ref_build_s" => tref,
                "stream_bytes_GiB" => Base.summarysize(S) / 2^30, "ref_bytes_GiB" => Base.summarysize(R) / 2^30,
                "stream_rss_increase_GiB" => (m1 - m0) / 2^30,
                "stream_tasks" => S.stats["tasks"], "ref_tasks" => length(R isa O5ThreadedAction.ThreadedAction ? R.prepared.tasks : R.tasks),
                "call_stream_s" => tcs, "call_ref_s" => tcr, "stats" => S.stats)
            err < 1e-12 || println("WARNING rel_error ", err)
            R = nothing; S = nothing; GC.gc()
        end
        push!(res["cases"], row)
        println(name, " dim=", space.dim, " H err=", row["H"]["rel_error"], " tasks ", row["H"]["stream_tasks"], "/", row["H"]["ref_tasks"],
                " build ", round(row["H"]["segops_s"] + row["H"]["stream_build_s"]; digits=1), " vs ", round(row["H"]["ref_build_s"]; digits=1),
                " bytes ", round(row["H"]["stream_bytes_GiB"]; digits=3), " vs ", round(row["H"]["ref_bytes_GiB"]; digits=3),
                " call ", round(row["H"]["call_stream_s"]; sigdigits=3), " vs ", round(row["H"]["call_ref_s"]; sigdigits=3)); flush(stdout)
        save_atomic(out, res)
    end
    res["status"] = "complete"; save_atomic(out, res)
end
main(ARGS)
