# v0.0.6 end-to-end: streaming assembly (+ X-half for neutral blocks, + G3) in a fresh process,
# to compare peak memory and time with the v0.0.1 o5cc / baseline numbers.
# usage: julia bench_stream.jl N channel mode out.toml [lambda=1]
#   mode = o5cc     : target reflection sector; neutral blocks also X=+ with only canonical channels assembled
#          baseline : full Cartan block, streaming assembly, 32-state BlockLanczos (same solver as baseline)
include(joinpath(@__DIR__, "common_cc.jl"))
include(joinpath(@__DIR__, "xhalf.jl"))
include(joinpath(@__DIR__, "streaming.jl"))
using .O5ccStreaming

function main(args)
    n = parse(Int, args[1]); chname = args[2]; mode = args[3]; out = args[4]
    lambda = length(args) >= 5 ? parse(Float64, args[5]) : 1.0
    extra = Dict("L3_neutral" => ("L3_neutral", 3, 0, 0, 0, 0.0, 1), "L3_vector" => ("L3_vector", 3, 1, 0, 1, 2.0, 1),
                 "L3_tensor" => ("L3_tensor", 3, 2, 0, 0, 5.0, 1))
    _, L, q1, q2, p, c, count = haskey(extra, chname) ? extra[chname] : only(ch for ch in CHANNELS if ch[1] == chname)
    th = Threads.nthreads(); cc_setup!(th)
    r = Dict{String,Any}("n" => n, "channel" => chname, "mode" => mode, "threads" => th)
    y1 = mode == "o5cc" && q1 == 0 ? 1 : nothing; y2 = mode == "o5cc" && q2 == 0 ? 1 : nothing
    tb = @elapsed seg = build_reflected_segments(n; L, q1, q2, parity=p, y1, y2, num_th=th)
    space = build_reflected_space(seg); r["dim"] = space.dim; r["t_basis"] = tb
    useX = mode == "o5cc" && q1 == q2 == 0 && space.sgsp[1] === space.sgsp[2]
    keep = nothing; sec = nothing
    if useX
        perm, sgn = exchange_map(space); sec = ExchangeSector(perm, sgn, 1)
        keep = (isec, ich) -> (i = space.ptr_st[isec][ich]; perm[i] >= i)
    end
    ident = space.sgsp[1] === space.sgsp[2] ? [1, 1, 2] : [1, 2, 3]
    acts = Any[]
    for (tag, cpd) in (("H", build_model(n).hamiltonian), ("C2", build_casimir(n).couplings))
        ts = @elapsed sgop = BuildSegOperators(space.sgsp, cpd; ident_seg=ident, num_th=th, disp_std=false)
        ta = @elapsed A = build_streaming_action(space, space, cpd, sgop; keep)
        sgop = nothing; GC.gc()
        r["t_segops_$tag"] = ts; r["t_stream_$tag"] = ta; r["stats_$tag"] = A.stats
        r["bytes_$tag"] = Base.summarysize(A); push!(acts, A)
        r["memory_after_$tag"] = memory()
    end
    H, C = acts
    k = count + 2
    if mode == "o5cc"
        op = useX ? XReducedAction(XPenalty(H, C, lambda, c), sec) : PenaltyAction(H, C, lambda, c)
        d = useX ? length(sec) : space.dim
        s = cc_lanczos(op, d, k)
    else
        s = cc_block_lanczos(H, space.dim, min(space.dim, 32)); d = space.dim
    end
    r["solve_dim"] = d; r["solve_seconds"] = s.seconds; r["calls"] = s.calls; r["E"] = s.E[1:min(end, k)]
    r["final_memory"] = memory(); r["peak_GiB"] = r["final_memory"]["peak_rss_bytes"] / 2^30
    save_atomic(out, r)
    println(chname, " ", mode, " dim=", space.dim, " build=", round(tb + r["t_segops_H"] + r["t_stream_H"] + r["t_segops_C2"] + r["t_stream_C2"]; digits=1),
            " solve=", round(s.seconds; digits=1), " calls=", s.calls, " peak=", round(r["peak_GiB"]; digits=2), "GiB E=", r["E"])
end
main(ARGS)
