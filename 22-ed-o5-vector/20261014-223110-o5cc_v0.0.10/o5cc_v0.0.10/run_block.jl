# o5cc_v0.0.10: run_block of v0.0.9 with C2 either assembled or through root operators (root_c2.jl).
# o5cc_v0.0.9: one explicit block, streaming assembly (v0.0.6) + optional X half (v0.0.4) + G3 (v0.0.1).
# Frozen code of o5cc_v0.0.1 (versions 0.0.1-0.0.8) is included unchanged.
# usage: julia run_block.jl N L q1 q2 p y1 y2 X c count out.toml c2mode(assembled|root) [lambda=1]
#   y1, y2 in {1,-1,0} (0 = no reflection restriction); X in {1,0} (1 = X=+ half, needs q1=q2=0, y1=y2)
#   c = target C2 (one-sided penalty lambda (C2 - c)); count = number of target multiplets (k = count+2)
const V1 = joinpath(@__DIR__, "..", "o5cc_v0.0.1")
include(joinpath(V1, "common_cc.jl"))
include(joinpath(V1, "xhalf.jl"))
include(joinpath(V1, "streaming.jl"))
using .O5ccStreaming
include(joinpath(V1, "zeroweight.jl"))
include(joinpath(@__DIR__, "root_c2.jl"))

function run_block(n, L, q1, q2, p, y1, y2, useX, c, count; lambda=1.0, c2mode="assembled")
    th = Threads.nthreads(); cc_setup!(th)
    r = Dict{String,Any}("version" => "o5cc_v0.0.10", "c2mode" => c2mode, "n" => n, "L" => L, "q1" => q1, "q2" => q2, "p" => p,
                         "y1" => y1, "y2" => y2, "X" => useX, "c" => c, "lambda" => lambda, "threads" => th)
    tb = @elapsed seg = build_reflected_segments(n; L, q1, q2, parity=p, y1=y1 == 0 ? nothing : y1,
                                                 y2=y2 == 0 ? nothing : y2, num_th=th)
    space = build_reflected_space(seg); r["dim"] = space.dim; r["t_basis"] = tb
    keep = nothing; sec = nothing
    if useX
        (q1 == q2 == 0 && space.sgsp[1] === space.sgsp[2]) || error("X needs a neutral block with identical A/B spaces")
        perm, sgn = exchange_map(space); sec = ExchangeSector(perm, sgn, 1)
        keep = (isec, ich) -> (i = space.ptr_st[isec][ich]; perm[i] >= i)
    end
    ident = space.sgsp[1] === space.sgsp[2] ? [1, 1, 2] : [1, 2, 3]
    acts = Any[]
    # root mode: build C2 first, so the transient of the intermediate segment bases does not stack on top of H
    order = c2mode == "root" ? (("C2", build_casimir(n).couplings), ("H", build_model(n).hamiltonian)) :
                               (("H", build_model(n).hamiltonian), ("C2", build_casimir(n).couplings))
    for (tag, cpd) in order
        if tag == "C2" && c2mode == "root"
            ta = @elapsed A = build_root_c2(n, L, q1, q2, p, y1, y2, seg, space; keep, th)
            r["t_segops_C2"] = 0.0; r["t_stream_C2"] = ta; r["stats_C2"] = A.info
            r["bytes_C2"] = Base.summarysize(A); push!(acts, A); r["memory_after_C2"] = memory(); continue
        end
        ts = @elapsed sgop = BuildSegOperators(space.sgsp, cpd; ident_seg=ident, num_th=th, disp_std=false)
        ta = @elapsed A = build_streaming_action(space, space, cpd, sgop; keep)
        sgop = nothing; GC.gc()
        r["t_segops_$tag"] = ts; r["t_stream_$tag"] = ta; r["stats_$tag"] = A.stats
        r["bytes_$tag"] = Base.summarysize(A); push!(acts, A); r["memory_after_$tag"] = memory()
    end
    H, C = c2mode == "root" ? (acts[2], acts[1]) : (acts[1], acts[2])
    k = count + 2
    op = useX ? XReducedAction(XPenalty(H, C, lambda, c), sec) : PenaltyAction(H, C, lambda, c)
    d = useX ? length(sec) : space.dim
    s = cc_lanczos(op, d, k)
    # C2 labels of the converged vectors (penalised energies equal true energies when C2 = c)
    c2 = Float64[]
    for i in 1:k
        v = Vector(s.V[:, i])
        cv = useX ? XReducedAction(C, sec)(v) : C(v)
        push!(c2, dot(v, cv))
    end
    r["solve_dim"] = d; r["solve_seconds"] = s.seconds; r["calls"] = s.calls
    r["E_pen"] = s.E; r["C2"] = c2
    r["E"] = [s.E[i] for i in 1:k if abs(c2[i] - c) < 1e-6]
    r["build_seconds"] = tb + r["t_segops_H"] + r["t_stream_H"] + r["t_segops_C2"] + r["t_stream_C2"]
    r["final_memory"] = memory(); r["peak_GiB"] = r["final_memory"]["peak_rss_bytes"] / 2^30
    r
end

function main(args)
    n, L, q1, q2, p, y1, y2, X = parse.(Int, args[1:8]); c = parse(Float64, args[9]); count = parse(Int, args[10])
    out = args[11]; c2mode = length(args) >= 12 ? args[12] : "assembled"
    lambda = length(args) >= 13 ? parse(Float64, args[13]) : 1.0
    r = run_block(n, L, q1, q2, p, y1, y2, X == 1, c, count; lambda, c2mode)
    r["status"] = "complete"; save_atomic(out, r)
    println("n=$n L=$L q=($q1,$q2) p=$p y=($y1,$y2) X=$X dim=", r["dim"], " solve_dim=", r["solve_dim"],
            " build=", round(r["build_seconds"]; digits=1), " solve=", round(r["solve_seconds"]; digits=1),
            " calls=", r["calls"], " peak=", round(r["peak_GiB"]; digits=2), "GiB E(C2=$c)=", r["E"], " C2=", round.(r["C2"]; digits=6))
end
abspath(PROGRAM_FILE) == @__FILE__() && main(ARGS)
