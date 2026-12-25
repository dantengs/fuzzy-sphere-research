# o5cc_v0.0.10: root-operator C2 vs assembled two-body C2 on the same block.
# usage: julia test_rootc2.jl N L q1 q2 p y1 y2 X out.toml [vendor=0|1]
const V1 = joinpath(@__DIR__, "..", "o5cc_v0.0.1")
include(joinpath(V1, "common_cc.jl"))
include(joinpath(V1, "xhalf.jl"))
include(joinpath(V1, "streaming.jl"))
include(joinpath(V1, "zeroweight.jl"))
using .O5ccStreaming
include(joinpath(@__DIR__, "root_c2.jl"))

function main(args)
    n, L, q1, q2, p, y1, y2, X = parse.(Int, args[1:8]); out = args[9]
    vendor = length(args) >= 10 && args[10] == "1"
    th = Threads.nthreads(); cc_setup!(th)
    r = Dict{String,Any}("version" => "o5cc_v0.0.10", "n" => n, "L" => L, "q" => [q1, q2], "p" => p, "y" => [y1, y2], "X" => X)
    seg = build_reflected_segments(n; L, q1, q2, parity=p, y1=y1 == 0 ? nothing : y1, y2=y2 == 0 ? nothing : y2, num_th=th)
    space = build_reflected_space(seg); r["dim"] = space.dim
    keep = nothing; sec = nothing
    if X == 1
        perm, sgn = exchange_map(space); sec = ExchangeSector(perm, sgn, 1)
        keep = (isec, ich) -> (i = space.ptr_st[isec][ich]; perm[i] >= i)
    end
    ident = space.sgsp[1] === space.sgsp[2] ? [1, 1, 2] : [1, 2, 3]
    cpd = build_casimir(n).couplings
    t_ref = @elapsed begin
        sg = BuildSegOperators(space.sgsp, cpd; ident_seg=ident, num_th=th, disp_std=false)
        C = build_streaming_action(space, space, cpd, sg; keep); sg = nothing; GC.gc()
    end
    t_root = @elapsed R = build_root_c2(n, L, q1, q2, p, y1, y2, seg, space; keep, th)
    r["build_assembled_s"] = t_ref; r["build_root_s"] = t_root
    r["bytes_assembled"] = Base.summarysize(C); r["bytes_root"] = Base.summarysize(R)
    r["tasks_assembled"] = C.stats["tasks"]
    r["tasks_root"] = sum(a.stats["tasks"] for a in vcat(R.fwd, R.bwd)); r["root_info"] = R.info
    wrap(A) = X == 1 ? XReducedAction(A, sec) : A
    d = X == 1 ? length(sec) : space.dim
    Cw = wrap(C); Rw = wrap(R)
    errs = Float64[]
    for s in 1:3
        v = normalize(randn(MersenneTwister(s), d))
        a = Cw(v); b = Rw(v); push!(errs, norm(a - b) / norm(a))
    end
    r["rel_error"] = maximum(errs)
    v = normalize(randn(d)); Cw(v); Rw(v)
    r["call_assembled_s"] = minimum(@elapsed(Cw(v)) for _ in 1:3)
    r["call_root_s"] = minimum(@elapsed(Rw(v)) for _ in 1:3)
    if vendor
        Rv = build_root_c2(n, L, q1, q2, p, y1, y2, seg, space; th, backend=:vendor)
        x = X == 1 ? (xx = zeros(space.dim); sector_expand!(xx, sec, normalize(randn(MersenneTwister(9), d))); xx) :
                     normalize(randn(MersenneTwister(9), d))
        Rf = build_root_c2(n, L, q1, q2, p, y1, y2, seg, space; th)   # no keep: full output
        r["vendor_vs_stream"] = norm(Rv(x) - Rf(x)) / norm(Rv(x))
    end
    r["status"] = "complete"; save_atomic(out, r)
    println("n=$n L=$L q=($q1,$q2) p=$p y=($y1,$y2) X=$X dim=$(space.dim) err=", r["rel_error"],
            vendor ? string(" vendor/stream=", r["vendor_vs_stream"]) : "",
            " | tasks ", r["tasks_assembled"], " -> ", r["tasks_root"], " | GiB ", round(r["bytes_assembled"] / 2^30; digits=3), " -> ",
            round(r["bytes_root"] / 2^30; digits=3), " | build s ", round(t_ref; digits=1), " -> ", round(t_root; digits=1),
            " | call s ", round(r["call_assembled_s"]; digits=4), " -> ", round(r["call_root_s"]; digits=4),
            " | inter dims ", [x["inter_dim"] for x in R.info["roots"]])
end
main(ARGS)
