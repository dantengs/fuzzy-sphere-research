include(joinpath(@__DIR__, "common.jl"))
N = parse(Int, ARGS[1]); c = Symbol(ARGS[2]); l = parse(Int, ARGS[3]); act = Threads.nthreads()
spaces = build_segment_spaces(N); half = build_half_segment(N)
WB = PointSplit.weight_basis(); M = WB[c][1][1]
pf, _ = PointSplit.component_parts(N, M); pr, _ = PointSplit.component_parts(N, conj(M))
ssd = [spaces[1], spaces[1]]; ssf, qn = PointSplit.target_sector(c, N, spaces, half)
cf = PointSplit.component_cpd(pf, l); cr = PointSplit.component_cpd(pr, l)
for (name, cpd, a, b) in (("forward", cf, ssd, ssf), ("reverse", cr, ssf, ssd))
    worst = 0.0; nb = 0
    for d in eachindex(cpd), p in 1:2
        A = Tcc.tiled_seg_operator(a[p], b[p], cpd[d].amd[p], cpd[d].ch[1, p], cpd[d].sec[:, p]; tile_width=64, workers=act, opmat_threads=8)
        B = BuildSegOperator(a[p], b[p], cpd[d].amd[p], cpd[d].ch[1, p], cpd[d].sec[:, p]; num_th=8)
        r = segop_difference(A, B); worst = max(worst, r.worst); r.worst > 1e-10 && println("  $name channel $d part $p ch=$(cpd[d].ch) sec=$(cpd[d].sec[:,p]) diff=$(r.worst) blocks=$(r.blocks)")
    end
    println("$name: tiled vs upstream BuildSegOperator worst $worst over $(length(cpd)) channels")
end
