include(raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\code\v011\Tcc_v0.0.1\src\Tcc.jl")
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization
FuzzifiED.SilentStd = true
N = 4; FuzzifiED.NumThreads = 8
RB = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\reg"
vv(L) = open(deserialize, joinpath(RB, "v010", "N$N", "spec_full", "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls")).vectors
spaces = build_segment_spaces(N); ss = [spaces[1], spaces[1]]
cps = Dict(L => BuildCompSpace(ss, [2N, 0, 0], 2L) for L in 0:2)
t2x = gamma2_terms(N, 2)
EE() = edge_arrays_reference(ss, cps[0], cps[2], t2x, 4, vv(0), vv(2); native=8, action=10).overlaps[1]
dd(x, y) = maximum(abs.(abs.(x) - abs.(y)))
E1 = EE()
kk = kk_terms(N)
lib = SegLibrary(builder=:tiled, tile_width=16, workers=10, opmat_threads=8)
edges = [("kk_01", kk, 1, 0, 1), ("kk_10", kk, 1, 1, 0), ("kk_11", kk, 1, 1, 1), ("kk_12", kk, 1, 1, 2), ("kk_21", kk, 1, 2, 1),
         ("kk_22", kk, 1, 2, 2), ("g2_00", gamma2_terms(N, 0), 0, 0, 0), ("g2_02", gamma2_terms(N, 2), 2, 0, 2)]
for (nm, terms, r, li, lf) in edges
    A = edge_arrays(lib, ss, cps[li], cps[lf], terms, 2r, vv(li), vv(lf); workers=10, chunk=5)
    println(nm, " EE drift ", dd(E1, EE()), "  lib builds ", lib.builds, " hits ", lib.hits)
    if nm == "g2_02"
        println("loop g2_02 tcc vs E1 ", dd(E1, A.overlaps[1]))
        B = edge_arrays_reference(ss, cps[li], cps[lf], terms, 2r, vv(li), vv(lf); native=8, action=10)
        println("loop g2_02 ref vs E1 ", dd(E1, B.overlaps[1]), "  terms coeff equal ", [x.coeff for x in terms[1]] == [x.coeff for x in t2x[1]])
        C = edge_arrays_reference(ss, cps[li], cps[lf], t2x, 2r, vv(li), vv(lf); native=8, action=10)
        println("ref with t2x ", dd(E1, C.overlaps[1]))
    end
end
