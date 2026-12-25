include(raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\code\v011\Tcc_v0.0.1\src\Tcc.jl")
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization
FuzzifiED.SilentStd = true
N = 4; FuzzifiED.NumThreads = Threads.nthreads()
B = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\reg"
spaces = build_segment_spaces(N)
ss = [spaces[1], spaces[1]]
v(L) = open(deserialize, joinpath(B, "v010", "N$N", "spec_full", "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls")).vectors
t2 = gamma2_terms(N, 2)
E() = (cps = Dict(L => BuildCompSpace(ss, [2N, 0, 0], 2L) for L in 0:2);
       edge_arrays_reference(ss, cps[0], cps[2], t2, 4, v(0), v(2); native=4, action=4).overlaps[1])
d(x, y) = maximum(abs.(abs.(x) - abs.(y)))
E1 = E(); println("E1 again ", d(E1, E()))
println("native8/action10 ", d(E1, edge_arrays_reference(ss, BuildCompSpace(ss, [2N,0,0], 0), BuildCompSpace(ss, [2N,0,0], 4), t2, 4, v(0), v(2); native=8, action=10).overlaps[1]))
kk = kk_terms(N)
println("after kk_terms ", d(E1, E()))
t2b = gamma2_terms(N, 2)
println("t2 rebuilt after kk: coeffs equal ", [x.coeff for x in t2b[1]] == [x.coeff for x in t2[1]])
cps = Dict(L => BuildCompSpace(ss, [2N, 0, 0], 2L) for L in 0:2)
println("t2b ", d(E1, edge_arrays_reference(ss, cps[0], cps[2], t2b, 4, v(0), v(2); native=4, action=4).overlaps[1]))
exit()
tpl = hamiltonian_template(N)
for a in 0:2, b in a:2
    BuildSegOperators([spaces[a+1], spaces[b+1]], tpl.template)
end
println("after BuildSegOperators(template) ", d(E1, E()))
for a in 0:2, b in a:2
    BuildSegOperators([spaces[a+1], spaces[b+1]], tpl.c2)
end
println("after BuildSegOperators(c2) ", d(E1, E()))
lib = SegLibrary(builder=:tiled, tile_width=16, workers=4, opmat_threads=4)
for a in 0:2, b in a:2, c in (tpl.template, tpl.c2); segops!(lib, [spaces[a+1], spaces[b+1]], c); end
println("after segops! ", d(E1, E()))
spaces2 = build_segment_spaces(N); ss2 = [spaces2[1], spaces2[1]]
cps = Dict(L => BuildCompSpace(ss2, [2N, 0, 0], 2L) for L in 0:2)
println("fresh spaces ", d(E1, edge_arrays_reference(ss2, cps[0], cps[2], t2, 4, v(0), v(2); native=4, action=4).overlaps[1]))
run_spectrum(Dict{String,Any}("N"=>N, "g"=>0.95, "nev"=>12, "out"=>joinpath(B, "dbg_rs"), "blocks"=>[[0,0,0],[0,0,2]], "exchange"=>false, "native"=>4, "action"=>4, "tile"=>16))
println("after run_spectrum ", d(E1, E()))
