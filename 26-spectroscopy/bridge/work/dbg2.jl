include(raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\code\v011\Tcc_v0.0.1\src\Tcc.jl")
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization
FuzzifiED.SilentStd = true
N = 4; tag = ARGS[1]
FuzzifiED.NumThreads = Threads.nthreads()
B = raw"C:\Users\researcher\.codex\worktrees\_tcc_bridge\work\reg"
spaces = build_segment_spaces(N)
ss = [spaces[1], spaces[1]]; cps = Dict(L => BuildCompSpace(ss, [2N, 0, 0], 2L) for L in 0:2)
v(L) = open(deserialize, joinpath(B, "v010", "N$N", "spec_full", "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls")).vectors
t2 = gamma2_terms(N, 2); kk = kk_terms(N)
res = Dict()
res["g2_02"] = edge_arrays_reference(ss, cps[0], cps[2], t2, 4, v(0), v(2); native=Threads.nthreads(), action=Threads.nthreads())
res["kk_22"] = edge_arrays_reference(ss, cps[2], cps[2], kk, 2, v(2), v(2); native=Threads.nthreads(), action=Threads.nthreads())
res["t2coef"] = [x.coeff for x in t2[1]]; res["kkcoef"] = [[x.coeff for x in t] for t in kk]
res["nt"] = (length(t2[1]), length.(kk))
serialize(joinpath(B, "dbg_$tag.jls"), res)
println("done $tag threads=$(Threads.nthreads()) ", res["nt"])
