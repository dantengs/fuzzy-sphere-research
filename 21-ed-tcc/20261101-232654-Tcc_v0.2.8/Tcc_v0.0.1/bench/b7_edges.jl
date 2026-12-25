# B7: KK + Gamma^2 OPE edge arrays on the (0,0) pair: frozen reference vs Tcc (library + block action).
# usage: julia --threads=64 b7_edges.jl N source_root ref|tcc outdir [workers]
include(joinpath(@__DIR__, "..", "src", "Tcc.jl"))
using .Tcc, FuzzifiED, FuzzifiED.SO3lver, LinearAlgebra, Serialization, TOML
FuzzifiED.SilentStd = true
N = parse(Int, ARGS[1]); root = ARGS[2]; mode = ARGS[3]; out = ARGS[4]
W = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 64
mkpath(out); st = Stage(joinpath(out, "stages.tsv"))
FuzzifiED.NumThreads = 8; BLAS.set_num_threads(16)
spaces = stage!(st, "segment_load") do; load_segment_spaces(joinpath(root, "segment_spaces.ckpt")).spaces; end
ss = [spaces[1], spaces[1]]
vecs = Dict{Int,Matrix{Float64}}()
for L in 0:2
    vecs[L] = stage!(st, "load_vectors_L$L") do
        p = open(deserialize, joinpath(root, "blocks", "s0_s0_L$L", "eig.ckpt", "payload.jls")); Matrix{Float64}(p.vectors)
    end
end
cps = Dict(L => BuildCompSpace(ss, [2N, 0, 0], 2L) for L in 0:2)
kk = stage!(st, "kk_terms") do; kk_terms(N); end
edges = [("kk_L0_L1", kk, 1, 0, 1), ("kk_L1_L0", kk, 1, 1, 0), ("kk_L1_L1", kk, 1, 1, 1), ("kk_L1_L2", kk, 1, 1, 2),
         ("kk_L2_L1", kk, 1, 2, 1), ("kk_L2_L2", kk, 1, 2, 2),
         ("gamma2_L0_L0", gamma2_terms(N, 0), 0, 0, 0), ("gamma2_L0_L2", gamma2_terms(N, 2), 2, 0, 2)]
lib = SegLibrary(builder=:tiled, tile_width=64, workers=W, opmat_threads=8)
t0 = time()
for (name, terms, rank, li, lf) in edges
    S = vecs[li]; T = vecs[lf]
    r = stage!(st, "EDGE_$name"; detail="Ds=$(size(S,1)) nS=$(size(S,2)) nT=$(size(T,2))") do
        mode == "ref" ? edge_arrays_reference(ss, cps[li], cps[lf], terms, 2rank, S, T; native=8, action=W) :
                        edge_arrays(lib, ss, cps[li], cps[lf], terms, 2rank, S, T; workers=W)
    end
    open(io -> serialize(io, r), joinpath(out, name * ".jls"), "w")
end
println("B7_DONE ", mode, " total=", time() - t0, mode == "tcc" ? " builds=$(lib.builds) hits=$(lib.hits)" : "")
